"""
fastspecfit.emlines
===================

Methods and tools for fitting emission lines.

"""
import os
import re
import time
import logging
import numpy as np
from enum import IntEnum
from itertools import chain

from astropy.table import Table, vstack
from scipy.special import chdtri, erfc

from fastspecfit.logger import log
from fastspecfit.photometry import Photometry
from fastspecfit.util import (C_LIGHT, TINY, SQTINY, F32MAX,
                              FLUXNORM, monte_ivar, quantile, reduced_chi2, fsftime, _uid)
from fastspecfit.emline_fit import (EMLine_Solver,
    EMLine_MultiLines, EMLine_find_peak_amplitudes_and_fluxes,
    EMLine_build_model, EMLine_ParamsMapping)


class ParamType(IntEnum):
    AMPLITUDE = 0,
    VSHIFT = 1,
    SIGMA = 2


# Name of the change from the narrow_only to the narrow_broad profile, which is
# tested in the same way as the optional kinematic groups.
BROAD_MODEL = 'broad_model'


def _getlist(d, key):
    """Like ``d.get(key, [])`` but also treats an explicit YAML ``null`` as empty."""
    return d.get(key) or []


class EmlineConstraints:
    """Parsed and validated emission-line constraints file.

    The file sets which emission lines are fit (see :meth:`select_lines`) and
    how, for use by :class:`EMFitTools`. The rules it must follow are listed at
    the top of ``data/emline-constraints.yaml``.

    Parameters
    ----------
    constraints_file : str or None
        Path to the YAML constraint file. Uses the bundled default when
        ``None``.
    line_table : :class:`astropy.table.Table` or None
        Table of all the known emission lines (see
        :class:`fastspecfit.linetable.LineTable`). When provided, check that
        it has all the lines in the constraints file.
    optional_lines : :class:`bool`, optional
        If ``False``, do not fit the optional kinematic groups, i.e., those with a
        ``test``. Default is ``True``.

    """
    # Types of lines: narrow, broad (UV/QSO), and broad Balmer.
    ROLES = ('narrow', 'broad', 'broad_balmer')

    # Default criteria for adopting an optional kinematic group, and the broad
    # Balmer lines (which must also be broader than the narrow lines).
    GROUP_TEST = {'nsigma': 4., 'min_snr': 0., 'min_core_snr': 0., 'min_sigma': 0.}
    BROAD_TEST = {'nsigma': 4., 'min_snr': 2.5, 'min_sigma': 250.}
    DROPPABLE_TEST = {'nsigma': 4., 'min_snr': 0., 'max_sigma': np.inf}

    def __init__(self, constraints_file=None, line_table=None, optional_lines=True):
        import yaml
        from importlib import resources

        if constraints_file is None:
            constraints_file = str(
                resources.files('fastspecfit').joinpath('data/emline-constraints.yaml'))
        self.file = constraints_file

        if not os.path.isfile(self.file):
            raise FileNotFoundError(
                f'Emission-line constraint file {self.file} does not exist.')
        with open(self.file) as fh:
            raw = yaml.safe_load(fh)

        # amplitude constraints (profile-independent)
        ac = raw['amplitude_constraints']
        self.amplitude_fixed = _getlist(ac, 'fixed')
        self.doublet_ratios  = _getlist(ac, 'doublet_ratios')

        # additional components of the lines in the line table
        self.components = self._parse_components(_getlist(raw, 'components'))
        self._add_component_ratios(_getlist(raw, 'components'))

        # allow all line amplitudes to go negative, unless told otherwise
        allow_negative = ac.get('allow_negative', True)
        if not isinstance(allow_negative, bool):
            errmsg = f'amplitude_constraints.allow_negative must be true or false, not {allow_negative!r}.'
            log.critical(errmsg)
            raise ValueError(errmsg)
        self.allow_negative = allow_negative

        # global placements (shared across all profiles)
        g = raw['global']
        self.default_role            = g.get('default_role')
        self.default_prior, self.default_prior_center = \
            self._parse_prior(g.get('default_prior'), 'global.default_prior')
        self.global_free_lines       = list(_getlist(g, 'free_lines'))
        self.global_kinematic_groups = list(_getlist(g, 'kinematic_groups'))
        self.global_default_bounds   = g['default_bounds']

        # Maximum width [km/s] used to mask the broad (UV) lines.
        self.max_mask_sigma = float(g.get('max_mask_sigma') or np.inf)
        if self.max_mask_sigma <= 0.:
            self._raise(f'global.max_mask_sigma must be positive, not {self.max_mask_sigma}.')

        # named profiles + per-profile final_pass strategy
        self.profiles = raw['profiles']

        # fail fast on an unphysical file: doublets must share kinematics
        self._check_doublet_kinematics()

        # The other line(s) of the doublet of each reference line, for both fixed
        # and free ratios, which share its kinematics if it is released in the
        # final pass.
        self.paired_lines = {}
        for entry in self.amplitude_fixed + self.doublet_ratios:
            self.paired_lines.setdefault(entry['ref'], []).append(entry['line'])

        # Lines which must never be released on their own in the final pass, since
        # that would give the two lines of a doublet different kinematics.
        doublet_lines = frozenset(line for lines in self.paired_lines.values() for line in lines)

        def _parse_group_fp(g, context):
            """Parse and validate a kinematic group's final_pass block."""
            if 'final_pass' not in g:
                raise ValueError(
                    f"Kinematic group '{g['name']}' in {context} "
                    f"is missing required 'final_pass' block.")
            gfp = g['final_pass']
            for key in ('free_vshift', 'free_sigma'):
                if key not in gfp:
                    raise ValueError(
                        f"Group '{g['name']}' final_pass in {context} "
                        f"is missing required key '{key}'.")
            dvm = gfp.get('delta_vshift_max')
            dsm = gfp.get('delta_sigma_max')
            members = set(_getlist(g, 'members')) | {g.get('anchor', '')}
            return {
                'free_vshift':      bool(gfp['free_vshift']),
                'free_sigma':       bool(gfp['free_sigma']),
                'delta_vshift_max': float(dvm) if dvm is not None else None,
                'delta_sigma_max':  float(dsm) if dsm is not None else None,
                'locked_members':   members & doublet_lines,
            }

        # Standard deviations and centers of the priors on the kinematics,
        # keyed by '' (for the free lines), 'global.<name>', or
        # '<profile>.<name>'.
        self.group_prior = {'': self.default_prior}
        self.group_prior_center = {'': self.default_prior_center}
        for prefix, groups in ([('global', self.global_kinematic_groups)] +
                               [(pname, _getlist(profile, 'kinematic_groups'))
                                for pname, profile in self.profiles.items()]):
            for g in groups:
                gname = f'{prefix}.{g["name"]}'
                self.group_prior[gname], self.group_prior_center[gname] = \
                    self._parse_prior(g.get('prior'), gname)

        # group_final_pass: keyed by 'global.<name>' or '<profile>.<name>'
        self.group_final_pass = {}
        for g in self.global_kinematic_groups:
            self.group_final_pass[f'global.{g["name"]}'] = _parse_group_fp(g, 'global')

        _fp_required = {'enabled', 'warm_start', 'adopt_if', 'inherit_in_mc'}
        self.final_pass = {}
        for pname, profile in self.profiles.items():
            for g in _getlist(profile, 'kinematic_groups'):
                self.group_final_pass[f'{pname}.{g["name"]}'] = _parse_group_fp(g, f"profile '{pname}'")
            if 'final_pass' not in profile:
                raise ValueError(
                    f"Constraint profile '{pname}' is missing required 'final_pass' block.")
            fp = profile['final_pass']
            missing_keys = _fp_required - set(fp)
            if missing_keys:
                raise ValueError(
                    f"Profile '{pname}' final_pass is missing keys: {sorted(missing_keys)}")
            self.final_pass[pname] = {
                'enabled':       bool(fp['enabled']),
                'warm_start':    bool(fp['warm_start']),
                'adopt_if':      str(fp['adopt_if']),
                'inherit_in_mc': bool(fp['inherit_in_mc']),
            }

        # Lines and (optional) starting velocity shift and line width [km/s] of
        # every kinematic group, with the same keys as group_final_pass. Without
        # starting values, a group uses those of its role, from the line mask.
        self.group_lines, self.group_initial = {}, {}
        for prefix, groups in ([('global', self.global_kinematic_groups)] +
                               [(pname, _getlist(profile, 'kinematic_groups'))
                                for pname, profile in self.profiles.items()]):
            for g in groups:
                gname = f'{prefix}.{g["name"]}'
                self.group_lines[gname] = [g['anchor']] + _getlist(g, 'members')
                if g.get('initial') is not None:
                    self.group_initial[gname] = self._parse_initial(g['initial'], gname)

        # the same starting values for each line
        self.line_initial = {line: initial for gname, initial in self.group_initial.items()
                             for line in self.group_lines[gname]}

        # Criteria for adopting each optional kinematic group, with the same keys.
        # The broad Balmer lines are also optional, but with different criteria.
        # The broad Balmer lines can also be required, i.e., kept regardless of the test.
        self.group_tests = {}
        self.broad_test = self._parse_test(None, 'broad_balmer', self.BROAD_TEST)
        self.broad_required = False
        for pname, profile in self.profiles.items():
            for g in _getlist(profile, 'kinematic_groups'):
                if 'required' in g:
                    if (pname != 'narrow_broad' or g.get('role') != 'broad_balmer' or
                            not isinstance(g['required'], bool)):
                        self._raise(f"'required' of kinematic group '{pname}.{g['name']}' must be true or false, "
                                    'and is only for the broad Balmer lines of the narrow_broad profile.')
                    self.broad_required = g['required']
                if 'test' in g and pname == 'narrow_broad' and g.get('role') == 'broad_balmer':
                    self.broad_test = self._parse_test(g['test'], f"{pname}.{g['name']}", self.BROAD_TEST)
                elif 'test' in g:
                    self._raise(f"kinematic group '{pname}.{g['name']}' cannot have a test; "
                                "optional groups must be in the 'global' section.")
        for g in self.global_kinematic_groups:
            if 'test' in g:
                gname = f'global.{g["name"]}'
                self.group_tests[gname] = self._parse_test(g['test'], gname, self.GROUP_TEST)
                # used for the names of the output columns
                if (re.fullmatch('[a-z][a-z0-9_]*', g['name']) is None or
                        g['name'] in ('line', 'kine', 'broad')):
                    self._raise(f"optional kinematic group '{gname}' must have a name with lower-case letters, "
                                'numbers, and underscores, other than line, kine, or broad.')

        # Lines of the narrow_broad profile which are dropped if they are not needed,
        # and the criteria, with the same keys, e.g., 'narrow_broad.narrow_balmer'.
        self.droppable_lines, self.droppable_tests = {}, {}
        self.nonnegative_lines = set()
        for pname, profile in self.profiles.items():
            for name, entry in (profile.get('optional_lines') or {}).items():
                gname = f'{pname}.{name}'
                if pname != 'narrow_broad' or not isinstance(entry, dict) or not entry.get('lines') or \
                        not set(entry) <= {'lines', 'test', 'nonnegative'} or \
                        not isinstance(entry.get('nonnegative', False), bool):
                    self._raise(f"optional lines '{gname}' must be in the narrow_broad profile, and "
                                'have lines and (optionally) a test and nonnegative (true or false).')
                if (re.fullmatch('[a-z][a-z0-9_]*', name) is None or name in ('line', 'kine', 'broad') or
                        f'global.{name}' in self.group_tests):
                    self._raise(f"optional lines '{gname}' must have a unique name with lower-case letters, "
                                'numbers, and underscores, other than line, kine, or broad.')
                self.droppable_lines[gname] = list(entry['lines'])
                if entry.get('nonnegative', False):
                    self.nonnegative_lines.update(entry['lines'])
                self.droppable_tests[gname] = self._parse_test(entry.get('test'), gname, self.DROPPABLE_TEST)

        # Lines of the narrow_broad profile which do not affect the kinematics of their
        # group; see hold_kinematics.
        self.followers = set()
        for pname, profile in self.profiles.items():
            followers = set(_getlist(profile, 'followers'))
            if not followers:
                continue
            if pname != 'narrow_broad':
                self._raise(f"only the narrow_broad profile can have followers, not '{pname}'.")
            for g in _getlist(profile, 'kinematic_groups'):
                followers -= set(_getlist(g, 'members'))
            if followers:
                self._raise(f"followers of profile '{pname}' which are not members of any of its kinematic "
                            f'groups: {sorted(followers)}')
            self.followers = set(profile['followers'])
            for ref, partners in self.paired_lines.items():
                if 0 < len({ref, *partners} & self.followers) < 1 + len(partners):
                    self._raise(f"the followers of profile '{pname}' must have all the lines of a doublet, or none.")

        # Optional groups of components (e.g., wings) whose core lines stay tied to the
        # other lines of their kinematic group, and ones where the narrower component is
        # always the core.
        self.tied_cores, self.narrow_cores = set(), set()
        for g in self.global_kinematic_groups:
            for key, groups in (('tie_core', self.tied_cores), ('narrow_core', self.narrow_cores)):
                value = g.get(key, False)
                if not isinstance(value, bool) or (value and ('test' not in g or g['anchor'] not in self.components)):
                    self._raise(f"{key} of kinematic group 'global.{g['name']}' must be true or false, and is "
                                'only for components with a test.')
                if value:
                    groups.add(f'global.{g["name"]}')

        # Lines which are left out of the line mask.
        self.unmasked_lines = set()
        for prefix, groups in ([('global', self.global_kinematic_groups)] +
                               [(pname, _getlist(profile, 'kinematic_groups'))
                                for pname, profile in self.profiles.items()]):
            for g in groups:
                mask = g.get('mask', True)
                if not isinstance(mask, bool):
                    self._raise(f"mask of kinematic group '{prefix}.{g['name']}' must be true or false, not {mask}.")
                if not mask:
                    self.unmasked_lines.update(self.group_lines[f'{prefix}.{g["name"]}'])

        # The optional groups are still in the output if they are not fit.
        self.optional_lines = optional_lines
        if not optional_lines:
            for gname in self.group_tests:
                self.unmasked_lines.update(self.group_lines[gname])

        # non-parametric moment groups: {output_label: [line_names]}
        self.moments = {
            entry['label']: list(entry['lines'])
            for entry in _getlist(raw, 'moments')
        }

        # sums of several components of a line: {output_label: [line_names]}
        self.combined = {}
        for entry in _getlist(raw, 'combined'):
            if set(entry) != {'label', 'lines'} or not entry['lines']:
                self._raise(f"every entry in 'combined' must have a label and lines, not {entry}.")
            label = entry['label'].upper()
            if label in self.combined:
                self._raise(f"combined line '{label}' is defined more than once.")
            self.combined[label] = list(entry['lines'])

        # {line: role}, for all the lines to fit
        self.line_roles = self._check_placements()

        if line_table is not None:
            self._check_known_lines(line_table)


    def _raise(self, errmsg):
        errmsg = f'Constraints file {self.file}: {errmsg}'
        log.critical(errmsg)
        raise ValueError(errmsg)


    def _parse_components(self, components):
        """Parse the additional components of the emission lines.

        Returns
        -------
        :class:`dict`
            Name of the line in the line table of every component, e.g.,
            ``{'oiii_5007_wing': 'oiii_5007'}``.

        """
        names = {}
        for entry in components:
            if set(entry) != {'suffix', 'lines'} or not entry['lines']:
                self._raise(f"every entry in 'components' must have a suffix and lines, not {entry}.")
            suffix = entry['suffix']
            if not isinstance(suffix, str) or re.fullmatch('[a-z][a-z0-9]*', suffix) is None:
                self._raise(f'the suffix of a component must be lower-case letters and numbers, not {suffix!r}.')
            for line in entry['lines']:
                name = f'{line}_{suffix}'
                if name in names:
                    self._raise(f"component '{name}' is defined more than once.")
                names[name] = line
        return names


    def _add_component_ratios(self, components):
        """Constrain the amplitude ratio of each component of a doublet in the
        same way as the doublet itself, unless the file has its own constraint."""
        constrained = {entry['line'] for entry in self.amplitude_fixed + self.doublet_ratios}

        def _get_ratios(entries):
            ratios = []
            for component in components:
                suffix, lines = component['suffix'], component['lines']
                for entry in entries:
                    line = f"{entry['line']}_{suffix}"
                    if entry['line'] in lines and entry['ref'] in lines and line not in constrained:
                        ratio = dict(entry, line=line, ref=f"{entry['ref']}_{suffix}")
                        if entry.get('param_name'):
                            ratio['param_name'] = f"{entry['param_name']}_{suffix}"
                        ratios.append(ratio)
            return ratios

        # new lists, so that the original ones are not modified in place
        self.amplitude_fixed = self.amplitude_fixed + _get_ratios(self.amplitude_fixed)
        self.doublet_ratios = self.doublet_ratios + _get_ratios(self.doublet_ratios)


    @staticmethod
    def _parse_prior(prior, context):
        """Parse an optional kinematic prior block.

        Returns the standard deviations and the centers [km/s] of the Gaussian
        priors on the velocity shift and line width. The standard deviations
        are infinite (i.e., no prior) if not specified, and the centers are NaN
        if the prior is centered on the starting value.

        """
        prior = prior or {}
        valid = set(prior) <= {'vshift', 'sigma'}
        widths, centers = [], []
        for key in ('vshift', 'sigma'):
            val, center = prior.get(key), np.nan
            if isinstance(val, dict):
                valid &= set(val) == {'center', 'width'} and None not in val.values()
                val, center = val.get('width'), val.get('center')
            widths.append(np.inf if val is None else float(val))
            centers.append(np.nan if center is None else float(center))
        if not valid or min(widths) <= 0.:
            errmsg = (f"The prior of '{context}' must only contain 'vshift' and 'sigma', each one "
                      f"a positive width, null, or {{center, width}}, not {prior}.")
            log.critical(errmsg)
            raise ValueError(errmsg)
        return tuple(widths), tuple(centers)


    def _parse_initial(self, initial, context):
        """Parse the starting velocity shift and line width of a kinematic group."""
        if (not isinstance(initial, dict) or set(initial) != {'vshift', 'sigma'} or
                None in initial.values()):
            self._raise(f"the initial values of kinematic group '{context}' must be "
                        f'{{vshift, sigma}}, not {initial}.')
        return float(initial['vshift']), float(initial['sigma'])


    def _parse_test(self, test, context, defaults):
        """Parse the criteria for adopting a kinematic group."""
        test = test or {}
        if not isinstance(test, dict) or not set(test) <= set(defaults):
            self._raise(f"the test of kinematic group '{context}' can only have {', '.join(defaults)}, not {test}.")
        test = {key: default if test.get(key) is None else test[key] for key, default in defaults.items()}
        if test.get('nsigma', 1.) <= 0. or any(value < 0. for value in test.values()):
            self._raise(f"the test of kinematic group '{context}' must have nsigma > 0 and all "
                        f'other values >= 0, not {test}.')
        return test


    def core_lines(self, gname):
        """Names of the lines which the components in a kinematic group belong
        to, e.g., [OIII] 4959,5007 for their wings; empty for other lines. If one
        line of a doublet is included then so is the other, since they must have
        the same kinematics."""
        core = dict.fromkeys(self.components[line] for line in self.group_lines[gname]
                             if line in self.components)
        for ref, lines in self.paired_lines.items():
            if not core.keys().isdisjoint([ref, *lines]):
                core.update(dict.fromkeys([ref, *lines]))
        return list(core)


    def ratio_columns(self, line_table):
        """Return the output-catalog column names of the amplitude ratios.

        Includes both the fixed and the free (fitted) ratios whose two lines
        are present in ``line_table``, sorted by the rest wavelength of the
        constrained line.

        Parameters
        ----------
        line_table : :class:`astropy.table.Table`
            Emission-line table.

        Returns
        -------
        columns : list of str
            Upper-case column names, e.g. ``OII_DOUBLET_RATIO``.

        """
        restwave = dict(zip(line_table['name'], line_table['restwave']))
        entries = [entry for entry in self.amplitude_fixed + self.doublet_ratios
                   if entry.get('param_name') and
                   entry['line'] in restwave and entry['ref'] in restwave]
        entries.sort(key=lambda entry: restwave[entry['line']])
        return [entry['param_name'].upper() for entry in entries]


    def line_bounds(self, line_name):
        """Return ``(sigma_min, sigma_max, vshift_max)`` in km/s.

        The bounds are the same in every profile which fits the line, i.e.,
        except where it is in ``fixed_lines``.

        Raises
        ------
        ValueError
            If the line is not found anywhere in the constraint file.

        """
        if line_name not in self._line_bounds:
            raise ValueError(
                f"Line '{line_name}' not found in constraint file '{self.file}'")
        return self._line_bounds[line_name]


    def _check_doublet_kinematics(self):
        """Require both lines of every doublet to share one kinematic group.

        Doublet partners (``amplitude_constraints.fixed`` and
        ``amplitude_constraints.doublet_ratios``) are physically the same gas,
        so in every profile they must belong to the same kinematic group
        (global or profile-specific), or both be listed in ``fixed_lines``.
        A partner placed in another group or in ``free_lines`` would receive
        an independent velocity and line width. Lines with no placement at
        all are left to :meth:`_check_placements`.

        Raises
        ------
        ValueError
            If any doublet is split across kinematic placements.

        """
        pairs = [(entry['line'], entry['ref'])
                 for entry in self.amplitude_fixed + self.doublet_ratios]

        for profile_name, profile in self.profiles.items():
            placement = {}
            for prefix, groups in (('global.', self.global_kinematic_groups),
                                   (f'{profile_name}.', _getlist(profile, 'kinematic_groups'))):
                for g in groups:
                    for line_name in [g['anchor']] + _getlist(g, 'members'):
                        placement[line_name] = f'kinematic group {prefix}{g["name"]}'
            for line_name in list(self.global_free_lines) + _getlist(profile, 'free_lines'):
                placement[line_name] = f'free line {line_name}'
            for line_name in _getlist(profile, 'fixed_lines'):
                placement[line_name] = 'fixed_lines'

            for line, ref in pairs:
                if line not in placement or ref not in placement:
                    continue
                if placement[line] != placement[ref] or placement[line].startswith('free line'):
                    errmsg = (f"Constraint file {self.file}, profile '{profile_name}': "
                              f"doublet lines '{line}' ({placement[line]}) and '{ref}' "
                              f"({placement[ref]}) must belong to the same kinematic group.")
                    log.critical(errmsg)
                    raise ValueError(errmsg)


    def _check_placements(self):
        """Check the placement of every line, and get their roles and bounds.

        Returns
        -------
        roles : dict
            Role of every line to be fit.

        Raises
        ------
        ValueError
            If the file does not follow the rules listed at the top of it.

        """
        def _parse_bounds(bounds, prior_name, context):
            lo, hi = (float(bounds['sigma'][key]) for key in ('min', 'max'))
            vlo, vhi = (float(bounds['vshift'][key]) for key in ('min', 'max'))
            if not 0. <= lo < hi:
                self._raise(f'the sigma bounds of {context} must satisfy 0 <= min < max.')
            if not (vhi > 0. and vlo == -vhi):
                self._raise(f'the vshift bounds of {context} must be symmetric about zero.')
            vcenter, center = self.group_prior_center[prior_name]
            if abs(vcenter) > vhi or center < lo or center > hi: # False if NaN
                self._raise(f'the center of the prior of {context} is outside its bounds.')
            return lo, hi, vhi

        roles, self._line_bounds, initials = {}, {}, {}
        placed = {}
        for pname, profile in self.profiles.items():
            fitted = [] # (line, role, bounds, initial)
            for prefix, groups in (('global', self.global_kinematic_groups),
                                   (pname, _getlist(profile, 'kinematic_groups'))):
                for g in groups:
                    gname = f'{prefix}.{g["name"]}'
                    context = f"kinematic group '{gname}'"
                    if g.get('role') not in self.ROLES:
                        self._raise(f'{context} must have a role ({", ".join(self.ROLES)}), not '
                                    f'{g.get("role")}; files from before version 4.0.0 need to be updated.')
                    bounds = _parse_bounds(g['bounds'], gname, context)
                    initial = self.group_initial.get(gname)
                    if initial is not None and not (abs(initial[0]) <= bounds[2] and
                                                    bounds[0] <= initial[1] <= bounds[1]):
                        self._raise(f'the initial values of {context} are outside its bounds.')
                    fitted += [(line, g['role'], bounds, initial) for line in self.group_lines[gname]]

            free_lines = self.global_free_lines + _getlist(profile, 'free_lines')
            if free_lines:
                if self.default_role not in self.ROLES:
                    self._raise(f'global.default_role must be one of {", ".join(self.ROLES)}, not '
                                f'{self.default_role}; files from before version 4.0.0 need to be updated.')
                bounds = _parse_bounds(self.global_default_bounds, '', 'global.default_bounds')
                fitted += [(line, self.default_role, bounds, None) for line in free_lines]

            lines = [line for line, _, _, _ in fitted] + _getlist(profile, 'fixed_lines')
            duplicates = sorted({line for line in lines if lines.count(line) > 1})
            if duplicates:
                self._raise(f"profile '{pname}' has lines which are placed more than once: {duplicates}")
            placed[pname] = set(lines)

            for line, role, bounds, initial in fitted:
                if (roles.setdefault(line, role) != role or
                        self._line_bounds.setdefault(line, bounds) != bounds):
                    self._raise(f"line '{line}' must have the same role and bounds in every profile.")
                if initials.setdefault(line, initial) != initial:
                    self._raise(f"line '{line}' must have the same initial values in every profile.")

        everything = set().union(*placed.values())
        for pname, lines in placed.items():
            if lines != everything:
                self._raise(f"profile '{pname}' is missing lines which are in the other profiles: "
                            f'{sorted(everything - lines)}')
        if everything - set(roles):
            self._raise(f'lines which are not fit in any profile: {sorted(everything - set(roles))}')

        missing = sorted(set(self.components) - everything)
        if missing:
            self._raise(f'components which are not placed in any profile: {missing}')

        for gname, lines in self.droppable_lines.items():
            for ref, partners in self.paired_lines.items():
                if 0 < len({ref, *partners} & set(lines)) < 1 + len(partners):
                    self._raise(f"optional lines '{gname}' must have all the lines of a doublet, or none.")

        # test_broad_model compares the widths of narrow and broad H-alpha
        if _getlist(self.profiles.get('narrow_only', {}), 'fixed_lines'):
            missing = sorted({'halpha', 'halpha_broad'} - everything)
            if missing:
                self._raise("the lines which are only fit in 'narrow_broad' are tested using "
                            f'halpha and halpha_broad, but these are not fit: {missing}')

        for context, lines in (
                [(f"amplitude constraint of '{entry['line']}'", [entry['line'], entry['ref']])
                 for entry in self.amplitude_fixed + self.doublet_ratios] +
                [(f"moment group '{label}'", lines) for label, lines in self.moments.items()] +
                [(f"combined line '{label}'", lines) for label, lines in self.combined.items()] +
                [(f"optional lines '{gname}'", lines) for gname, lines in self.droppable_lines.items()]):
            unknown = sorted(set(lines) - everything)
            if unknown:
                self._raise(f'{context} references lines which are not fit: {unknown}')

        duplicates = sorted(set(self.combined) & {line.upper() for line in everything})
        if duplicates:
            self._raise(f'combined lines which have the same name as a line: {duplicates}')

        return roles


    def _check_known_lines(self, line_table):
        known = set(line_table['name'])
        unknown = sorted((set(self.line_roles) - set(self.components) | set(self.components.values())) - known)
        if unknown:
            self._raise(f'references lines which are not in the emission-line table: {unknown}')
        duplicates = sorted(set(self.components) & known)
        if duplicates:
            self._raise(f'components which are already in the emission-line table: {duplicates}')


    def add_components(self, line_table):
        """Add the components in the constraints file to a table of lines.

        Parameters
        ----------
        line_table : :class:`astropy.table.Table`
            Table of all the known emission lines; see
            :class:`fastspecfit.linetable.LineTable`.

        Returns
        -------
        line_table : :class:`astropy.table.Table`
            Table with a row for each component, which only differs from the row
            of the line itself by its name. It is the input table if there are
            no components.

        """
        self._check_known_lines(line_table)
        if not self.components:
            return line_table

        index = {name: iline for iline, name in enumerate(line_table['name'])}
        rows = line_table[[index[line] for line in self.components.values()]]
        rows['name'] = list(self.components)
        line_table = vstack((line_table, rows))
        line_table.sort('restwave', kind='stable') # each line before its components
        return line_table


    @staticmethod
    def get_test_columns(gname):
        """Names of the output columns with the change in chi2, the number of free
        parameters, and the S/N from the test of an optional kinematic group."""
        name = gname.partition('.')[2].upper()
        return f'DELTA_{name}CHI2', f'DELTA_{name}NDOF', f'{name}_SNR'


    def select_lines(self, line_table, columns=None):
        """Return the table of the emission lines to fit.

        Parameters
        ----------
        line_table : :class:`astropy.table.Table`
            Table of all the known emission lines; see
            :class:`fastspecfit.linetable.LineTable`.
        columns : iterable of str or None, optional
            Names of the columns of an existing catalog, to only select the
            lines which it has. This is needed if lines were added to the
            constraints file after the catalog was made.

        Returns
        -------
        line_table : :class:`astropy.table.Table`
            Subset of the input table and any additional components (see
            :meth:`add_components`), with two additional columns: ``role`` (one
            of :attr:`ROLES`) and ``nicename``, the title of the panel of the QA
            figure which shows the line.

        """
        line_table = self.add_components(line_table)
        line_table = line_table[np.isin(line_table['name'], list(self.line_roles))]
        line_table['role'] = [self.line_roles[name] for name in line_table['name']]

        restwave = dict(line_table.iterrows('name', 'restwave'))
        for label, lines in self.combined.items():
            if len({restwave[line] for line in lines}) > 1:
                self._raise(f"combined line '{label}' has lines with different wavelengths.")

        if columns is not None:
            columns = set(columns)
            measured = np.array([f'{name.upper()}_AMP' in columns for name in line_table['name']])
            if not np.all(measured):
                log.warning(f'Ignoring lines in {self.file} which are not in the catalog: '
                            f'{", ".join(line_table["name"][~measured])}')
                line_table = line_table[measured]

        # List each ion once per panel, e.g., HeI 4388,4471.
        titles = {}
        for plotgroup, label in line_table.iterrows('plotgroup', 'label'):
            ion, _, wave = label.replace(r'\lambda\lambda', r'\lambda').partition(r'-$\lambda$')
            waves = titles.setdefault(plotgroup, {}).setdefault(ion, [])
            if wave and wave not in waves:
                waves.append(wave)

        def _title(ions):
            labels = []
            for ion, waves in ions.items():
                wave = ','.join(waves)
                if wave:
                    ion += r'-$\lambda\lambda$' if ',' in wave else r'-$\lambda$'
                labels.append(ion + wave)
            return '+'.join(labels)

        line_table['nicename'] = [_title(titles[plotgroup]) for plotgroup in line_table['plotgroup']]

        return line_table


class EMFitTools(object):
    """Tools for fitting emission-line spectra from DESI spectroscopy.

    Builds and manages line models, parameter tables, tying relationships,
    doublet constraints, and fitting infrastructure for a set of spectral
    emission lines.

    Parameters
    ----------
    emline_table : :class:`astropy.table.Table`
        Table of emission lines to fit; see :meth:`EmlineConstraints.select_lines`.
    constraints : :class:`EmlineConstraints`
        Parsed kinematic constraint file providing kinematic groups,
        amplitude constraints, doublet ratio bounds, and fitting strategy.
    uniqueid : str or None, optional
        Unique identifier for the current object, used in log messages.
    stronglines : bool, optional
        If ``True``, restrict to strong lines only. Defaults to ``False``.

    """
    def __init__(self, emline_table, constraints, uniqueid=None, outfile_base='',
                 stronglines=False):

        self.line_table  = emline_table
        self.constraints = constraints
        self.uniqueid    = uniqueid
        self.outfile_base = outfile_base

        # restrict to just strong lines and assign to patches
        if stronglines:
            isstrong = self.line_table['isstrong'].value
            self.line_table = self.line_table[isstrong]

        # lines for which we want to measure non-parametric moments
        self.moment_lines = constraints.moments

        # Build some convenience (Boolean) arrays that we'll use in many places:
        line_role = self.line_table['role'].value
        line_isstrong = self.line_table['isstrong'].value

        self.isBroad = (line_role == 'broad') # broad UV/QSO lines
        self.isNarrow = (line_role == 'narrow')
        self.isBalmerBroad = (line_role == 'broad_balmer')

        line_names = self.line_table['name'].value

        # lines with their own starting values, i.e., not those of their role
        self.hasInitial = np.isin(line_names, list(constraints.line_initial))

        # strong lines added by the narrow+broad model (i.e., fixed to zero in
        # the narrow_only profile); used to test the narrow+broad model
        broad_model_lines = _getlist(constraints.profiles['narrow_only'], 'fixed_lines')
        self.isBroadModel_Strong = np.isin(line_names, broad_model_lines) & line_isstrong

        # mapping to enable fast lookup of line number by name
        self.line_map = { line_name : line_idx for line_idx, line_name in enumerate(line_names) }

        # info about tied doublet lines — sourced from the constraint file
        doublet_lines = {
            dr['line']: (dr['ref'], dr['param_name'])
            for dr in constraints.doublet_ratios
            if dr['line'] in self.line_map and dr['ref'] in self.line_map
        }

        # mapping from target -> source for all tied doublets
        doublet_src = np.full(len(self.line_table), -1, dtype=np.int32)
        for doublet_tgt in doublet_lines:
            target_line = self.line_map[ doublet_tgt ]
            src_line    = self.line_map[ doublet_lines[doublet_tgt][0] ]
            doublet_src[target_line] = src_line
        self.line_table['doublet_src'] = doublet_src

        # create sparse doublet target -> src map; this can
        # be used to map target to src amplitudes as well,
        # because ParamType.AMPLITUDE == 0
        self.doublet_idx = np.where(doublet_src != -1)[0]
        self.doublet_src = doublet_src[self.doublet_idx]

        # build parameter names for every line in the line table,
        amp_names = [ f"{line_name}_amp" for line_name in line_names ]

        # use ratio names instead of target line names for tied doublet amps
        for doublet_target in doublet_lines:
            amp_names[ self.line_map[doublet_target] ] = \
                doublet_lines[ doublet_target ][1] # ratio name

        vshift_names = [ f"{line_name}_vshift" for line_name in line_names ]
        sigma_names  = [ f"{line_name}_sigma"  for line_name in line_names ]

        param_names = list(chain(amp_names, vshift_names, sigma_names))

        # compute type of each parameter in the parameter table
        nlines = len(self.line_table)
        param_types = np.empty(3*nlines, dtype=ParamType)
        for t in ParamType:
            param_types[t*nlines:(t+1)*nlines] = t

        self.param_table = Table({
            'name' : param_names,
            'type' : param_types,
            'line' : np.tile(np.arange(nlines, dtype=np.int32), 3), # param's line in line_table
        }, copy=False)

        # assign each line in line_table the indices of its 3 params in the name list
        param_idx = np.empty((nlines, 3), dtype=np.int32)
        c = np.arange(nlines, dtype=np.int32)
        param_idx[:,ParamType.AMPLITUDE] = c
        param_idx[:,ParamType.VSHIFT]    = c + nlines
        param_idx[:,ParamType.SIGMA]     = c + 2*nlines
        self.line_table['params'] = param_idx

        # mapping from amplitude parameter index -> output catalog column name,
        # for lines whose amplitude is constrained by a fixed ratio to another line.
        self.amp_fixed_col = {}
        for fc in constraints.amplitude_fixed:
            pname = fc.get('param_name')
            if pname and fc['line'] in self.line_map:
                amp_idx = param_idx[self.line_map[fc['line']], ParamType.AMPLITUDE]
                self.amp_fixed_col[int(amp_idx)] = pname.upper()

        # needed by emlinemodel_bestfit()
        self.param_table['modelname'] = \
            np.array([ s.replace('_amp', '_modelamp').upper() for s in param_names ])


    def compute_inrange_lines(self, redshift, wavelims=(3600., 9900.), wavepad=5*0.8):
        """Record which lines fall within the observed wavelength range."""

        zlinewave = self.line_table['restwave'].value * (1. + redshift)

        self.line_in_range = \
            ((zlinewave > (wavelims[0] + wavepad)) & \
             (zlinewave < (wavelims[1] - wavepad)))


    def build_linemodels(self):
        """Build broad and narrow emission-line model tables, including all the
        optional kinematic groups but not the ``followers`` of the broad model;
        see :meth:`build_linemodel`.

        Returns
        -------
        linemodel_broad : :class:`astropy.table.Table`
            Line model using the ``narrow_broad`` constraint profile.
        linemodel_nobroad : :class:`astropy.table.Table`
            Line model using the ``narrow_only`` constraint profile.

        """
        return (self.build_linemodel('narrow_broad', exclude_lines=self.constraints.followers),
                self.build_linemodel('narrow_only'))


    def without_followers(self, linemodel):
        """Copy a line model and fix its ``followers`` to zero, to fit the kinematics
        of the lines which they follow. Followers which were released from their
        group (in the final pass) are not changed.

        """
        linemodel = linemodel.copy()
        for line in self.constraints.followers & set(self.line_map):
            amp, *kinematics = self.line_table['params'][self.line_map[line]]
            if np.any(linemodel['free'][kinematics]):
                continue
            params = [amp, *kinematics]
            linemodel['free'][params] = False
            linemodel['fixed'][params] = True
            linemodel['tiedtoparam'][params] = -1
            linemodel['tiedfactor'][params] = 0.
        return linemodel


    def hold_kinematics(self, linemodel, values, param_bounds):
        """Hold the velocity shift and width of every kinematic group with
        ``followers`` at the input values.

        Lines like narrow H-beta are on top of a much brighter broad line, whose
        profile is not exactly Gaussian, so if they affected the kinematics of the
        narrow lines they would fit this profile instead.

        Parameters
        ----------
        linemodel : :class:`astropy.table.Table`
            Line model.
        values : :class:`numpy.ndarray`
            Values of all the parameters, from a fit without the followers.
        param_bounds : :class:`numpy.ndarray`
            Bounds of all the parameters.

        Returns
        -------
        param_bounds : :class:`numpy.ndarray`
            Copy of the bounds, with the same upper and lower bound for each of these
            parameters.

        """
        param_bounds = param_bounds.copy()
        for line in self.constraints.followers & set(self.line_map):
            for param in self.line_table['params'][self.line_map[line]][1:]:
                source = linemodel['tiedtoparam'][param]
                if source != -1:
                    param_bounds[source] = np.clip(values[source], *param_bounds[source])
        return param_bounds


    def build_linemodel(self, profile_name, exclude_groups=(), separate=(), only_lines=None,
                        exclude_lines=()):
        """Build the emission-line model table of one constraint profile.

        Reads kinematic groups and amplitude constraints from
        ``self.constraints``. :meth:`compute_inrange_lines` must be called first.

        Parameters
        ----------
        profile_name : str
            Name of the profile.
        exclude_groups : iterable of str, optional
            Optional kinematic groups (e.g., ``'global.wing'``) whose lines are
            fixed to zero.
        separate : iterable of list of str, optional
            Sets of lines whose kinematics are not tied to those of the other
            lines of their kinematic group, only to each other.
        only_lines : iterable of str or None, optional
            If not ``None``, all the other lines are fixed to zero.
        exclude_lines : iterable of str, optional
            Lines which are fixed to zero, but not the other lines of their kinematic
            groups, even if one of these lines is the anchor.

        Returns
        -------
        linemodel : :class:`astropy.table.Table`
            Line model.

        """

        def create_model(tying_info, forceFixed=[]):
            """Given the tying info for the model and the list of
            in-range lines, determine which parameters of the model
            are fixed and free, and create the model's table.

            We fix all parameters for out-of-range lines to zero,
            unless the parameter is tied to a parameter for an
            in-range line.  We also allow the caller to specify
            parameters that should be fixed regardless.

            """

            n_params = len(self.param_table)
            isfixed = np.full(n_params, False, dtype=bool)

            tiedtoparam, tiedfactor, group_name = tying_info
            tied_mask   = (tiedtoparam != -1)
            tied_source = tiedtoparam[tied_mask]

            # fix any parameters explicitly listed by user and
            # propagate fixed status to their tied params
            if len(forceFixed) > 0:
                isfixed[forceFixed] = True
                isfixed[tied_mask] = isfixed[tied_source]

            # identify all params of out-of-range lines
            out_of_range_lines = ~self.line_in_range
            out_of_range_params = out_of_range_lines[self.param_table['line']]

            # for each param, count num of other params tied to it
            n_tied = np.bincount(tied_source, weights=np.ones_like(tied_source), minlength=n_params)

            # fix any parameters for an out-of-range line that are not the source of another
            # tied parameter
            isfixed[out_of_range_params & (n_tied == 0)] = True
            # for each param, count # of *fixed* params tied to it
            n_tied_fixed = np.bincount(tied_source, weights=isfixed[tied_mask], minlength=n_params)

            # Fix any parameter for an out-of-range line for which all its tied params
            # (if any) are fixed.
            isfixed[out_of_range_params & (n_tied == n_tied_fixed)] = True

            # finally, fix any doublet ratio whose source is fixed
            isfixed[self.doublet_idx] = isfixed[self.doublet_src]

            # delete tying relationships for fixed parameters
            tiedtoparam[isfixed] = -1

            istied = (tiedtoparam != -1)
            tiedfactor[~istied] = 0. # cosmetic cleanup

            # construct the final linemodel
            linemodel = Table({
                'free':       ~isfixed & ~istied,
                'fixed':      isfixed,
                'tiedtoparam': tiedtoparam.copy(), # we reuse these later
                'tiedfactor':  tiedfactor.copy(),
                'group_name':  group_name,
                'prior_sigma': self._prior_param(group_name, self.constraints.group_prior, np.inf),
                'prior_center': self._prior_param(group_name, self.constraints.group_prior_center, np.nan),
            }, copy=False)

            return linemodel


        def _build_tying_info(profile_name):
            """Build fresh tying arrays from the named constraint profile."""
            n_params    = len(self.param_table)
            tiedtoparam = np.full(n_params, -1, np.int32)
            tiedfactor  = np.empty(n_params, np.float64)
            group_name  = np.full(n_params, '', dtype=object)

            def _get_anchor(lines):
                # A strong line which is in range, if there is one, but not a line
                # which must move with the other line of a doublet.
                paired = set().union(*self.constraints.paired_lines.values())
                lines = [line for line in lines if line not in self.constraints.followers] or lines
                for line in lines:
                    iline = self.line_map[line]
                    if self.line_in_range[iline] and self.line_table['isstrong'][iline] and line not in paired:
                        return line
                return lines[0]

            def _tie_kinematics(groups, prefix):
                for g in groups:
                    if g['anchor'] not in self.line_map:
                        continue
                    gname = prefix + g['name']
                    # split off the lines with separate kinematics, if any
                    lines = [line for line in [g['anchor']] + _getlist(g, 'members')
                             if line in self.line_map and line not in exclude_lines]
                    subsets = []
                    for names in separate:
                        subsets.append([line for line in lines if line in names])
                        lines = [line for line in lines if line not in names]
                    subsets.append(lines)
                    for lines in subsets:
                        if len(lines) == 0:
                            continue
                        anchor = g['anchor'] if g['anchor'] in lines else _get_anchor(lines)
                        _, src_vshift, src_sigma = self.line_table['params'][self.line_map[anchor]]
                        for line in lines:
                            _, vshift, sigma = self.line_table['params'][self.line_map[line]]
                            group_name[vshift] = gname
                            group_name[sigma]  = gname
                            if line != anchor:
                                tiedfactor[vshift]  = 1.0
                                tiedtoparam[vshift] = src_vshift
                                tiedfactor[sigma]   = 1.0
                                tiedtoparam[sigma]  = src_sigma

            _tie_kinematics(self.constraints.global_kinematic_groups, prefix='global.')
            _tie_kinematics(_getlist(self.constraints.profiles[profile_name], 'kinematic_groups'),
                            prefix=f'{profile_name}.')

            for fc in self.constraints.amplitude_fixed:
                if fc['line'] not in self.line_map or fc['ref'] not in self.line_map:
                    continue
                line     = self.line_map[fc['line']]
                ref      = self.line_map[fc['ref']]
                amp_line = self.line_table['params'][line, ParamType.AMPLITUDE]
                amp_ref  = self.line_table['params'][ref,  ParamType.AMPLITUDE]
                tiedfactor[amp_line]  = fc['factor']
                tiedtoparam[amp_line] = amp_ref

            return tiedtoparam, tiedfactor, group_name

        fixed_lines = list(_getlist(self.constraints.profiles[profile_name], 'fixed_lines'))
        for gname in exclude_groups:
            fixed_lines += self.constraints.group_lines[gname]
        fixed_lines += list(exclude_lines)
        if only_lines is not None:
            fixed_lines += [line for line in self.line_map if line not in only_lines]
        forceFixed = []
        for line_name in fixed_lines:
            if line_name in self.line_map:
                for p in self.line_table['params'][self.line_map[line_name]]:
                    forceFixed.append(p)

        return create_model(_build_tying_info(profile_name), forceFixed)


    def _prior_param(self, group_name, group_values, amp_value):
        """Expand the ``(vshift, sigma)`` prior values of each kinematic group to
        all the parameters, with a constant value for the amplitudes."""
        values = np.full(len(self.param_table), amp_value)
        for iparam, (param_type, gname) in enumerate(zip(self.param_table['type'].value, group_name)):
            vshift, sigma = group_values[gname]
            if param_type == ParamType.VSHIFT:
                values[iparam] = vshift
            elif param_type == ParamType.SIGMA:
                values[iparam] = sigma
        return values


    @staticmethod
    def get_prior_mean(linemodel, initials):
        """Mean of the prior on each parameter, i.e., the center which is set in
        the constraints file, if any, or otherwise its initial value."""
        center = linemodel['prior_center'].value
        return np.where(np.isfinite(center), center, initials)


    def summarize_linemodel(self, linemodel):
        """Simple function to summarize an input linemodel."""

        def _print(line_mask):
            for line in np.where(line_mask)[0]:
                line_name   = self.line_table['name'][line]
                line_params = self.line_table['params'][line]

                for param in line_params:
                    param_name    = self.param_table['name'][param]
                    param_isfixed = linemodel['fixed'][param]
                    tiedtoparam   = linemodel['tiedtoparam'][param]

                    if tiedtoparam == -1: # not tied
                        print(f'{param_name:25s} ', end='')
                        print('FIXED' if param_isfixed else 'free')
                    else:
                        source_name = self.param_table['name'][tiedtoparam]
                        tiedfactor  = linemodel['tiedfactor'][param]
                        print(f'{param_name:25s} tied to {source_name:25s} '
                              f'with factor {tiedfactor:.4f}', end='')
                        print(' and FIXED' if param_isfixed else '')

        for title, line_mask in (('UV/QSO (broad) lines:', self.isBroad),
                                 ('Broad Balmer lines:', self.isBalmerBroad),
                                 ('Narrow lines:', self.isNarrow)):
            print('-' * len(title))
            print(title)
            print('-' * len(title))
            _print(line_mask)
            print()


    def _initial_guesses_and_bounds(self, linepix, coadd_flux, contpix=None,
                                    initial_linesigma_broad=3000.,
                                    initial_linesigma_narrow=150.,
                                    initial_linesigma_balmer_broad=1000.,
                                    initial_linevshift_broad=0.,
                                    initial_linevshift_narrow=0.,
                                    initial_linevshift_balmer_broad=0.,
                                    subtract_local_continuum=False):
        """Build data-informed initial parameter guesses and bounds for all in-range lines.

        The input line widths and velocity shifts are for each role, and are not
        used for kinematic groups with their own initial values.

        """
        from fastspecfit.util import quantile, median

        initials = np.empty(len(self.param_table), dtype=np.float64)
        bounds = np.empty((len(self.param_table), 2), dtype=np.float64)

        allow_negative = self.constraints.allow_negative

        maxamp = +1e5
        minamp = -maxamp if allow_negative else 0.

        initial_kinematics = {
            'narrow': (initial_linevshift_narrow, initial_linesigma_narrow),
            'broad': (initial_linevshift_broad, initial_linesigma_broad),
            'broad_balmer': (initial_linevshift_balmer_broad, initial_linesigma_balmer_broad),
        }

        for line_name, line_role, line_params in self.line_table.iterrows('name', 'role', 'params'):

            amp, vshift, sigma = line_params

            # initial values and bounds for line's parameters
            initials[amp] = 1.
            bounds[amp] = (minamp, maxamp)

            sigma_min, sigma_max, vshift_max = self.constraints.line_bounds(line_name)

            # The starting values of each role are from the line mask, which the lines
            # share, so they can be outside the bounds of this one.
            vshift0, sigma0 = self.constraints.line_initial.get(line_name, initial_kinematics[line_role])
            initials[vshift] = np.clip(vshift0, -vshift_max, vshift_max)
            initials[sigma] = np.clip(sigma0, sigma_min, sigma_max)
            bounds[vshift] = (-vshift_max, +vshift_max)
            bounds[sigma]  = (sigma_min, sigma_max)

        # Replace a priori initial values based on the data, with optional local
        # continuum subtraction.
        for linename in linepix.keys():

            onelinepix = linepix[linename]
            if contpix is not None:
                onecontpix = contpix[linename]

            if subtract_local_continuum:
                local = median(coadd_flux[onecontpix])
            else:
                local = 0.

            npix = len(onelinepix)
            if npix > 5:
                mnpx = np.maximum(onelinepix[npix//2]-3, 0)
                mxpx = np.minimum(onelinepix[npix//2]+3, onelinepix[-1])
                amp = np.max(coadd_flux[mnpx:mxpx] - local)
            else:
                amp = quantile(coadd_flux[onelinepix], 0.975) - local

            # update the bounds on the line-amplitude
            #bounds = [-np.min(np.abs(coadd_flux[linepix])), 3*np.max(coadd_flux[linepix])]
            # record our initial gueses and bounds for the amplitude, unless
            # they are nonsensical; with allow_negative the bounds are
            # symmetric about zero
            if allow_negative:
                mx = 5. * np.max(np.abs(coadd_flux[onelinepix] - local))
                use_guess = mx > np.abs(amp)
            else:
                mx = 5. * np.max(coadd_flux[onelinepix] - local)
                use_guess = mx >= 0. and amp >= 0. and mx > amp
            if use_guess:
                line = self.line_map[linename]
                amp_idx = self.line_table['params'][line, ParamType.AMPLITUDE]
                initials[amp_idx] = amp
                bounds[amp_idx] = np.array([-mx if allow_negative else 0., mx])

        # Lines which must be in emission, even if other lines can be negative.
        for line in self.constraints.nonnegative_lines & set(self.line_map):
            amp = self.line_table['params'][self.line_map[line], ParamType.AMPLITUDE]
            bounds[amp, 0] = 0.
            initials[amp] = max(initials[amp], 0.)

        # Doublet ratio bounds and initial values from the constraint file.
        doublet_bounds = {
            dr['param_name']: (float(dr['bounds']['min']), float(dr['bounds']['max']))
            for dr in self.constraints.doublet_ratios
        }
        doublet_initials = {
            dr['param_name']: float(dr['initial'])
            for dr in self.constraints.doublet_ratios
        }

        param_names = self.param_table['name'].value

        for iparam in self.doublet_idx:
            param_name = param_names[iparam]
            bounds[iparam]   = doublet_bounds[param_name]
            initials[iparam] = doublet_initials[param_name]

        # Make sure all parameters lie within their respective bounds.
        for iparam, param_name in enumerate(self.param_table['name'].value):
            iv = initials[iparam]
            lb, ub = bounds[iparam]
            if iv < lb:
                errmsg = \
                    f'Initial parameter {param_name} is outside its bound, ' + \
                    f'{iv:.2f} < {lb:.2f}.'
                log.critical(errmsg)
                raise ValueError(errmsg)

            if iv > ub:
                errmsg = \
                    f'Initial parameter {param_name} is outside its bound, ' + \
                    f'{iv:.2f} > {ub:.2f}.'
                log.critical(errmsg)
                raise ValueError(errmsg)

        return initials, bounds


    def optimize(self, linemodel,
                 initials, param_bounds,
                 obs_bin_centers,
                 obs_bin_fluxes,
                 obs_weights,
                 redshift,
                 resolution_matrices,
                 camerapix,
                 continuum_patches=None,
                 prior_mean=None,
                 ftol=1e-6, xtol=1e-4):
        """Fit the emission-line parameters.

        The amplitudes, doublet ratios, and continuum patches are solved for
        exactly at each step of an iterative fit of the velocity shifts and
        line widths; see :mod:`fastspecfit.emline_fit.solver`.

        Parameters
        ----------
        linemodel : :class:`astropy.table.Table`
            Line model table (modified in-place with fitted values).
        initials : :class:`numpy.ndarray`
            Initial parameter values for all parameters.
        param_bounds : :class:`numpy.ndarray`, shape (nparams, 2)
            Lower and upper bounds for all parameters.
        obs_bin_centers : :class:`numpy.ndarray`
            Center wavelength of each observed wavelength bin.
        obs_bin_fluxes : :class:`numpy.ndarray`
            Observed flux in each wavelength bin.
        obs_weights : :class:`numpy.ndarray`
            Per-bin weights (square root of inverse variance).
        redshift : float
            Redshift of the observed spectrum.
        resolution_matrices : tuple of :class:`fastspecfit.resolution.Resolution`
            Resolution matrices for each camera.
        camerapix : :class:`numpy.ndarray` of int
            Start and end wavelength bin indices for each camera.
        continuum_patches : dict or None, optional
            Patch pedestal parameters, or ``None`` if not used.
        prior_mean : :class:`numpy.ndarray` or None, optional
            Mean of the Gaussian prior on each velocity shift and line width;
            the standard deviations are in the ``'prior_sigma'`` column of
            ``linemodel``. Defaults to :meth:`get_prior_mean`.
        ftol : float, optional
            Stop when chi2 improves by less than this fraction.
        xtol : float, optional
            Stop when every velocity shift and line width changes by less than
            this many km/s.

        Returns
        -------
        linemodel : :class:`astropy.table.Table`
            The input ``linemodel`` with a ``'value'`` column added or updated,
            and metadata ``'obsamps'``, ``'line_fluxes'``, and ``'nfev'`` set.
        continuum_patches : dict
            Updated patch parameters (only returned if ``continuum_patches``
            was provided).

        """
        line_wavelengths = self.line_table['restwave'].value

        isFree      = linemodel['free'].value
        tiedtoparam = linemodel['tiedtoparam'].value
        tiedfactor  = linemodel['tiedfactor'].value

        params_mapping = EMLine_ParamsMapping(len(linemodel), isFree,
                                              tiedtoparam, tiedfactor,
                                              self.doublet_idx, self.doublet_src)
        nLineFree = np.sum(isFree)
        nPatches = len(continuum_patches) if continuum_patches is not None else 0
        nPatchFree = 2 * nPatches

        log_str = f"Optimizing {nLineFree} emission-line parameters"
        if nPatchFree > 0:
            log_str += f" and {nPatchFree} continuum patch parameters"
            log.debug(log_str)

        if nLineFree == 0:
            # corner case where all lines are out of the wavelength range, which can
            # happen at high redshift and with the red camera masked, e.g.,
            # iron/main/dark/6642/39633239580608311).
            linemodel.meta['nfev'] = 0
            linemodel.meta['obsamps'] = np.zeros(len(self.line_table))
            linemodel.meta['line_fluxes'] = np.zeros(len(self.line_table))
            linemodel['value'] = 0.
            if continuum_patches is None:
                return linemodel
            else:
                return linemodel, continuum_patches
        else:
            if prior_mean is None:
                prior_mean = self.get_prior_mean(linemodel, initials)

            solver = EMLine_Solver(obs_bin_centers, obs_bin_fluxes, obs_weights,
                                   redshift, line_wavelengths,
                                   resolution_matrices, camerapix,
                                   isFree, tiedtoparam, tiedfactor,
                                   self.doublet_idx, self.doublet_src,
                                   param_bounds, continuum_patches=continuum_patches,
                                   prior=(prior_mean, linemodel['prior_sigma'].value))
            bestparams, bestpatches, converged = solver.solve(initials, ftol=ftol, xtol=xtol)
            free_params = bestparams[isFree]

            if not converged:
                _loguid = f'{self.uniqueid},{self.outfile_base}' if self.outfile_base else str(self.uniqueid)
                log.warning(f'optimizer failed to converge [{_loguid}]')

            if continuum_patches is not None:
                continuum_patches['slope']     = bestpatches[:nPatches]
                continuum_patches['intercept'] = bestpatches[nPatches:]

            # translate free parame to full param array, but do NOT turn doublet
            # ratios into amplitudes yet, as out_linemodel needs them to be ratios
            parameters = params_mapping.mapFreeToFull(free_params, patchDoublets=False)

            linemodel['value'] = parameters.copy() # protect from changes below
            linemodel.meta['nfev'] = solver.nfev

            if continuum_patches is None:
                # convert doublet ratios to amplitudes
                parameters[self.doublet_idx] *= parameters[self.doublet_src]

                # Calculate the observed maximum amplitude for each
                # fitted spectral line after convolution with the
                # resolution matrix, and the pixel-integrated
                # line-flux.
                obsamps, line_fluxes = EMLine_find_peak_amplitudes_and_fluxes(
                    parameters, obs_bin_centers, redshift,
                    line_wavelengths, resolution_matrices,
                    camerapix)

                # add observed amplitudes as metadata, since they are
                # only relevant to amplitudes, and the
                # pixel-integrated line-fluxes
                linemodel.meta['obsamps'] = obsamps
                linemodel.meta['line_fluxes'] = line_fluxes
                return linemodel
            else:
                return linemodel, continuum_patches


    @staticmethod
    def chi2(linemodel, emlinewave, emlineflux, emlineivar, emlineflux_model,
             continuum_model=None, nfree_patches=0, return_dof=False):
        """Compute the reduced chi-squared of the emission-line fit."""

        nfree = np.sum(linemodel['free'])
        nfree += nfree_patches

        dof = np.sum(emlineivar > 0) - nfree

        if dof > 0:
            if continuum_model is None:
                flux_model = emlineflux_model
            else:
                flux_model = emlineflux_model + continuum_model
            chi2 = np.sum(emlineivar * (emlineflux - flux_model)**2) / dof
        else:
            chi2 = 0.

        if return_dof:
            return chi2, dof, nfree
        else:
            return chi2


    def bestfit(self, linemodel, redshift, emlinewave, resolution_matrix,
                camerapix, continuum_patches=None):
        """Construct the best-fitting emission-line spectrum from a linemodel."""

        line_parameters = linemodel['value'].copy()

        # convert doublet ratios to amplitudes
        line_parameters[self.doublet_idx] *= line_parameters[self.doublet_src]

        linewaves = self.line_table['restwave'].value

        emlineflux_best = EMLine_build_model(redshift, line_parameters, linewaves,
                                             emlinewave, resolution_matrix, camerapix,
                                             continuum_patches=continuum_patches)

        return emlineflux_best


    def line_snr(self, linemodel, redshift, emlinewave, emlineivar,
                 resolution_matrix, camerapix):
        """Return the (signed) S/N of every line amplitude at fixed kinematics.

        Covariances with neighboring lines are neglected; lines which are out of
        range or fully masked have zero S/N.

        """
        line_parameters = linemodel['value'].value.copy()
        # convert doublet ratios to amplitudes
        line_parameters[self.doublet_idx] *= line_parameters[self.doublet_src]

        lines = EMLine_MultiLines(line_parameters, emlinewave, redshift,
                                  self.line_table['restwave'].value,
                                  resolution_matrix, camerapix)
        snr = np.zeros(len(self.line_table))
        for iline in np.where(self.line_in_range)[0]:
            (s, e), model = lines.getLine(iline)
            snr[iline] = np.sqrt(np.sum(emlineivar[s:e] * model**2))

        return snr * np.sign(line_parameters[self.line_table['params'].value[:, ParamType.AMPLITUDE]])


    def emlinemodel_bestfit(self, fastfit, redshift, emlinewave, resolution_matrix,
                            camerapix, snrcut=None):
        """Construct the best-fitting emission-line model
        from a fitted result structure (used below, in QA, and in
        :func:`fastspecfit.models.build_models`). If ``resolution_matrix`` is
        ``None``, the lines have their intrinsic widths."""

        line_parameters = np.array([fastfit[param] for param in self.param_table['modelname'] ])

        # convert doublet ratios to amplitudes
        line_parameters[self.doublet_idx] *= line_parameters[self.doublet_src]

        if snrcut is not None:
            lineamps = line_parameters[:len(self.line_table)] # amplitude parameters
            line_names = self.line_table['name'].value
            lineamps_ivar = [fastfit[line_name.upper()+'_AMP_IVAR'] for line_name in line_names]
            lineamps[np.abs(lineamps) * np.sqrt(lineamps_ivar) < snrcut] = 0.

        linewaves = self.line_table['restwave'].value

        emlineflux_best = EMLine_build_model(redshift, line_parameters, linewaves,
                                             emlinewave, resolution_matrix, camerapix)

        return emlineflux_best


    def populate_emtable(self, fastfit, linemodel, emlineflux_model,
                         emlinewave, emlineflux, emlineivar,
                         specflux_nolines, redshift, resolution_matrices, camerapix,
                         results_monte=None, nminpix=7, nsigma=3., moment_nsigma=5.,
                         limitsigma_narrow_default=75., limitsigma_broad_default=1200.,
                         min_profile_frac=0.25, minsnr_cont_ew=1., absorbed=None):
        """Populate the output table with per-line flux measurements and uncertainties.

        If more than 30% of the pixels within ``nsigma`` of a line are masked,
        its pixel-level measurements are not reported, and its model-derived
        quantities are only reported if its parameters are all tied to other
        lines or if at least ``min_profile_frac`` of its (intrinsic) profile
        falls on unmasked pixels; otherwise, the line is dropped.

        ``absorbed`` pixels are masked, but ``emlineflux`` has the best-fitting
        model there, so the limit is 70% if the others are at most 30%. A line with
        any ``absorbed`` pixels must also satisfy ``min_profile_frac``, no matter how
        many pixels are masked or whether it is tied, because the absorption is
        often in the core of the line. The lines of a doublet are dropped together,
        and only if this is true of both.

        Equivalent widths are only reported if the continuum is positive and its
        signal-to-noise ratio is at least ``minsnr_cont_ew``, because they diverge
        when the continuum is close to zero.

        """
        from math import erf
        from fastspecfit.util import (centers2edges, sigmaclip, quantile,
                                      median, trapz)

        nline = len(self.line_table)
        nwave = len(emlinewave)
        dpixwave = median(np.diff(emlinewave)) # median pixel size [Angstrom]

        param_modelnames = self.param_table['modelname'].value


        def get_boundaries(A, v_lo, v_hi):
            """Find range (lo, hi) such that all pixels of A in range [v_lo,
            v_hi] lie in half-open interval [lo, hi).

            """
            return np.searchsorted(A, (v_lo, v_hi), side='right')


        def preprocess_linesigma(linesigma, linezwave, role):
            """Pre-process linesigma by using a default value when a line is
            dropped and computing the width (in Angstroms) used to compute
            various quantities like boxflux.

            """
            # if the line was dropped, use a default value
            if linesigma == 0.:
                limitsigma_narrow = limitsigma_narrow_default
                limitsigma_broad = limitsigma_broad_default
                if role == 'broad_balmer':
                    linesigma = limitsigma_broad
                else:
                    linesigma = limitsigma_narrow

            linesigma_ang = linesigma * linezwave / C_LIGHT  # [observed-frame Angstrom]

            # require at least 2 pixels
            if linesigma_ang < 2. * dpixwave:
                linesigma_ang_window = 2. * dpixwave
            else:
                linesigma_ang_window = linesigma_ang

            return linesigma, linesigma_ang, linesigma_ang_window


        def get_continuum_pixels(emlinewave_s, linezwave, linesigma_ang_window):
            """Compute the pixels belonging to the continuum.

            """
            slo, elo = get_boundaries(emlinewave_s,
                                      linezwave - 10. * linesigma_ang_window,
                                      linezwave - 3. * linesigma_ang_window)
            shi, ehi = get_boundaries(emlinewave_s,
                                      linezwave + 3. * linesigma_ang_window,
                                      linezwave + 10. * linesigma_ang_window)
            borderindx = np.hstack((slo + np.where(emlineivar_s[slo:elo] > 0.)[0],
                                    shi + np.where(emlineivar_s[shi:ehi] > 0.)[0]))
            return borderindx


        def get_profile_frac(linezwave, linesigma_ang_window):
            """Compute the fraction of the integrated (Gaussian) line-profile which
            falls on pixels which are not masked in the original spectrum.

            """
            lo, hi = get_boundaries(emlinewave_s,
                                    linezwave - 5. * linesigma_ang_window,
                                    linezwave + 5. * linesigma_ang_window)
            good = lo + np.where(emlineivar_s[lo:hi] > 0.)[0]
            profile = np.exp(-0.5 * ((emlinewave_s[good] - linezwave) / linesigma_ang_window)**2)
            return np.sum(profile * dwaves[good]) / (np.sqrt(2. * np.pi) * linesigma_ang_window)


        # Where the cameras overlap, we have to account for the
        # variable pixel size by sorting in wavelength.
        Wsrt = np.argsort(emlinewave)

        emlinewave_s = emlinewave[Wsrt]
        emlineflux_s = emlineflux[Wsrt]
        emlineivar_s = emlineivar[Wsrt]
        nodata_s = emlineivar_s == 0.
        if absorbed is not None:
            nodata_s &= ~absorbed[Wsrt]
        emlineflux_model_s = emlineflux_model[Wsrt]
        specflux_nolines_s = specflux_nolines[Wsrt]

        dwaves = np.diff(centers2edges(emlinewave_s))

        values = linemodel['value'].value
        obsamps = linemodel.meta['obsamps']
        line_fluxes = linemodel.meta['line_fluxes']

        parameters = values.copy()
        parameters[self.doublet_idx] *= parameters[self.doublet_src]

        if results_monte is not None:
            (values_monte, obsamps_monte, line_fluxes_monte, emlineflux_monte, \
             specflux_nolines_monte) = results_monte

            values_ivar = monte_ivar(values_monte)
            obsamps_ivar = monte_ivar(obsamps_monte)

            parameters_monte = values_monte.copy()
            parameters_monte[:, self.doublet_idx] *= parameters_monte[:, self.doublet_src]

            emlineflux_monte_s = emlineflux_monte[:, Wsrt]
            specflux_nolines_monte_s = specflux_nolines_monte[:, Wsrt]


        # initialize the line-stats table
        line_stats = Table()
        for stat in ['Z', 'SIGMA']:
            for groupname in ['NARROW', 'BROAD', 'UV']:
                line_stats[f'{groupname}_{stat}'] = np.zeros(1, 'f4')
                line_stats[f'{groupname}_{stat}RMS'] = np.zeros(1, 'f4')
        narrow_stats, broad_stats, uv_stats = [], [], []
        # additional components and optional groups are not included in the averages
        optional_lines = set(self.constraints.components).union(
            *(self.constraints.group_lines[gname] for gname in self.constraints.group_tests))

        # Find the lines which are mostly absorbed. Do this before the loop below,
        # which changes the parameters of the lines which are dropped.
        mostly_absorbed = np.zeros(nline, bool)
        if absorbed is not None and np.any(absorbed):
            absorbedwave = emlinewave[absorbed]
            affected, profile_frac = np.zeros(nline, bool), np.zeros(nline)
            for iline in np.where(self.line_in_range)[0]:
                restwave, role = self.line_table['restwave'][iline], self.line_table['role'][iline]
                line_amp, line_vshift, line_sigma = self.line_table['params'][iline]
                if np.abs(obsamps[line_amp]) <= TINY:
                    continue
                linezwave = restwave * (1. + redshift) * (1. + values[line_vshift] / C_LIGHT)
                _, _, linesigma_ang_window = preprocess_linesigma(values[line_sigma], linezwave, role)
                affected[iline] = np.any(np.abs(absorbedwave - linezwave) < nsigma * linesigma_ang_window)
                profile_frac[iline] = get_profile_frac(linezwave, linesigma_ang_window)
            mostly_absorbed = affected & (profile_frac < min_profile_frac)
            for ref, partners in self.constraints.paired_lines.items():
                doublet = [self.line_map[name] for name in (ref, *partners) if name in self.line_map]
                if np.any(mostly_absorbed[doublet]):
                    mostly_absorbed[doublet] = np.max(profile_frac[doublet]) < min_profile_frac

        # iterate on each line
        for iline, (name, restwave, role) in \
            enumerate(self.line_table.iterrows('name', 'restwave', 'role')):

            linename = name.upper()
            line_amp, line_vshift, line_sigma = self.line_table['params'][iline]

            def get_fluxes(values, parameters, obsamps, line_fluxes, emlineflux_s,
                           specflux_nolines_s, return_extras=False):
                """ Get all the computed fluxes associated with the current line.  Return the
                fluxes along with some intermediate quantities if return_extras is True.  (The
                extras are needed only if we are not using this function in Monte Carlo iteration.)

                """
                linez = (1. + redshift) * (1. + values[line_vshift] / C_LIGHT) - 1.
                linezwave = restwave * (1. + linez)
                linesigma0 = values[line_sigma] # original value [km/s]

                linesigma, linesigma_ang, linesigma_ang_window = \
                    preprocess_linesigma(linesigma0, linezwave, role)

                line_s, line_e = get_boundaries(emlinewave_s,
                                                linezwave - nsigma * linesigma_ang_window,
                                                linezwave + nsigma * linesigma_ang_window)

                # all the pixels, including any (interpolated) masked pixels
                patchindx = np.arange(line_s, line_e)

                # default values to return if not computed below
                emlineflux_patch = []
                boxflux = 0.
                flux = 0.
                cont, clipflux = 0., []

                # Intrinsic line flux: integral of the log-Gaussian
                # = sqrt(2*pi) * A * sigma * lambda*, independent of the resolution matrix.
                # Computed from model parameters alone so it is available even when the
                # local pixel window is heavily masked.
                if np.abs(obsamps[line_amp]) > TINY:
                    flux = np.sqrt(2. * np.pi) * parameters[line_amp] * linezwave * linesigma0 / C_LIGHT

                # Are the pixels too heavily masked?
                if (line_s == line_e or np.sum(nodata_s[line_s:line_e]) > 0.3 * (line_e - line_s) or
                        np.sum(emlineivar_s[line_s:line_e] == 0.) > 0.7 * (line_e - line_s)):
                    patchindx = [] # return null patch
                else:
                    if len(patchindx) >= nminpix: # magic number: require at least XX pixels centered on the line
                        # boxcar integration of the flux
                        dwaves_patch = dwaves[patchindx]
                        emlineflux_patch = emlineflux_s[patchindx]
                        boxflux = np.sum(emlineflux_patch * dwaves_patch)

                        # next, get the continuum level
                        borderindx = get_continuum_pixels(emlinewave_s, linezwave, linesigma_ang_window)
                        if len(borderindx) >= nminpix: # require at least XX pixels to get the continuum level
                            clipflux, _ = sigmaclip(specflux_nolines_s[borderindx], low=3., high=3.)
                            if len(clipflux) == 0:
                                clipflux = specflux_nolines_s[borderindx]
                            cont = np.mean(clipflux)

                # needed by all code, including Monte Carlo
                res = (boxflux, flux, cont)

                if return_extras:
                    # needed by non-Monte Carlo code
                    extras = (linez, linesigma, linesigma_ang, patchindx, clipflux)
                    return (res, extras)
                else:
                    return res


            # zero out out-of-range lines
            if not self.line_in_range[iline]:
                obsamps[line_amp] = 0.
                line_fluxes[line_amp] = 0.
                parameters[line_amp] = 0.
                values[line_amp] = 0.
                values[line_vshift] = 0.
                values[line_sigma] = 0.
                continue

            def write_doublet_ratio():
                """Special-case: populate the results table with the 'free' doublet
                ratio parameters, but only if the line is not dropped, because
                emlinemodel_bestfit uses the ratio to get the amplitude.

                """
                if self.line_table['doublet_src'][iline] != -1:
                    fastfit[param_modelnames[line_amp]] = values[line_amp]
                    if results_monte is not None:
                        doublet_ivar = values_ivar[line_amp]
                        if doublet_ivar < F32MAX:
                            fastfit[f'{param_modelnames[line_amp]}_IVAR'] = doublet_ivar

            # Store the fixed amplitude ratio for amplitude-constrained lines
            # (e.g. [OIII] 4959, [NII] 6548, [OII] 7330).  The column name
            # comes from amplitude_constraints.fixed[].param_name in the YAML,
            # and the ratio is line / ref, as for the free doublet ratios.
            col = self.amp_fixed_col.get(line_amp)
            if col is not None:
                fastfit[col] = linemodel['tiedfactor'][line_amp]
                fastfit[f'{col}_IVAR'] = 0.  # not optimized


            (boxflux, flux, cont), extras = get_fluxes(
                values, parameters, obsamps, line_fluxes, emlineflux_s,
                specflux_nolines_s, return_extras=True)

            (linez, linesigma, linesigma_ang, patchindx, clipflux) = extras

            if mostly_absorbed[iline]:
                patchindx = []

            npix = len(patchindx)
            goodindx = np.array(patchindx, dtype=int)
            goodindx = goodindx[emlineivar_s[goodindx] > 0.] # unmasked pixels
            fastfit[f'{linename}_NPIX'] = len(goodindx)

            # If the local pixel window is too heavily masked, the pixel-level
            # measurements (BOXFLUX, CONT, EW, CHI2) are unavailable. However, the
            # model-derived quantities (AMP, VSHIFT, SIGMA, MODELAMP, FLUX) are
            # still valid if all three parameters of this line are tied to other
            # lines, or if enough of the line-profile is unmasked to constrain
            # its amplitude (e.g., if the line is itself a kinematic anchor).
            if npix == 0:
                all_tied = (linemodel['tiedtoparam'][line_amp]    != -1 and
                            linemodel['tiedtoparam'][line_vshift] != -1 and
                            linemodel['tiedtoparam'][line_sigma]  != -1)
                if mostly_absorbed[iline]:
                    keep = False
                elif all_tied:
                    keep = True
                elif np.abs(obsamps[line_amp]) > TINY:
                    linezwave = restwave * (1. + linez)
                    _, _, linesigma_ang_window = preprocess_linesigma(
                        values[line_sigma], linezwave, role)
                    keep = get_profile_frac(linezwave, linesigma_ang_window) >= min_profile_frac
                else:
                    keep = False

                if keep:
                    fastfit[f'{linename}_AMP']      = obsamps[line_amp]
                    fastfit[f'{linename}_VSHIFT']   = values[line_vshift]
                    fastfit[f'{linename}_SIGMA']    = values[line_sigma]
                    fastfit[f'{linename}_MODELAMP'] = parameters[line_amp]
                    fastfit[f'{linename}_FLUX']     = flux
                    write_doublet_ratio()
                    if results_monte is not None:
                        amp_ivar = obsamps_ivar[line_amp]
                        vshift_ivar  = values_ivar[line_vshift]
                        sigma_ivar   = values_ivar[line_sigma]
                        if amp_ivar < F32MAX:
                            fastfit[f'{linename}_AMP_IVAR']    = amp_ivar
                        if vshift_ivar < F32MAX:
                            fastfit[f'{linename}_VSHIFT_IVAR'] = vshift_ivar
                        if sigma_ivar < F32MAX:
                            fastfit[f'{linename}_SIGMA_IVAR']  = sigma_ivar
                        if np.abs(obsamps[line_amp]) > TINY:
                            flux_monte = [get_fluxes(vv, pp, oo, fl, lf, sfnl)[1] for vv, pp, oo, fl, lf, sfnl in
                                          zip(values_monte, parameters_monte, obsamps_monte,
                                              line_fluxes_monte, emlineflux_monte_s,
                                              specflux_nolines_monte_s)]
                            flux_ivar = monte_ivar(flux_monte)
                            if flux_ivar < F32MAX:
                                fastfit[f'{linename}_FLUX_IVAR'] = flux_ivar
                else:
                    obsamps[line_amp] = 0.
                    parameters[line_amp] = 0.
                    values[line_amp] = 0.
                    values[line_vshift] = 0.
                    values[line_sigma] = 0.
                continue

            flux_ivar, cont_ivar = 0., 0. # defaults if not computed below

            if npix >= nminpix: # magic number: require at least XX pixels centered on the line
                fastfit[f'{linename}_AMP'] = obsamps[line_amp]
                fastfit[f'{linename}_VSHIFT'] = values[line_vshift]
                fastfit[f'{linename}_SIGMA'] = values[line_sigma]
                fastfit[f'{linename}_MODELAMP'] = parameters[line_amp]
                write_doublet_ratio()

                fastfit[f'{linename}_BOXFLUX'] = boxflux
                fastfit[f'{linename}_FLUX'] = flux
                fastfit[f'{linename}_CONT'] = cont

                if results_monte is not None:
                    res = [get_fluxes(vv, pp, oo, fl, lf, sfnl) for  vv, pp, oo, fl, lf, sfnl in
                           zip(values_monte, parameters_monte, obsamps_monte,
                               line_fluxes_monte, emlineflux_monte_s,
                               specflux_nolines_monte_s)]
                    boxflux_monte, flux_monte, cont_monte = tuple(zip(*res))
                    flux_monte = np.array(flux_monte)
                    cont_monte = np.array(cont_monte)

                    # Compute the inverse variances of the line-fitting results.
                    amp_ivar = obsamps_ivar[line_amp]
                    vshift_ivar = values_ivar[line_vshift]
                    sigma_ivar = values_ivar[line_sigma]
                    boxflux_ivar = monte_ivar(boxflux_monte)
                    if amp_ivar < F32MAX:
                        fastfit[f'{linename}_AMP_IVAR'] = amp_ivar
                    if vshift_ivar < F32MAX:
                        fastfit[f'{linename}_VSHIFT_IVAR'] = vshift_ivar
                    if sigma_ivar < F32MAX:
                        fastfit[f'{linename}_SIGMA_IVAR'] = sigma_ivar
                    if boxflux_ivar < F32MAX:
                        fastfit[f'{linename}_BOXFLUX_IVAR'] = boxflux_ivar
                else:
                    amp_ivar = 0.

                # require amp != 0 (line not dropped) to compute the flux and chi2
                if np.abs(obsamps[line_amp]) > TINY:
                    chi2 = np.sum(emlineivar_s[goodindx] * (emlineflux_s[goodindx] - emlineflux_model_s[goodindx])**2)
                    fastfit[f'{linename}_CHI2'] = chi2

                    if results_monte is not None:
                        flux_ivar = monte_ivar(flux_monte)
                        if flux_ivar < F32MAX:
                            fastfit[f'{linename}_FLUX_IVAR'] = flux_ivar

                    # keep track of sigma and z but only using XX-sigma lines
                    linesnr = obsamps[line_amp] * np.sqrt(amp_ivar)
                    if linesnr > 1.5 and name not in optional_lines:
                        stats = {'narrow': narrow_stats, 'broad': uv_stats, 'broad_balmer': broad_stats}[role]
                        stats.append((linesigma, linez))

            if results_monte is not None:
                cont_ivar = monte_ivar(cont_monte)
                if cont_ivar < F32MAX:
                    fastfit[f'{linename}_CONT_IVAR'] = cont_ivar

            if cont_ivar > 0. and cont * np.sqrt(cont_ivar) >= minsnr_cont_ew:
                if flux != 0. and flux_ivar > 0.:
                    # add the uncertainties in the flux and continuum in quadrature
                    ew = flux / cont / (1. + redshift) # rest frame [A]
                    fastfit[f'{linename}_EW'] = ew

                    if results_monte is not None:
                        I = cont_monte != 0.
                        if np.sum(I) > 2:
                            ew_monte = flux_monte[I] / cont_monte[I] / (1. + redshift) # rest frame [A]
                            ew_ivar = monte_ivar(ew_monte)
                            if ew_ivar < F32MAX:
                                fastfit[f'{linename}_EW_IVAR'] = ew_ivar


        # Measure moments for the set of lines in self.moment_lines. We need a
        # separate loop because for one "line" (MgII) we actually want the full
        # doublet.
        for moment_col, moment_line_names in self.moment_lines.items():
            moment_lines = [ self.line_map[name] for name in moment_line_names if name in self.line_map ]
            if len(moment_lines) == 0:
                continue

            restwave = np.mean(self.line_table['restwave'][moment_lines])
            mline = self.line_table[moment_lines[0]] # take the zeroth line in the case of a doublet

            _, line_vshift, line_sigma = mline['params']
            role = mline['role']

            def get_moments(values, emlineflux_s):
                """Get first three (non-parametric) moments of the flux
                distribution in a given patch centered on a given line.

                """
                linezwave = restwave * (1. + redshift) * (1. + values[line_vshift] / C_LIGHT)
                linesigma = values[line_sigma] # [km/s]

                linesigma, _, linesigma_ang_window = preprocess_linesigma(
                    linesigma, linezwave, role)

                ss, ee = get_boundaries(emlinewave_s,
                                        linezwave - moment_nsigma * linesigma_ang_window,
                                        linezwave + moment_nsigma * linesigma_ang_window)

                ww = emlinewave_s[ss:ee]
                ff = emlineflux_s[ss:ee]
                patchnorm = np.sum(ff)
                if patchnorm == 0.: # could happen I guess
                    return 0., 0., 0.
                else:
                    # compute the first three moments of the distribution
                    moment1 = np.sum(ww * ff) / patchnorm               # [Angstrom]
                    moment2 = np.sum((ww-moment1)**2 * ff) / patchnorm  # [Angstrom**2]
                    moment3 = np.sum((ww-moment1)**3 * ff) / patchnorm  # [Angstrom**3]
                    return moment1, moment2, moment3


            moment1, moment2, moment3 = get_moments(values, emlineflux_s)

            for n, mom in enumerate((moment1, moment2, moment3)):
                fastfit[f'{moment_col}_MOMENT{n+1}'] = mom

            if results_monte is not None:
                res = [get_moments(v, ef) for v, ef in zip(values_monte, emlineflux_monte_s)]
                moments_monte = tuple(zip(*res))

                for n, mom_monte in enumerate(moments_monte):
                    mom_ivar = monte_ivar(mom_monte)
                    if mom_ivar < F32MAX:
                        fastfit[f'{moment_col}_MOMENT{n+1}_IVAR'] = mom_ivar

        # Measure the sum of several components of the same line.
        for label, names in self.constraints.combined.items():
            # only use the components which were measured, above
            I = np.array([self.line_map[name] for name in names if name in self.line_map and
                          fastfit[f'{name.upper()}_MODELAMP'] != 0.], dtype=int)
            if len(I) == 0:
                continue
            params = self.line_table['params'].value[I]
            linewave = self.line_table['restwave'][I[0]] * (1. + redshift)
            for col, value in zip(COMBINED_COLUMNS, combine_components(*parameters[params.T], linewave)):
                fastfit[f'{label}_{col}'] = value

            if results_monte is not None:
                res = np.array([combine_components(*pp[params.T], linewave) for pp in parameters_monte])
                for col, value_monte in zip(COMBINED_COLUMNS, res.T):
                    # the width and velocity shift are zero if the flux is negative
                    if fastfit[f'{label}_{col}'] != 0.:
                        good = value_monte != 0.
                        if np.sum(good) > 2:
                            value_ivar = monte_ivar(value_monte[good])
                            if value_ivar < F32MAX:
                                fastfit[f'{label}_{col}_IVAR'] = value_ivar

        # get the per-group average emission-line redshifts and velocity widths
        for stats, groupname in zip((narrow_stats, broad_stats, uv_stats),
                                    ('NARROW', 'BROAD', 'UV')):
            if len(stats) > 0:
                stats = np.array(stats)
                sigmas = stats[:, 0]
                redshifts = stats[:, 1]

                line_stats[f'{groupname}_SIGMA'] = np.mean(sigmas)
                line_stats[f'{groupname}_SIGMARMS'] = np.std(sigmas)
                line_stats[f'{groupname}_Z'] = np.mean(redshifts)
                line_stats[f'{groupname}_ZRMS'] = np.std(redshifts)
            else:
                line_stats[f'{groupname}_Z'] = redshift


        return line_stats


# Measurements returned by combine_components, i.e., the suffixes of the columns.
COMBINED_COLUMNS = ('FLUX', 'VSHIFT', 'FWHM')


def combine_components(amps, vshifts, sigmas, linewave):
    """Measure the sum of several components of one emission line.

    These are the intrinsic properties of the model, i.e., without the
    instrumental resolution.

    Parameters
    ----------
    amps, vshifts, sigmas : :class:`numpy.ndarray`
        Model amplitude, velocity shift [km/s], and line width [km/s] of each
        component.
    linewave : float
        Rest wavelength of the line times (1+z) [Angstrom].

    Returns
    -------
    flux : float
        Total flux, in the units of the amplitudes times Angstrom.
    vshift : float
        Flux-weighted mean velocity shift [km/s].
    fwhm : float
        Full width at half maximum [km/s], i.e., the separation of the first and
        last velocities where the profile is half of its peak.

    The width and velocity shift are zero if the total flux is not positive.

    """
    fluxes = np.sqrt(2. * np.pi) * amps * linewave * (1. + vshifts / C_LIGHT) * sigmas / C_LIGHT
    flux = np.sum(fluxes)

    good = sigmas > 0.
    if flux <= 0. or not np.any(good):
        return flux, 0., 0.
    vshift = np.sum(fluxes * vshifts) / flux

    # The components are Gaussian in the logarithm of the wavelength. Sample
    # each one finely, since their widths can be very different.
    amps, sigmas = amps[good], sigmas[good]
    centers = C_LIGHT * np.log1p(vshifts[good] / C_LIGHT)
    vel = np.unique(centers[:, np.newaxis] + sigmas[:, np.newaxis] * np.linspace(-5., 5., 501))
    profile = np.sum(amps[:, np.newaxis] * np.exp(
        -0.5 * ((vel - centers[:, np.newaxis]) / sigmas[:, np.newaxis])**2), axis=0)

    half = 0.5 * np.max(profile)
    I = np.where(profile >= half)[0]
    lo, hi = I[0], I[-1]
    if half <= 0. or lo == 0 or hi == len(vel) - 1:
        return flux, vshift, 0.
    vlo = np.interp(half, profile[[lo-1, lo]], vel[[lo-1, lo]])
    vhi = np.interp(half, profile[[hi+1, hi]], vel[[hi+1, hi]])

    return flux, vshift, vhi - vlo


def synthphot_spectrum(phot, data, specphot, modelwave, modelflux, smoothflux):
    """Synthesize broadband photometry from the observed (coadded) spectrum and from
    the best-fitting continuum + emission-line model.

    The flux of the observed spectrum is zero in masked pixels, so replace these
    pixels with the best-fitting model, including the smooth continuum.

    """
    filters = phot.synth_filters[data['photsys']]

    masked = data['coadd_ivar'] <= 0.
    obsflux = np.where(masked, modelflux + smoothflux, data['coadd_flux'])

    synthmag = Photometry.to_nanomaggies(
        Photometry.get_ab_maggies(filters, obsflux / FLUXNORM, modelwave))
    model_synthmag = Photometry.to_nanomaggies(
        Photometry.get_ab_maggies(filters, modelflux / FLUXNORM, modelwave))

    for iband, band in enumerate(phot.synth_bands):
        bname =  band.upper()
        specphot[f'FLUX_SYNTH_{bname}'] = synthmag[iband] # * 'nanomaggies'
        specphot[f'FLUX_SYNTH_SPECMODEL_{bname}'] = model_synthmag[iband] # * 'nanomaggies'


def coadded_wavelengths(coadd_wave):
    """Wavelengths of the coadded model spectra.

    Assumes constant dispersion in wavelength.

    Parameters
    ----------
    coadd_wave : :class:`numpy.ndarray`
        Wavelengths of the camera-coadded spectrum in Angstroms.

    Returns
    -------
    :class:`numpy.ndarray`
        Uniform wavelengths in Angstroms, without the round-off.

    """
    minwave = np.floor(np.min(coadd_wave) * 1000.) / 1000
    maxwave = np.floor(np.max(coadd_wave) * 1000.) / 1000
    dwave = np.round(coadd_wave[1] - coadd_wave[0], decimals=3)

    npix = int(np.round((maxwave-minwave)/dwave)) + 1
    return minwave + dwave * np.arange(npix, dtype=np.float64)


def build_coadded_models(data, emlinewave, emlineflux_model, continuum_flux,
                         smooth_continuum_flux):
    """Interpolate per-camera model spectra onto a uniform wavelength grid.

    Assumes constant dispersion in wavelength.

    """
    from astropy.table import Column

    # I believe that all the elements of the coadd_wave vector are contained
    # within one or more of the per-camera wavelength vectors, and so we
    # should be able to simply map our model spectra with no
    # interpolation. However, because of round-off, etc., it's probably
    # easiest to use np.interp.
    coadd_waves = data['coadd_wave']
    wave_out = coadded_wavelengths(coadd_waves)
    npix = len(wave_out)
    minwave = wave_out[0]
    dwave = np.round(coadd_waves[1] - coadd_waves[0], decimals=3)

    wavesrt = np.argsort(emlinewave)
    sorted_waves = emlinewave[wavesrt]
    continuum_out = np.interp(wave_out, sorted_waves, continuum_flux[wavesrt])
    smooth_continuum_out = np.interp(wave_out, sorted_waves, smooth_continuum_flux[wavesrt])
    emlineflux_out = np.interp(wave_out, sorted_waves, emlineflux_model[wavesrt])

    spectra_out = Table(
        # ensure that these columns will stack as rows when
        # we vstack the Tables for different spectra, rather
        # than being concatenated into one long row.
        data=(
            Column(name='CONTINUUM', dtype='f4',
                   data=continuum_out.reshape(1, npix)),
            Column(name='SMOOTHCONTINUUM', dtype='f4',
                   data=smooth_continuum_out.reshape(1, npix)),
            Column(name='EMLINEMODEL', dtype='f4',
                   data=emlineflux_out.reshape(1, npix))
        ),
        # all these header cards need to be 2-element tuples (value, comment),
        # otherwise io.write_fastspecfit will crash
        meta = {
            'NAXIS1': (npix, 'number of pixels'),
            'NAXIS2': (npix, 'number of models'),
            'NAXIS3': (npix, 'number of objects'),
            'BUNIT':  ('10**-17 erg/(s cm2 Angstrom)', 'flux unit'),
            'CUNIT1': ('Angstrom', 'wavelength unit'),
            'CTYPE1': ('WAVE', 'type of axis'),
            'CRVAL1': (minwave, 'wavelength of pixel CRPIX1 (Angstrom)'),
            'CRPIX1': (0, '0-indexed pixel number corresponding to CRVAL1'),
            'CDELT1': (dwave, 'pixel size (Angstrom)'),
            'DC-FLAG': (0, '0 = linear wavelength vector'),
            'AIRORVAC': ('vac', 'wavelengths in vacuum (vac)')
        },
        copy=False
    )

    return wave_out, continuum_out, emlineflux_out, spectra_out


def test_broad_model(EMFit,
                     linemodel_nobroad, emlineflux_model_nobroad,
                     linemodel_broad, emlineflux_model_broad,
                     emlinewave, emlineflux, emlineivar, redshift,
                     minsnr_balmer_broad, minsigma_balmer_broad, nsigma=4.):
    """Test whether the broad Balmer-line model is preferred over the narrow-only model.

    Parameters
    ----------
    EMFit : :class:`EMFitTools`
        Emission-line fitting tools instance.
    linemodel_nobroad : :class:`astropy.table.Table`
        Fitted narrow-only line model.
    emlineflux_model_nobroad : :class:`numpy.ndarray`
        Best-fit model fluxes from the narrow-only fit.
    linemodel_broad : :class:`astropy.table.Table`
        Fitted broad + narrow line model.
    emlineflux_model_broad : :class:`numpy.ndarray`
        Best-fit model fluxes from the broad fit.
    emlinewave : :class:`numpy.ndarray`
        Observed wavelength array in Angstroms.
    emlineflux : :class:`numpy.ndarray`
        Observed emission-line flux array.
    emlineivar : :class:`numpy.ndarray`
        Inverse variance of the emission-line flux.
    redshift : float
        Redshift of the observed spectrum.
    minsnr_balmer_broad : float
        Minimum S/N required for a broad Balmer detection.
    minsigma_balmer_broad : float
        Minimum velocity width [km/s] required for a broad Balmer component.
    nsigma : float, optional
        Minimum significance of the improvement in chi-squared; see
        :func:`chi2_improves`.

    Returns
    -------
    adopt_broad : bool
        ``True`` if the broad-line model is preferred.
    delta_linechi2_balmer : float
        Improvement in chi-squared at the (strong) lines added by the broad
        model, i.e., the ``fixed_lines`` of the ``narrow_only`` profile.
    delta_linendof_balmer : int
        Change in degrees of freedom at the same lines.
    broadsnr : float
        Per-pixel S/N of the best-detected line in the S/N test.

    """
    from fastspecfit.util import quantile
    from fastspecfit.linemasker import LineMasker

    residuals = emlineflux - emlineflux_model_broad

    broad_values = linemodel_broad['value'].value

    line_names = EMFit.line_table['name'].value
    line_params = EMFit.line_table['params'].value

    # get the pixels of the (strong) lines added by the broad model
    IBalmer = EMFit.isBroadModel_Strong

    balmer_linesigmas = broad_values[line_params[IBalmer, ParamType.SIGMA]]
    balmer_linevshifts = broad_values[line_params[IBalmer, ParamType.VSHIFT]]

    balmerpix = LineMasker.linepix_and_contpix(
        emlinewave, emlineivar, EMFit.line_table[IBalmer],
        balmer_linesigmas, get_contpix=False, redshift=redshift)

    balmerlines =  [EMFit.line_map[ln] for ln in balmerpix['linepix']]
    balmerpixels = [px for px in balmerpix['linepix'].values()]

    # balmerlines and balmerpixels can be an empty set when a camera is fully
    # masked; if so, politely quit here! Example: loa/main/backup/21126/2305843031363822582
    if len(balmerlines) == 0:
        log.debug(f'Dropping broad-line model: no good data.')
        adopt_broad = False
        delta_linechi2_balmer = 0
        delta_linendof_balmer = np.int32(0)
        return adopt_broad, delta_linechi2_balmer, delta_linendof_balmer, 0.

    # Determine how many lines (free parameters) are in wavelengths in and
    # around the Balmer lines, with and without broad lines.
    balmer_nfree_broad = 0
    balmer_nfree_nobroad = 0

    zlinewaves = EMFit.line_table['restwave'] * (1. + redshift)

    balmer_linesnrs = np.zeros(len(balmerlines))
    for iline, (bpix, bline) in enumerate(zip(balmerpixels, balmerlines)):
        bpixwave = emlinewave[bpix]
        line_in_balmerpix = ( (zlinewaves > np.min(bpixwave)) &
                              (zlinewaves < np.max(bpixwave)) )

        for xline in np.where(line_in_balmerpix)[0]:
            params = line_params[xline]
            balmer_nfree_nobroad += np.sum(linemodel_nobroad['free'][params])
            balmer_nfree_broad += np.sum(linemodel_broad['free'][params])

        # get the S/N of the broad Balmer line
        lo, hi = quantile(residuals[bpix], (0.25, 0.75))
        bnoise = (hi - lo) / 1.349 # robust sigma
        bindx = line_params[bline, ParamType.AMPLITUDE]
        if bnoise > 0.:
            balmer_linesnrs[iline] = linemodel_broad.meta['obsamps'][bindx] / bnoise

    # compute delta-chi2 around just the broad, non-helium Balmer lines
    balmerpixels = np.unique(np.hstack(balmerpixels))

    bivar = emlineivar[balmerpixels]
    bflux = emlineflux[balmerpixels]
    nbpix = np.sum(bivar > 0)
    balmer_ndof_broad = nbpix - balmer_nfree_broad
    balmer_ndof_nobroad = nbpix - balmer_nfree_nobroad

    linechi2_balmer_broad = np.sum(bivar * (bflux - emlineflux_model_broad[balmerpixels])**2)
    linechi2_balmer_nobroad = np.sum(bivar * (bflux - emlineflux_model_nobroad[balmerpixels])**2)
    delta_linechi2_balmer = linechi2_balmer_nobroad - linechi2_balmer_broad
    delta_linendof_balmer = balmer_ndof_nobroad - balmer_ndof_broad

    # Choose broad-line model if:
    # --chi2 improves significantly, given delta-ndof
    # --broad_sigma > narrow_sigma
    # --broad_sigma > minsigma_balmer_broad
    # --S/N > minsnr_balmer_broad

    dchi2test = chi2_improves(delta_linechi2_balmer, delta_linendof_balmer, nsigma)
    if delta_linendof_balmer > 0:
        minchi2 = f'{chi2_threshold(delta_linendof_balmer, nsigma):.1f} ({nsigma:g} sigma for delta-ndof={delta_linendof_balmer:.0f})'
    else:
        minchi2 = f'delta-ndof={delta_linendof_balmer:.0f}'

    Hanarrow_idx = line_params[EMFit.line_map['halpha'], ParamType.SIGMA]
    Hanarrow = linemodel_broad['value'][Hanarrow_idx]

    Habroad_idx = line_params[EMFit.line_map['halpha_broad'], ParamType.SIGMA]
    Habroad = linemodel_broad['value'][Habroad_idx]

    sigtest1 = Habroad > minsigma_balmer_broad
    sigtest2 = Habroad > Hanarrow

    # restrict the S/N test to the (reddest two) broad Balmer lines
    snrlines = [iline for iline, bline in enumerate(balmerlines)
                if EMFit.isBalmerBroad[bline]][-2:]
    broadsnrtest = np.any(balmer_linesnrs[snrlines] > minsnr_balmer_broad)
    _broadsnr = ', '.join(f'S/N ({line_names[balmerlines[iline]]}) = {balmer_linesnrs[iline]:.1f}'
                          for iline in snrlines)

    if dchi2test and sigtest1 and sigtest2 and broadsnrtest:
        adopt_broad = True
        log.info('Adopting broad-line model:')
        log.info(f'  delta-chi2={delta_linechi2_balmer:.1f} > {minchi2}')
        log.info(f'  sigma_broad={Habroad:.1f} km/s, sigma_narrow={Hanarrow:.1f} km/s')
        if _broadsnr:
            log.info(f'  {_broadsnr} > {minsnr_balmer_broad:.1f}')
    else:
        adopt_broad = False
        if dchi2test == False:
            log.debug(f'Dropping broad-line model: delta-chi2={delta_linechi2_balmer:.1f} < {minchi2}')
        elif sigtest1 == False:
            log.debug(f'Dropping broad-line model: Halpha_broad_sigma {Habroad:.1f} km/s < {minsigma_balmer_broad:.0f} km/s '
                      f'(delta-chi2={delta_linechi2_balmer:.1f}, delta-ndof={delta_linendof_balmer:.0f}).')
        elif sigtest2 == False:
            log.debug(f'Dropping broad-line model: Halpha_broad_sigma {Habroad:.1f} km/s < Halpha_narrow_sigma {Hanarrow:.1f} km/s '
                      f'(delta-chi2={delta_linechi2_balmer:.1f}, delta-ndof={delta_linendof_balmer:.0f}).')
        elif broadsnrtest == False:
            log.debug(f'Dropping broad-line model: {_broadsnr} < {minsnr_balmer_broad:.1f}')

    broadsnr = np.max(balmer_linesnrs[snrlines]) if snrlines else 0.

    return adopt_broad, delta_linechi2_balmer, delta_linendof_balmer, broadsnr


def test_group(EMFit, gname, profile_name, siblings, linemodel, emlineflux_model,
               initial_guesses, param_bounds, emlinewave, emlineflux, emlineivar,
               redshift, resolution_matrix, camerapix, minwindow=4000.):
    """Test whether an optional kinematic group is needed, using the criteria in
    its ``test`` block in the constraints file.

    If the lines of the group are components of other lines (e.g., the wings of
    [OIII] 4959,5007), then we subtract all the lines except these core lines, and
    only fit the core lines, without and with the group. The kinematics of the
    core lines are not tied to those of any other lines, so the group cannot make
    up for differences between them.

    Parameters
    ----------
    EMFit : :class:`EMFitTools`
        Emission-line fitting tools instance.
    gname : str
        Name of the kinematic group, e.g., ``'global.wing'``.
    profile_name : str
        Name of the constraint profile of ``linemodel``.
    siblings : list of str
        Lines of the groups which were already adopted and have the same core lines.
    linemodel : :class:`astropy.table.Table`
        Best-fit line model without this group.
    emlineflux_model : :class:`numpy.ndarray`
        Corresponding model spectrum.
    initial_guesses, param_bounds : :class:`numpy.ndarray`
        Initial values and bounds of all the parameters.
    emlinewave, emlineflux, emlineivar : :class:`numpy.ndarray`
        Observed wavelength, emission-line flux, and inverse variance.
    redshift : float
        Redshift of the observed spectrum.
    resolution_matrix, camerapix
        Resolution matrix and starting and ending pixels of each camera.
    minwindow : float, optional
        Fit the pixels within this velocity of any of the lines [km/s], or within
        three times the width of the core lines, if that is larger.

    Returns
    -------
    adopt : bool
        ``True`` if the group is needed.
    values : :class:`numpy.ndarray`
        Input values of all the parameters, except for the lines which were fit.
    stats : tuple or None
        Decrease in chi2 from adding the group, its number of free parameters,
        and the S/N of its best-detected line, or ``None`` if the core lines are
        not well enough detected to try it. The S/N is the observed amplitude
        divided by the scatter of the residuals in the window.

    """
    test = EMFit.constraints.group_tests[gname]
    params = EMFit.line_table['params'].value
    restwave = EMFit.line_table['restwave'].value

    lines = [line for line in EMFit.constraints.group_lines[gname] if line in EMFit.line_map]
    core = [line for line in EMFit.constraints.core_lines(gname) if line in EMFit.line_map]
    I = np.array([EMFit.line_map[line] for line in lines])
    Icore = np.array([EMFit.line_map[line] for line in core], dtype=int)
    Ifit = np.hstack((Icore, [EMFit.line_map[line] for line in siblings])).astype(int)
    Iall = np.hstack((Ifit, I))

    def get_snr(model, residuals, ilines):
        noise = np.ptp(quantile(residuals[pixels], (0.25, 0.75))) / 1.349 # robust sigma
        # Only use lines with good data, since the amplitude of a masked line in a
        # doublet is just a prediction from the other line.
        snrs = [0.]
        for iline in ilines:
            vshift, sigma = model['value'].value[params[iline, 1:]]
            linewave = restwave[iline] * (1. + redshift) * (1. + vshift / C_LIGHT)
            if noise > 0. and np.any(np.abs(emlinewave[pixels] / linewave - 1.) < 2.5 * sigma / C_LIGHT):
                snrs.append(model.meta['obsamps'][iline] / noise)
        return np.max(snrs)

    values = linemodel['value'].value.copy()

    window = max(minwindow, 3. * np.max(values[params[Ifit, ParamType.SIGMA]], initial=0.))
    pixels = np.zeros(len(emlinewave), bool)
    for iline in Iall[EMFit.line_in_range[Iall]]:
        pixels |= np.abs(emlinewave / (restwave[iline] * (1. + redshift)) - 1.) < window / C_LIGHT
    pixels &= emlineivar > 0.
    if not np.any(pixels):
        return False, values, None

    # e.g., "wing" instead of "global.wing"
    name = gname.partition('.')[2]

    if len(core) > 0:
        core_snr = get_snr(linemodel, emlineflux - emlineflux_model, Icore)
        if core_snr <= test['min_core_snr']:
            log.debug(f"Skipping {name} model: S/N ({', '.join(core)}) = {core_snr:.1f} < {test['min_core_snr']:.1f}")
            return False, values, None

    log.info(f"Testing {name} model: {', '.join(lines)}")

    # Subtract all the other lines.
    linemodel_other = linemodel.copy()
    linemodel_other['value'][params[Ifit, ParamType.AMPLITUDE]] = 0.
    flux = emlineflux - EMFit.bestfit(linemodel_other, redshift, emlinewave, resolution_matrix, camerapix)
    ivar = np.where(pixels, emlineivar, 0.)
    weights = np.sqrt(ivar)

    initials = values.copy()
    initials[params[I]] = initial_guesses[params[I]]
    prior_mean = EMFit.get_prior_mean(linemodel, initial_guesses)

    fits = []
    for only_lines in (core + siblings, core + siblings + lines):
        model = EMFit.build_linemodel(profile_name, separate=[core], only_lines=only_lines)
        modelflux, nfree, _ = linefit(
            EMFit, model, initials, param_bounds, emlinewave, flux, ivar, weights,
            redshift, resolution_matrix, camerapix, prior_mean=prior_mean)
        fits.append((model, nfree, flux - modelflux))
    (_, nfree_without, resid_without), (model, nfree_with, resid_with) = fits

    delta_chi2 = np.sum(ivar * (resid_without**2 - resid_with**2))
    delta_ndof = np.int32(nfree_with - nfree_without)
    # The width is that of the anchor, i.e., the first line.
    bestvalues = model['value'].value.copy()
    Iwing, Iwingcore = I, Icore
    if gname in EMFit.constraints.narrow_cores:
        # The core is the narrower component, so switch them if necessary.
        Icore1 = np.array([EMFit.line_map[EMFit.constraints.components[line]] for line in lines])
        if bestvalues[params[I[0], ParamType.SIGMA]] < bestvalues[params[Icore1[0], ParamType.SIGMA]]:
            log.debug(f'The {name} is narrower than the core, so switching the two components.')
            Iwing, Iwingcore = Icore1, I
            for iwing, icore in zip(I, Icore1):
                bestvalues[params[iwing]], bestvalues[params[icore]] = \
                    bestvalues[params[icore]], bestvalues[params[iwing]]
            switched = params[np.hstack((I, Icore1))]
            bestvalues[switched] = np.clip(bestvalues[switched], param_bounds[switched, 0], param_bounds[switched, 1])

    snr = get_snr(model, resid_with, Iwing)
    sigma = bestvalues[params[I[0], ParamType.SIGMA]]
    vshift = bestvalues[params[I[0], ParamType.VSHIFT]]

    chi2test = chi2_improves(delta_chi2, delta_ndof, test['nsigma'])
    snrtest = snr > test['min_snr']
    sigtest = sigma > test['min_sigma']
    coretest = True
    if len(core) > 0:
        core_snr = get_snr(model, resid_with, Iwingcore)
        coretest = core_snr > test['min_core_snr']
    adopt = bool(chi2test and snrtest and sigtest and coretest)

    minchi2 = f"{chi2_threshold(delta_ndof, test['nsigma']):.1f} ({test['nsigma']:g} sigma for delta-ndof={delta_ndof:.0f})"
    if adopt:
        log.info(f'Adopting {name} model:')
        log.info(f'  delta-chi2={delta_chi2:.1f} > {minchi2}')
        sigmas = f'sigma_{name}={sigma:.1f} km/s'
        if len(core) > 0:
            sigmas += f", sigma_core={bestvalues[params[Icore[0], ParamType.SIGMA]]:.1f} km/s"
        log.info(f'  {sigmas}, vshift_{name}={vshift:.1f} km/s')
        log.info(f"  S/N ({name}) = {snr:.1f} > {test['min_snr']:.1f}" +
                 (f", S/N (core) = {core_snr:.1f} > {test['min_core_snr']:.1f}" if len(core) > 0 else ''))
    elif not chi2test:
        log.debug(f'Dropping {name} model: delta-chi2={delta_chi2:.1f} < {minchi2}')
    elif not snrtest:
        log.debug(f"Dropping {name} model: S/N = {snr:.1f} < {test['min_snr']:.1f} (delta-chi2={delta_chi2:.1f})")
    elif not sigtest:
        log.debug(f"Dropping {name} model: sigma={sigma:.1f} km/s < {test['min_sigma']:.0f} km/s (delta-chi2={delta_chi2:.1f})")
    else:
        log.debug(f"Dropping {name} model: S/N (core) = {core_snr:.1f} < {test['min_core_snr']:.1f} (delta-chi2={delta_chi2:.1f})")

    values[params[Iall]] = bestvalues[params[Iall]]

    return adopt, values, (delta_chi2, delta_ndof, snr)


def select_linemodel(EMFit, initial_guesses, param_bounds, emlinewave, emlineflux,
                     emlineivar, redshift, resolution_matrix, camerapix, broadlinefit=True,
                     previous=None):
    """Fit the emission lines, and choose which of the optional ones are needed.

    First, we fit the spectrum with and without the broad Balmer lines (i.e., with
    the ``narrow_broad`` and ``narrow_only`` profiles), and none of the optional
    kinematic groups, i.e., those with a ``test`` in the constraints file. The
    optional groups therefore cannot change which objects have broad lines. The
    broad lines are always kept if they are ``required``, as for quasars.

    Next, we test each optional group in turn, which only requires fitting a few
    lines (see :func:`test_group`). If any are needed, we fit all the lines once
    more, starting from the results of the tests. The core lines of, e.g., a wing
    then have their own kinematics, except with ``tie_core``.

    If the profile has ``followers``, all of this is without them. They are then added
    with the kinematics of their group held fixed (see
    :meth:`EMFitTools.hold_kinematics`).

    Finally, if there are broad lines, we drop any ``optional_lines`` of that profile
    (i.e., the narrow Balmer lines of quasars) which are not needed; see
    :func:`test_droppable`. This is last because these lines can have the same
    kinematics as, e.g., [OIII], and then depend on whether it has a wing.

    Parameters
    ----------
    EMFit : :class:`EMFitTools`
        Emission-line fitting tools instance.
    initial_guesses, param_bounds : :class:`numpy.ndarray`
        Initial values and bounds of all the parameters.
    emlinewave, emlineflux, emlineivar : :class:`numpy.ndarray`
        Observed wavelength, emission-line flux, and inverse variance.
    redshift : float
        Redshift of the observed spectrum.
    resolution_matrix, camerapix
        Resolution matrix and starting and ending pixels of each camera.
    broadlinefit : bool, optional
        If ``False``, do not fit the broad Balmer lines.
    previous : :class:`numpy.ndarray` or None, optional
        Parameters from a previous fit of the same lines with a different mask. If
        given, then also start from these velocity shifts and line widths, and keep
        the better solution. The centers of the priors do not change.

    Returns
    -------
    best : tuple
        Line model, model spectrum, number of free parameters, and reduced chi2
        of the best model.
    adopted : frozenset of str
        Which of these are in the best model: :data:`BROAD_MODEL` and the names of
        the optional kinematic groups and optional lines.
    tests : dict
        Change in chi2 and in the number of degrees of freedom, and the S/N, from
        each test.

    """
    weights = np.sqrt(emlineivar)
    constraints = EMFit.constraints
    optional_groups = set(constraints.group_tests)

    starts = [initial_guesses]
    if previous is not None:
        # the lines which were not in the model are zero
        I = (EMFit.param_table['type'] != ParamType.AMPLITUDE) & (previous != 0.)
        start = initial_guesses.copy()
        start[I] = np.clip(previous[I], *param_bounds[I].T)
        starts.append(start)

    def fit_starts(profile_name):
        return min([fit(profile_name, initials=start) for start in starts], key=lambda result: result[-1])

    # lines of the narrow_broad profile which are not needed, or not added yet
    dropped = list(constraints.followers)
    held = None # values of the kinematics, after the followers have been added

    def fit(profile_name, groups=(), separate=(), initials=initial_guesses):
        """Fit all the lines of a profile and some of the optional groups."""
        t0 = time.time()
        linemodel = EMFit.build_linemodel(profile_name, exclude_groups=optional_groups - set(groups),
                                          separate=separate,
                                          exclude_lines=dropped if profile_name == 'narrow_broad' else ())
        bounds = param_bounds if held is None else EMFit.hold_kinematics(linemodel, held, param_bounds)
        # updates linemodel
        emlineflux_model, nfree, chi2 = linefit(
            EMFit, linemodel, initials, bounds,
            emlinewave, emlineflux, emlineivar, weights, redshift,
            resolution_matrix, camerapix,
            prior_mean=EMFit.get_prior_mean(linemodel, initial_guesses))
        log.debug(fsftime('linefit', time.time()-t0,
                          context=f'targetid={EMFit.uniqueid}, model={"+".join([profile_name, *groups])}, '
                                  f'nfree={nfree}, niter={linemodel.meta["nfev"]}, rchi2={chi2:.4f}'))
        return linemodel, emlineflux_model, nfree, chi2

    tests = {}
    adopted = []
    profile_name = 'narrow_only'

    best = fit_starts(profile_name)
    if broadlinefit:
        broad = fit_starts('narrow_broad')
        adopt, *tests[BROAD_MODEL] = test_broad_model(
            EMFit, best[0], best[1], broad[0], broad[1], emlinewave, emlineflux, emlineivar,
            redshift, constraints.broad_test['min_snr'], constraints.broad_test['min_sigma'],
            nsigma=constraints.broad_test['nsigma'])
        if constraints.broad_required and not adopt:
            log.debug('Keeping the broad-line model, because the broad Balmer lines are required.')
        if adopt or constraints.broad_required:
            best = broad
            adopted.append(BROAD_MODEL)
            profile_name = 'narrow_broad'

    linemodel, emlineflux_model = best[:2]
    initials = linemodel['value'].value.copy()
    groups, separate = [], []
    for gname in constraints.group_tests if constraints.optional_lines else ():
        I = [EMFit.line_map[line] for line in constraints.group_lines[gname] if line in EMFit.line_map]
        if not np.any(EMFit.line_in_range[I]):
            continue
        t0 = time.time()
        core = constraints.core_lines(gname)
        siblings = [line for name in groups if set(constraints.core_lines(name)) & set(core)
                    for line in constraints.group_lines[name] if line in EMFit.line_map]
        adopt, values, stats = test_group(
            EMFit, gname, profile_name, siblings, linemodel, emlineflux_model,
            initial_guesses, param_bounds, emlinewave, emlineflux, emlineivar,
            redshift, resolution_matrix, camerapix)
        log.debug(fsftime('test_group', time.time()-t0, context=f'targetid={EMFit.uniqueid}, group={gname}'))
        if stats is not None:
            tests[gname] = stats
        if adopt:
            initials = values
            groups.append(gname)
            if core and gname not in constraints.tied_cores:
                separate.append(core)
            # the next group is tested with this one in the model
            linemodel = linemodel.copy()
            linemodel['value'] = values
            emlineflux_model = EMFit.bestfit(linemodel, redshift, emlinewave, resolution_matrix, camerapix)

    if groups:
        best = fit(profile_name, groups, separate, initials)
        adopted += groups

    def get_values(linemodel):
        """Start from a solution (parameters which are not in the model are zero)."""
        values = linemodel['value'].value
        return np.clip(np.where(values != 0., values, initial_guesses), *param_bounds.T)

    if profile_name == 'narrow_broad' and constraints.followers:
        dropped = []
        held = get_values(best[0])
        best = fit(profile_name, groups, separate, held)

    for gname, lines in constraints.droppable_lines.items() if profile_name == 'narrow_broad' else ():
        I = np.array([EMFit.line_map[line] for line in lines if line in EMFit.line_map], dtype=int)
        if not np.any(EMFit.line_in_range[I]):
            continue
        dropped += lines
        without = fit(profile_name, groups, separate, get_values(best[0]))
        keep, tests[gname] = test_droppable(
            EMFit, gname, I, best, without, emlinewave, emlineflux, emlineivar, redshift)
        if keep:
            dropped = dropped[:-len(lines)]
            adopted.append(gname)
        else:
            best = without

    if optional_groups:
        log.info(f'Adopting the {" + ".join(["narrow", *adopted])} line model.')

    return best, frozenset(adopted), tests


def test_droppable(EMFit, gname, ilines, best, without, emlinewave, emlineflux, emlineivar, redshift,
                   window=2000.):
    """Test whether some optional lines of a profile are needed, e.g., the narrow
    Balmer lines of a quasar on top of its broad ones.

    Parameters
    ----------
    EMFit : :class:`EMFitTools`
        Emission-line fitting tools instance.
    gname : str
        Name of the optional lines, e.g., ``'narrow_broad.narrow_balmer'``.
    ilines : :class:`numpy.ndarray` of int
        Indices of the lines.
    best, without : tuple
        Line model, model spectrum, number of free parameters, and reduced chi2
        with and without these lines.
    emlinewave, emlineflux, emlineivar : :class:`numpy.ndarray`
        Observed wavelength, emission-line flux, and inverse variance.
    redshift : float
        Redshift of the observed spectrum.
    window : float, optional
        Measure the noise from the residuals within this velocity of a line [km/s].

    Returns
    -------
    keep : bool
        ``True`` if the lines improve the fit significantly, at least one is detected
        in emission, and they are not broader than the maximum width, if any.
    stats : tuple
        Decrease in chi2 from adding the lines, the number of additional free
        parameters, and the S/N of the best-detected line, i.e., its observed
        amplitude divided by the scatter of the residuals.

    """
    from fastspecfit.util import quantile

    test = EMFit.constraints.droppable_tests[gname]

    residuals = emlineflux - best[1]
    delta_chi2 = np.sum(emlineivar * ((emlineflux - without[1])**2 - residuals**2))
    delta_ndof = np.int32(best[2] - without[2])

    snr, sigma = 0., 0.
    for iline in ilines[EMFit.line_in_range[ilines]]:
        sigma = max(sigma, best[0]['value'][EMFit.line_table['params'][iline, ParamType.SIGMA]])
        linewave = EMFit.line_table['restwave'][iline] * (1. + redshift)
        pixels = (np.abs(emlinewave / linewave - 1.) < window / C_LIGHT) & (emlineivar > 0.)
        if np.any(pixels):
            noise = np.ptp(quantile(residuals[pixels], (0.25, 0.75))) / 1.349 # robust sigma
            if noise > 0.:
                snr = max(snr, best[0].meta['obsamps'][iline] / noise)

    keep = bool(chi2_improves(delta_chi2, delta_ndof, test['nsigma']) and snr > test['min_snr'] and
                sigma <= test['max_sigma'])
    log.debug(f"{'Keeping' if keep else 'Dropping'} {gname.partition('.')[2]} lines: "
              f'delta-chi2={delta_chi2:.1f}, delta-ndof={delta_ndof:.0f}, S/N={snr:.1f}, sigma={sigma:.1f} km/s')

    return keep, (delta_chi2, delta_ndof, snr)


def dropped_flux_limits(EMFit, gname, fastfit, linemodel, initial_guesses, redshift,
                        emlinewave, emlineivar, resolution_matrix, camerapix):
    """Write the uncertainties of the fluxes (which are zero) of optional lines which
    were dropped, so that they can be used as upper limits.

    These are the formal uncertainties of lines with the same width as the other
    lines of their kinematic group (or the starting width, if there are none); see
    :func:`line_flux_error`. They do not include the covariance with, e.g., the
    broad Balmer lines.

    Parameters
    ----------
    EMFit : :class:`EMFitTools`
        Emission-line fitting tools instance.
    gname : str
        Name of the optional lines, e.g., ``'narrow_broad.narrow_balmer'``.
    fastfit
        Output table (modified in place).
    linemodel : :class:`astropy.table.Table`
        Best-fit line model, without these lines.
    initial_guesses : :class:`numpy.ndarray`
        Initial values of all the parameters.
    redshift : float
        Redshift of the observed spectrum.
    emlinewave, emlineivar : :class:`numpy.ndarray`
        Observed wavelength and inverse variance.
    resolution_matrix, camerapix
        Resolution matrix and starting and ending pixels of each camera.

    """
    lines = EMFit.constraints.droppable_lines[gname]
    params = EMFit.line_table['params'].value
    groups = [g for name, g in EMFit.constraints.group_lines.items()
              if name.startswith(gname.partition('.')[0] + '.')]
    for line in lines:
        iline = EMFit.line_map.get(line)
        if iline is None or not EMFit.line_in_range[iline] or fastfit[f'{line.upper()}_NPIX'] == 0:
            continue
        _, vshift, sigma = initial_guesses[params[iline]]
        for name in next((g for g in groups if line in g), ()):
            other = EMFit.line_map.get(name)
            if name not in lines and other is not None and EMFit.line_in_range[other]:
                _, vshift, sigma = linemodel['value'].value[params[other]]
                break
        linewave = EMFit.line_table['restwave'][iline] * (1. + redshift) * (1. + vshift / C_LIGHT)
        err = np.ravel(line_flux_error(linewave, sigma, emlinewave, emlineivar, resolution_matrix, camerapix))[0]
        if np.isfinite(err) and err > 0.:
            fastfit[f'{line.upper()}_FLUX_IVAR'] = 1. / err**2


def interpolate_masked_flux(wave, flux, good, camerapix):
    """Linearly interpolate over masked pixels, in place and separately for each
    camera (because the wavelengths of adjacent cameras overlap).

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Wavelength array of all the cameras, one after the other.
    flux : :class:`numpy.ndarray`
        Corresponding flux array (modified in place).
    good : :class:`numpy.ndarray` of bool
        ``True`` for unmasked pixels.
    camerapix : :class:`numpy.ndarray` of int
        Start and end pixel indices for each camera.

    """
    for ss, ee in camerapix:
        camgood = good[ss:ee]
        if np.all(camgood):
            continue
        if np.any(camgood):
            camwave, camflux = wave[ss:ee], flux[ss:ee]
            camflux[~camgood] = np.interp(camwave[~camgood], camwave[camgood], camflux[camgood])
        else:
            flux[ss:ee] = 0. # fully masked camera


def chi2_threshold(delta_ndof, nsigma):
    """Decrease in chi2 which is significant at ``nsigma`` with ``delta_ndof``
    additional free parameters; see :func:`chi2_improves`."""
    return chdtri(delta_ndof, erfc(nsigma / np.sqrt(2.)))


def chi2_improves(delta_chi2, delta_ndof, nsigma=2.576):
    """Test whether additional free parameters significantly improve chi2.

    Parameters
    ----------
    delta_chi2 : float
        Decrease in (total, not reduced) chi-squared.
    delta_ndof : int
        Number of additional free parameters.
    nsigma : float, optional
        Significance of the improvement. With one additional parameter this is
        ``delta_chi2 > nsigma**2``, and the threshold increases with the number of
        parameters, e.g., for 4 sigma it is 16 for one and 22.1 for three. The
        default means that noise alone passes the test 1% of the time.

    Returns
    -------
    bool

    """
    return bool(delta_ndof > 0 and delta_chi2 > chi2_threshold(delta_ndof, nsigma))


def line_flux_error(linewave, linesigma, wave, ivar, resolution_matrix, camerapix):
    """One-sigma uncertainty in the flux of an emission line with known kinematics.

    This is the formal uncertainty of an isolated line at each observed
    wavelength, 1/sqrt(sum_i ivar_i phi_i^2), where phi_i is the line profile per
    unit flux after convolution with the resolution matrix. It only depends on
    the noise, so it can be used to estimate, e.g., the flux limit of an
    undetected (or unfitted) line of any assumed width, or as a function of
    wavelength. It does not include uncertainties in the line kinematics or the
    continuum model.

    Parameters
    ----------
    linewave : float or :class:`numpy.ndarray`
        Observed-frame line wavelength(s) [Angstrom].
    linesigma : float or :class:`numpy.ndarray`
        Intrinsic Gaussian line width(s) [km/s].
    wave : :class:`numpy.ndarray`
        Observed-frame wavelengths of all the cameras, concatenated [Angstrom].
    ivar : :class:`numpy.ndarray`
        Inverse variance corresponding to ``wave``.
    resolution_matrix : sequence of :class:`fastspecfit.resolution.Resolution`
        Resolution matrix of each camera.
    camerapix : :class:`numpy.ndarray`
        Starting and ending pixel of each camera, shape ``(ncamera, 2)``.

    Returns
    -------
    :class:`numpy.ndarray`
        Flux uncertainty of each line, in the units of the spectrum times
        Angstrom; infinite where there are no good pixels.

    Examples
    --------
    With the ``data`` dictionary of an object read by
    :class:`fastspecfit.io.DESISpectra`, the three-sigma flux limit of a line
    with a width of 100 km/s as a function of wavelength is::

        linewave = np.arange(3700., 9700., 10.)
        limit = 3. * line_flux_error(linewave, 100., np.hstack(data['wave']),
                                     np.hstack(data['ivar']), data['res'],
                                     data['camerapix'])

    """
    linewave, linesigma = [np.array(x, dtype=np.float64) for x in
                           np.broadcast_arrays(np.atleast_1d(linewave), linesigma)]
    if np.any(linesigma <= 0.):
        errmsg = 'Line widths must be positive.'
        log.critical(errmsg)
        raise ValueError(errmsg)

    # unit-amplitude lines at zero redshift and velocity shift
    params = np.hstack((np.ones(len(linewave)), np.zeros(len(linewave)), linesigma))
    lines = EMLine_MultiLines(params, wave, 0., linewave, resolution_matrix, camerapix)
    fluxnorm = np.sqrt(2. * np.pi) * linewave * linesigma / C_LIGHT

    fluxerr = np.full(len(linewave), np.inf)
    for iline in range(len(linewave)):
        (s, e), model = lines.getLine(iline)
        fluxivar = np.sum(ivar[s:e] * model**2) / fluxnorm[iline]**2
        if fluxivar > 0.:
            fluxerr[iline] = 1. / np.sqrt(fluxivar)

    return fluxerr


def linefit(EMFit, linemodel, initial_guesses, param_bounds,
            emlinewave, emlineflux, emlineivar, weights, redshift,
            resolution_matrix, camerapix, prior_mean=None, ftol=1e-6, xtol=1e-4):
    """Fit emission-line parameters and return the model flux and fit statistics.

    Thin wrapper around :meth:`EMFitTools.optimize` and
    :meth:`EMFitTools.bestfit` that also computes chi-squared.

    Parameters
    ----------
    prior_mean : :class:`numpy.ndarray` or None, optional
        Mean of the prior on the velocity shifts and line widths. Defaults to
        :meth:`EMFitTools.get_prior_mean`.
    ftol, xtol : float, optional
        Convergence criteria; see :meth:`EMFitTools.optimize`.

    Returns
    -------
    emlineflux_model : :class:`numpy.ndarray`
        Best-fit model flux for each wavelength bin.
    nfree : int
        Number of free parameters in the fit.
    chi2 : float
        Reduced chi-squared of the fit.

    """

    EMFit.optimize(linemodel, initial_guesses, param_bounds,
                   emlinewave, emlineflux, weights, redshift,
                   resolution_matrix, camerapix, prior_mean=prior_mean,
                   ftol=ftol, xtol=xtol)

    emlineflux_model = EMFit.bestfit(linemodel, redshift, emlinewave,
                                     resolution_matrix, camerapix)
    chi2, ndof, nfree = EMFit.chi2(linemodel,
                                   emlinewave, emlineflux, emlineivar,
                                   emlineflux_model, return_dof=True)

    return emlineflux_model, nfree, chi2


def emline_specfit(data, fastfit, specphot, continuummodel, smooth_continuum,
                   phot, emline_table, constraints, minsnr_relax=5.,
                   continuummodel_monte=None, smooth_continuum_monte=None, specflux_monte=None,
                   synthphot=True, broadlinefit=True, nonnegative=False,
                   debug_plots=False):
    """Fit emission lines in a continuum-subtracted DESI spectrum.

    Parameters
    ----------
    data : dict
        Per-spectrum data dictionary from the pipeline, including wavelength,
        flux, inverse variance, resolution matrices, and coadd arrays.
    fastfit : :class:`astropy.table.Row`
        Output row to populate with fitted emission-line parameters.
    specphot : :class:`astropy.table.Row`
        Output row to populate with spectrophotometric quantities.
    continuummodel : :class:`numpy.ndarray`
        Stellar continuum model flux for each observed wavelength bin.
    smooth_continuum : :class:`numpy.ndarray`
        Smooth (residual) continuum model flux for each observed wavelength bin.
    phot : :class:`fastspecfit.photometry.Photometry`
        Photometry object providing filter curves for synthetic photometry.
    emline_table : :class:`astropy.table.Table`
        Table of emission lines to fit.
    constraints : :class:`EmlineConstraints`
        Parsed kinematic constraint file; controls kinematic groups,
        amplitude constraints, and optional final relaxation pass.
    minsnr_relax : float, optional
        Minimum S/N required to relax the kinematic ties of a line in the final
        pass. Defaults to 5.
    continuummodel_monte : :class:`numpy.ndarray` or None, optional
        Monte Carlo realizations of the continuum model, shape
        ``(nmonte, nbins)``. Defaults to ``None``.
    smooth_continuum_monte : :class:`numpy.ndarray` or None, optional
        Monte Carlo realizations of the smooth continuum model, shape
        ``(nmonte, nbins)``. If ``None``, ``smooth_continuum`` is used for
        every realization. Defaults to ``None``.
    specflux_monte : :class:`numpy.ndarray` or None, optional
        Monte Carlo realizations of the observed flux, shape
        ``(nmonte, nbins)``. Defaults to ``None``.
    synthphot : bool, optional
        If ``True``, synthesize broadband photometry from the best-fit model.
        Defaults to ``True``.
    broadlinefit : bool, optional
        If ``True``, attempt to fit broad Balmer components. Defaults to
        ``True``.
    nonnegative : bool, optional
        If ``True``, do not allow negative amplitudes, even if the constraints file
        does, e.g., to not fit an absorption trough with an emission line. Defaults
        to ``False``.
    debug_plots : bool, optional
        If ``True``, write diagnostic QA plots. Defaults to ``False``.

    Returns
    -------
    spectra_out : :class:`astropy.table.Table`
        Coadded model spectra (continuum, smooth continuum, emission-line model)
        on a uniform wavelength grid.

    """
    from fastspecfit.util import ivar2var

    tall = time.time()

    EMFit = EMFitTools(emline_table, constraints, uniqueid=data['uniqueid'],
                       outfile_base=data.get('outfile_base', ''))

    redshift = data['redshift']
    camerapix = data['camerapix']
    resolution_matrix = data['res']

    # Combine pixels across all cameras
    emlinewave = np.hstack(data['wave'])
    emlineivar = np.hstack(data['ivar'])
    specflux = np.hstack(data['flux'])

    # portion of actual flux predicted to be due to emission lines
    emlineflux = specflux - continuummodel - smooth_continuum

    # Mask the Lyman-alpha forest and absorption lines of quasars; see
    # fastspecfit.continuum.continuum_fastqso.
    absorbed = np.zeros(len(specflux), bool)
    if 'absorbed' in data:
        absorbed = ((data['absorbed'] > 0) | data['forest']) & (emlineivar > 0.)
        emlineivar[absorbed] = 0.

    # Masked pixels have zero inverse variance, so they do not contribute to the
    # fitting or to any chi2. We only interpolate over them in the flux, which
    # must be continuous for the initial guesses, boxcar fluxes, and moments.
    _, emlinegood = ivar2var(emlineivar, clip=1e-8)
    emlineivar[~emlinegood] = 0.
    interpolate_masked_flux(emlinewave, emlineflux, emlinegood, camerapix)

    weights = np.sqrt(emlineivar)

    # Monte Carlo spectrum, continuum, and smooth continuum carried over from
    # continuum-fitting.
    if specflux_monte is not None:
        nmonte = len(specflux_monte)
        if continuummodel_monte is None:
            continuummodel_monte = continuummodel[np.newaxis, :]
        if smooth_continuum_monte is None:
            smooth_continuum_monte = smooth_continuum[np.newaxis, :]
        emlineflux_monte = specflux_monte - continuummodel_monte - smooth_continuum_monte

        # Interpolate over masked pixels, as we do for the nominal spectrum.
        for emlineflux_monte1 in emlineflux_monte:
            interpolate_masked_flux(emlinewave, emlineflux_monte1, emlinegood, camerapix)
    else:
        nmonte = 0

    # determine which lines are in range of the camera
    EMFit.compute_inrange_lines(redshift, wavelims=(np.min(emlinewave),
                                                    np.max(emlinewave)))

    coadd_flux = np.interp(data['coadd_wave'], emlinewave, emlineflux)

    initial_guesses, param_bounds = EMFit._initial_guesses_and_bounds(
        data['coadd_linepix'], coadd_flux,
        initial_linesigma_broad=data['linesigma_broad'],
        initial_linesigma_narrow=data['linesigma_narrow'],
        initial_linesigma_balmer_broad=data['linesigma_balmer_broad'],
        initial_linevshift_broad=data['linevshift_broad'],
        initial_linevshift_narrow=data['linevshift_narrow'],
        initial_linevshift_balmer_broad=data['linevshift_balmer_broad'])

    if nonnegative:
        I = EMFit.param_table['type'] == ParamType.AMPLITUDE
        param_bounds[I, 0] = np.maximum(param_bounds[I, 0], 0.)
        initial_guesses[I] = np.clip(initial_guesses[I], *param_bounds[I].T)

    # Fit the spectrum with and without the broad Balmer lines and any optional
    # kinematic groups, and only keep the ones which are needed.
    # The broad Balmer lines are only tested if one of the strong ones is in range,
    # because the weaker ones can be due to errors in the stellar continuum. If they
    # are required (i.e., for quasars), then any one of them is enough.
    balmerbroad = data['balmerbroad']
    if constraints.broad_required:
        balmerbroad = np.any(EMFit.isBalmerBroad & EMFit.line_in_range)

    if not broadlinefit:
        log.info('Skipping broad-line fitting (broadlinefit=False).')
    elif not balmerbroad:
        log.info('Skipping broad-line fitting (no broad Balmer lines in the spectral range).')

    best, adopted, tests = select_linemodel(
        EMFit, initial_guesses, param_bounds, emlinewave, emlineflux, emlineivar,
        redshift, resolution_matrix, camerapix, broadlinefit=broadlinefit and balmerbroad,
        previous=data.get('linevalues'))

    linemodel_pref, emlineflux_model_pref, nfree_pref, chi2_pref = best
    adopt_broad = BROAD_MODEL in adopted

    # Optional final pass: relax per-group kinematic ties and re-optimise.
    # What is relaxed is specified per kinematic group in the constraint file;
    # the adoption decision is a single global chi2 comparison.
    profile_name = 'narrow_broad' if adopt_broad else 'narrow_only'

    # Hold the kinematics of the lines with followers, as in select_linemodel.
    followers = adopt_broad and len(constraints.followers) > 0
    param_bounds_held = param_bounds
    if followers:
        param_bounds_held = EMFit.hold_kinematics(linemodel_pref, linemodel_pref['value'].value, param_bounds)

    # Center of the prior on the kinematics, except for parameters which are only
    # free in the final pass (see below).
    prior_mean = EMFit.get_prior_mean(linemodel_pref, initial_guesses)

    fp = constraints.final_pass[profile_name]
    delta_kinechi2 = np.float32(0.) # initialize
    delta_kinendof = np.int32(0)

    if fp['enabled']:
        t0 = time.time()
        linemodel_relax = linemodel_pref.copy()
        # Only free well-detected lines; the rest just fit the noise and dilute
        # the significance of any real improvement.
        linesnr = EMFit.line_snr(linemodel_pref, redshift, emlinewave, emlineivar,
                                 resolution_matrix, camerapix)
        nfreed = 0
        for i in range(len(linemodel_relax)):
            if linemodel_relax['fixed'][i] or linemodel_relax['tiedtoparam'][i] == -1:
                continue
            gfp = constraints.group_final_pass.get(linemodel_relax['group_name'][i])
            if gfp is None:
                continue
            iline = EMFit.param_table['line'][i]
            line = EMFit.line_table['name'][iline]
            if line in gfp['locked_members']:
                continue
            # The other line(s) of a doublet move with this one, so either one
            # can be the well-detected line.
            ipartners = [EMFit.line_map[name] for name in constraints.paired_lines.get(line, [])]
            if np.max(linesnr[[iline] + ipartners]) < minsnr_relax:
                continue
            param_type = EMFit.param_table['type'][i]
            if ((param_type == ParamType.VSHIFT and gfp['free_vshift']) or
                    (param_type == ParamType.SIGMA and gfp['free_sigma'])):
                paired = [EMFit.line_table['params'][ipartner, param_type] for ipartner in ipartners]
                if np.any(linemodel_relax['free'][paired]):
                    continue # one of them is the anchor of the group
                for ipaired in paired:
                    if linemodel_relax['tiedtoparam'][ipaired] != -1:
                        linemodel_relax['tiedtoparam'][ipaired] = i
                linemodel_relax['tiedtoparam'][i] = -1
                linemodel_relax['tiedfactor'][i]  = 0.
                linemodel_relax['free'][i]        = True
                nfreed += 1

        if nfreed == 0:
            log.debug(f'Final pass ({profile_name}): no parameters freed; skipping.')
        else:
            init_relax = (linemodel_pref['value'].value
                          if fp['warm_start'] else initial_guesses)

            # Center the prior of the newly freed parameters on the solution of
            # their kinematic group.
            freed = linemodel_relax['free'].value & ~linemodel_pref['free'].value
            prior_mean_relax = np.where(freed, linemodel_pref['value'].value, prior_mean)

            # Tighten bounds around the warm-start values using per-group
            # delta_vshift_max / delta_sigma_max. This applies to *every* free
            # vshift/sigma parameter in a group -- the anchor as well as newly
            # untied members, and also in groups whose free_vshift/free_sigma
            # is false -- so the relaxed fit acts as a trust region around the
            # pass-1 solution. Windowing only the freed members would let the
            # anchor drift while its members stay pinned near its old value.
            #
            # Guardrails:
            #   - Skip tightening if the warm-start is at (or within 1 km/s of)
            #     an existing bound: a boundary-pinned value is unreliable as a
            #     center, and the parameter is likely unconstrained anyway.
            #   - Construction guarantees warm_val ∈ [new_lb, new_ub] whenever
            #     delta > 0 and warm_val is strictly inside the original bounds.
            #   - Sigma floor (param_bounds[i,0] >= 1 km/s for all sigma params)
            #     prevents new_lb from going negative.
            _BOUND_TOL = 1.0  # km/s; treat warm-start within this of a bound as pinned
            param_bounds_relax = param_bounds_held.copy()
            for i in range(len(linemodel_relax)):
                if not linemodel_relax['free'][i]:
                    continue
                gfp = constraints.group_final_pass.get(linemodel_relax['group_name'][i])
                if gfp is None:
                    continue
                param_type = EMFit.param_table['type'][i]
                if param_type == ParamType.VSHIFT:
                    delta = gfp['delta_vshift_max']
                elif param_type == ParamType.SIGMA:
                    delta = gfp['delta_sigma_max']
                else:
                    continue
                if delta is None:
                    continue
                lb, ub   = param_bounds_held[i, 0], param_bounds_held[i, 1]
                warm_val = init_relax[i]
                if warm_val <= lb + _BOUND_TOL or warm_val >= ub - _BOUND_TOL:
                    continue  # boundary-pinned; keep original bounds
                new_lb = max(lb, warm_val - delta)
                new_ub = min(ub, warm_val + delta)
                if new_lb < new_ub:  # safety: only apply if bounds are non-degenerate
                    param_bounds_relax[i, 0] = new_lb
                    param_bounds_relax[i, 1] = new_ub

            emlineflux_model_relax, nfree_relax, chi2_relax = linefit(
                EMFit, linemodel_relax, init_relax, param_bounds_relax,
                emlinewave, emlineflux, emlineivar, weights, redshift,
                resolution_matrix, camerapix, prior_mean=prior_mean_relax)

            adopt_relax = False
            if fp['adopt_if'] == 'always':
                adopt_relax = True
            elif fp['adopt_if'] == 'chi2_improves':
                nbins      = np.sum(emlineivar > 0)
                ndof_pref  = nbins - nfree_pref
                ndof_relax = nbins - nfree_relax
                delta_kinechi2 = chi2_pref * ndof_pref - chi2_relax * ndof_relax
                delta_kinendof = ndof_pref - ndof_relax
                adopt_relax = chi2_improves(delta_kinechi2, delta_kinendof)

            if adopt_relax:
                linemodel_pref        = linemodel_relax
                emlineflux_model_pref = emlineflux_model_relax
                chi2_pref             = chi2_relax
                nfree_pref            = nfree_relax
                prior_mean            = prior_mean_relax
                if fp['adopt_if'] == 'chi2_improves':
                    log.info(f'Adopting relaxed kinematic model ({profile_name}): '
                             f'delta-chi2={delta_kinechi2:.1f} is significant for delta-ndof={delta_kinendof:.0f}')
                else:
                    log.info(f'Adopting relaxed kinematic model ({profile_name}): adopt_if=always')
            else:
                if fp['adopt_if'] == 'chi2_improves':
                    if delta_kinendof <= 0:
                        log.debug(f'Dropping relaxed kinematic model ({profile_name}): '
                                  f'no additional free parameters (delta-ndof={delta_kinendof:.0f})')
                    else:
                        log.debug(f'Dropping relaxed kinematic model ({profile_name}): '
                                  f'delta-chi2={delta_kinechi2:.1f} is not significant for delta-ndof={delta_kinendof:.0f}')
            log.debug(fsftime('linefit_final_pass', time.time()-t0,
                              context=f'targetid={data["uniqueid"]}, profile={profile_name}, '
                                      f'nfreed={nfreed}'))

    # for finding absorption on top of the emission lines, and then fitting them again
    data['emlinemodel'] = emlineflux_model_pref
    data['linevalues'] = linemodel_pref['value'].value.copy()

    # The absorbed part of a line is known from the rest of the line, so use the
    # model there for the boxcar flux.
    emlineflux[absorbed] = emlineflux_model_pref[absorbed]

    # Residual spectrum with no emission lines
    specflux_nolines = specflux - emlineflux_model_pref

    if nmonte > 0:
        # Monte Carlo to get the uncertainties on the derived parameters.
        bestfit_initials = linemodel_pref['value'].value

        def get_results(emlineflux):
            linemodel = linemodel_pref.copy() # avoid stepping on original line model

            # Intentional: the MC refits use the original param_bounds, not the
            # final-pass param_bounds_relax, even when the relaxed model was
            # adopted. This trades exact consistency with the best-fit bounds
            # for speed and stability across realizations.
            bounds = param_bounds
            if followers:
                # first measure the kinematics without these lines
                leaders = EMFit.without_followers(linemodel)
                linefit(EMFit, leaders, bestfit_initials, param_bounds,
                        emlinewave, emlineflux, emlineivar,
                        weights, redshift, resolution_matrix, camerapix,
                        prior_mean=prior_mean)
                bounds = EMFit.hold_kinematics(linemodel, leaders['value'].value, param_bounds)

            # updates linemodel in place
            emlineflux_model, _, _ = linefit(
                EMFit, linemodel, bestfit_initials, bounds,
                emlinewave, emlineflux, emlineivar,
                weights, redshift, resolution_matrix, camerapix,
                prior_mean=prior_mean)
            values = linemodel['value'].value
            obsamps = linemodel.meta['obsamps'] # observed amplitudes
            line_fluxes = linemodel.meta['line_fluxes'] # pixel-integrated line fluxes
            return (values, obsamps, line_fluxes, emlineflux_model)

        res = [get_results(emlf) for emlf in emlineflux_monte]
        values_monte, obsamps_monte, line_fluxes_monte, emlineflux_model_monte = \
            tuple(zip(*res))
        values_monte  = np.array(values_monte)
        obsamps_monte = np.array(obsamps_monte)
        line_fluxes_monte = np.array(line_fluxes_monte)

        for emlineflux_monte1, emlineflux_model_monte1 in zip(emlineflux_monte, emlineflux_model_monte):
            emlineflux_monte1[absorbed] = emlineflux_model_monte1[absorbed]

        specflux_nolines_monte = specflux_monte - emlineflux_model_monte

        results_monte = (values_monte, obsamps_monte, line_fluxes_monte,
                         emlineflux_monte, specflux_nolines_monte)
    else:
        results_monte = None

    # Now fill the output table.
    line_stats = EMFit.populate_emtable(
        fastfit, linemodel_pref, emlineflux_model_pref, emlinewave,
        emlineflux, emlineivar, specflux_nolines,
        redshift, resolution_matrix, camerapix, results_monte=results_monte,
        absorbed=absorbed)

    if nmonte > 0:
        for gname in constraints.droppable_lines:
            if gname in tests and gname not in adopted:
                dropped_flux_limits(EMFit, gname, fastfit, linemodel_pref, initial_guesses, redshift,
                                    emlinewave, emlineivar, resolution_matrix, camerapix)

    msg = []
    dv = C_LIGHT*(np.array([line_stats['UV_Z'][0], line_stats['BROAD_Z'][0], line_stats['NARROW_Z'][0]])-redshift) / (1. + redshift)
    dverr = C_LIGHT*np.array([line_stats['UV_ZRMS'][0], line_stats['BROAD_ZRMS'][0], line_stats['NARROW_ZRMS'][0]]) / (1. + redshift)
    for label, units, val, valerr in zip(
            ['delta(v) UV', 'Balmer broad', 'narrow'],
            [' km/s', ' km/s', ' km/s'], dv, dverr):
        err_msg = f'+/-{valerr:.1f}' if valerr > 0. else ''
        msg.append(f'{label}={val:.1f}{err_msg}{units}')
    log.info(' '.join(msg))

    msg = []
    for label, units, val, valerr in zip(
            ['sigma UV', 'Balmer broad', 'narrow'],
            [' km/s', ' km/s', ' km/s'],
            [line_stats['UV_SIGMA'][0], line_stats['BROAD_SIGMA'][0], line_stats['NARROW_SIGMA'][0]],
            [line_stats['UV_SIGMARMS'][0], line_stats['BROAD_SIGMARMS'][0], line_stats['NARROW_SIGMARMS'][0]]):
        err_msg = f'+/-{valerr:.0f}' if valerr > 0. else ''
        msg.append(f'{label}={val:.0f}{err_msg}{units}')
    log.info(' '.join(msg))

    # Build the model spectrum from the reported parameter values
    emlineflux_model_best = EMFit.emlinemodel_bestfit(
        fastfit, redshift, emlinewave, resolution_matrix, camerapix)

    specphot['CHI2_LINE'] = np.sum(emlineivar * (emlineflux - emlineflux_model_pref)**2)
    specphot['NDATA_LINE'] = np.sum(emlineivar > 0)
    specphot['NFREE_LINE'] = nfree_pref
    for name, test in tests.items():
        if name == BROAD_MODEL:
            columns = ('DELTA_LINECHI2', 'DELTA_LINENDOF', 'BROAD_SNR')
        else:
            columns = constraints.get_test_columns(name)
        for col, value in zip(columns, test): # chi2_without - chi2_with, ndof_without - ndof_with, S/N
            fastfit[col] = value
    fastfit['DELTA_KINECHI2'] = delta_kinechi2 # chi2_constrained - chi2_relaxed
    fastfit['DELTA_KINENDOF'] = delta_kinendof # ndof_constrained - ndof_relaxed

    # chi2 of the full model
    specphot['CHI2'] = np.sum(emlineivar * (specflux - (continuummodel + smooth_continuum + emlineflux_model_best))**2)

    # The models are zero in pixels with no resolution data (and the smooth
    # continuum is also zero in pixels with no data), so fill in these gaps
    # before building the output model spectra.
    resgaps = np.hstack([res.gaps() for res in resolution_matrix])
    datagaps = (specflux == 0.) & (emlineivar == 0.)
    if np.any(resgaps):
        emlineflux_model_best = EMFit.emlinemodel_bestfit(
            fastfit, redshift, emlinewave,
            tuple([res.interpolate_gaps() for res in resolution_matrix]), camerapix)

    continuummodel_filled = continuummodel.copy()
    smooth_continuum_filled = smooth_continuum.copy()
    interpolate_masked_flux(emlinewave, continuummodel_filled, ~resgaps, camerapix)
    interpolate_masked_flux(emlinewave, smooth_continuum_filled, ~(resgaps | datagaps), camerapix)

    # Build the output model spectra.
    wave_out, continuum_out, emlineflux_out, spectra_out = build_coadded_models(
        data, emlinewave, emlineflux_model_best, continuummodel_filled, smooth_continuum_filled)

    # Optionally synthesize photometry (excluding the smooth continuum from the
    # model photometry!)
    if synthphot:
        specflux_out = continuum_out + emlineflux_out
        synthphot_spectrum(phot, data, specphot, wave_out, specflux_out,
                           spectra_out['SMOOTHCONTINUUM'].value[0])

    # measure DN(4000) without the emission lines
    if 'DN4000_IVAR' in specphot.value.dtype.names and specphot['DN4000_IVAR'] > 0.:
        flux_out_nolines = data['coadd_flux'] - emlineflux_out

        # use the inverse variance to ignore masked pixels (and for consistency
        # with DN4000_OBS)
        dn4000_nolines, _ = Photometry.get_dn4000(wave_out, flux_out_nolines,
                                                  flam_ivar=data['coadd_ivar'],
                                                  redshift=redshift, rest=False,
                                                  uniqueid=_uid(data))
        log.info(f'Dn(4000)={dn4000_nolines:.3f} in the emission-line subtracted spectrum.')
        specphot['DN4000'] = dn4000_nolines

        # Simple QA of the Dn(4000) estimate.
        if debug_plots:
            dn4000_ivar = specphot['DN4000_IVAR']
            if dn4000_ivar == 0.:
                log.info('Dn(4000) not measured; unable to generate QA figure.')
            else:
                import matplotlib.pyplot as plt
                import seaborn as sns

                pngfile = f'qa-dn4000-{data["uniqueid"]}.png'
                sns.set(context='talk', style='ticks', font_scale=0.7)

                dn4000, dn4000_obs = specphot['DN4000'], specphot['DN4000_OBS']
                dn4000_model, dn4000_model_ivar = specphot['DN4000_MODEL'], specphot['DN4000_MODEL_IVAR']

                dn4000_sigma = 1. / np.sqrt(dn4000_ivar)
                if dn4000_model_ivar > TINY:
                    dn4000_model_sigma = 1. / np.sqrt(dn4000_model_ivar)
                else:
                    dn4000_model_sigma = 0.

                restwave = wave_out / (1. + redshift) # [Angstrom]
                flam2fnu = (1 + redshift) * restwave**2 / (C_LIGHT * 1e5) * 1e-3 * 1e23 / FLUXNORM # [erg/s/cm2/A-->mJy, rest]
                fnu_obs = data['coadd_flux'] * flam2fnu # [mJy]
                fnu = flux_out_nolines * flam2fnu # [mJy]

                fnu_model = continuum_out * flam2fnu
                #fnu_fullmodel = modelflux * flam2fnu

                fnu_ivar = data['coadd_ivar'] / flam2fnu**2
                fnu_sigma, fnu_mask = ivar2var(fnu_ivar, sigma=True)

                I = (restwave > 3835.) * (restwave < 4115.)
                J = (restwave > 3835.) * (restwave < 4115.) * fnu_mask

                fig, ax = plt.subplots(figsize=(7, 6))
                ax.fill_between(restwave[I], fnu_obs[I]-fnu_sigma[I], fnu_obs[I]+fnu_sigma[I], color='red',
                                alpha=0.5, label=f'Observed Dn(4000)={dn4000:.3f}'+r'$\pm$'+f'{dn4000_sigma:.3f}')
                ax.plot(restwave[I], fnu[I], alpha=0.7, color='k', label=f'Line-free Dn(4000)={dn4000:.3f}' + \
                        r'$\pm$'+f'{dn4000_sigma:.3f}')
                #ax.plot(restwave[I], fnu_fullmodel[I], color='k', label=f'Model Dn(4000)={dn4000_model:.3f}')
                if dn4000_model_sigma > 0.:
                    ax.plot(restwave[I], fnu_model[I], alpha=0.7, label=f'Model Dn(4000)={dn4000_model:.3f}' + \
                            r'$\pm$'+f'{dn4000_model_sigma:.3f}')
                else:
                    ax.plot(restwave[I], fnu_model[I], alpha=0.7, label=f'Model Dn(4000)={dn4000_model:.3f}')
                ylim = ax.get_ylim()
                ax.fill_between([3850, 3950], [ylim[0], ylim[0]], [ylim[1], ylim[1]],
                                color='lightgray', alpha=0.5)
                ax.fill_between([4000, 4100], [ylim[0], ylim[0]], [ylim[1], ylim[1]],
                                color='lightgray', alpha=0.5)
                ax.set_xlabel(r'Rest Wavelength ($\AA$)')
                ax.set_ylabel(r'$F_{\nu}$ (mJy)')
                #ax.set_ylabel(r'$F_{\nu}\ ({\rm erg}~{\rm s}^{-1}~{\rm cm}^{-2}~{\rm Hz}^{-1})$')
                ax.legend(loc='upper left', fontsize=10)
                ax.set_title(f'Dn(4000): {data["uniqueid"]}')

                fig.tight_layout()
                fig.savefig(pngfile)#, bbox_inches='tight')
                plt.close()
                log.info(f'Wrote {pngfile}')

    log.debug(fsftime('emline_specfit', time.time()-tall))

    if debug_plots or log.isEnabledFor(logging.DEBUG):
        print(f'--- emline [{data["uniqueid"]}] ---')
        print(f'  rchi2(line) = {reduced_chi2(specphot.value, "LINE"):.3f}')

        # Kinematic group summary from line_stats (not stored in output table).
        def _kfmt(dv, dverr, sig, sigerr):
            dv_str  = f'{dv:+8.1f} ±{dverr:5.1f}' if dverr > 0. else f'{dv:+8.1f}       '
            sig_str = f'{sig:5.0f} ±{sigerr:4.0f}' if sigerr > 0. else f'{sig:5.0f}     '
            return f'dv = {dv_str} km/s    sigma = {sig_str} km/s'

        print('  kinematics:')
        print(f'    narrow   {_kfmt(C_LIGHT*(line_stats["NARROW_Z"][0]-redshift), C_LIGHT*line_stats["NARROW_ZRMS"][0], line_stats["NARROW_SIGMA"][0], line_stats["NARROW_SIGMARMS"][0])}')
        if np.any(EMFit.isBalmerBroad & EMFit.line_in_range):
            print(f'    broad    {_kfmt(C_LIGHT*(line_stats["BROAD_Z"][0]-redshift), C_LIGHT*line_stats["BROAD_ZRMS"][0], line_stats["BROAD_SIGMA"][0], line_stats["BROAD_SIGMARMS"][0])}')
        if np.any(EMFit.isBroad & EMFit.line_in_range):
            print(f'    UV       {_kfmt(C_LIGHT*(line_stats["UV_Z"][0]-redshift), C_LIGHT*line_stats["UV_ZRMS"][0], line_stats["UV_SIGMA"][0], line_stats["UV_SIGMARMS"][0])}')

        # Strong in-range line fluxes and rest-frame EW.
        isstrong_inrange = EMFit.line_table['isstrong'].value & EMFit.line_in_range
        if np.any(isstrong_inrange):
            fnames = fastfit.value.dtype.names
            print('  strong lines in range  [flux | EW (Å)]:')
            for lname in EMFit.line_table['name'].value[isstrong_inrange]:
                ucol     = lname.upper()
                ivar_col = f'{ucol}_FLUX_IVAR'
                if ivar_col not in fnames:
                    continue
                ivar = float(fastfit[ivar_col])
                if ivar <= 0.:
                    continue
                flux     = float(fastfit[f'{ucol}_FLUX'])
                flux_err = 1. / np.sqrt(ivar)
                snr      = flux * np.sqrt(ivar)
                line_str = f'    {ucol:20s}  {flux:8.1f} ±{flux_err:5.1f}   S/N(flux) = {snr:5.1f}'
                amp_col     = f'{ucol}_AMP'
                ampivar_col = f'{ucol}_AMP_IVAR'
                if amp_col in fnames and ampivar_col in fnames:
                    ampivar = float(fastfit[ampivar_col])
                    if ampivar > 0.:
                        amp     = float(fastfit[amp_col])
                        ampsnr  = amp * np.sqrt(ampivar)
                        line_str += f'   S/N(amp) = {ampsnr:5.1f}'
                ew_col     = f'{ucol}_EW'
                ewivar_col = f'{ucol}_EW_IVAR'
                ew     = float(fastfit[ew_col])     if ew_col     in fnames else 0.
                ewivar = float(fastfit[ewivar_col]) if ewivar_col in fnames else 0.
                if ew != 0.:
                    if ewivar > 0.:
                        line_str += f'   EW = {ew:7.1f} ±{1./np.sqrt(ewivar):5.1f} Å'
                    else:
                        line_str += f'   EW = {ew:7.1f} Å'
                print(line_str)

        # Non-parametric moments (see EmlineConstraints.moments) for labels
        # with at least one constituent line in range.
        if EMFit.moment_lines:
            fnames = fastfit.value.dtype.names
            moments_inrange = []
            for label, moment_line_names in EMFit.moment_lines.items():
                idxs = [EMFit.line_map[name] for name in moment_line_names if name in EMFit.line_map]
                if idxs and np.any(EMFit.line_in_range[idxs]):
                    moments_inrange.append(label)

            if moments_inrange:
                print('  moments  [moment1 (Å) | sigma=sqrt(moment2) (Å) | moment3 (Å³)]:')
                for label in moments_inrange:
                    col1, col2, col3 = f'{label}_MOMENT1', f'{label}_MOMENT2', f'{label}_MOMENT3'
                    if col1 not in fnames or col2 not in fnames or col3 not in fnames:
                        continue
                    m1, m2, m3 = float(fastfit[col1]), float(fastfit[col2]), float(fastfit[col3])
                    sigma = np.sqrt(m2) if m2 > 0. else 0.
                    print(f'    {label:12s}  moment1 = {m1:9.3f} Å   sigma = {sigma:6.3f} Å   moment3 = {m3:10.3f} Å³')

        # Specphot summary.
        snames = specphot.value.dtype.names

        def _sv(col, fmt='.2f', unit=''):
            """Value ± error (only when ivar > 0), with optional unit suffix."""
            if col not in snames:
                return '---'
            v  = float(specphot[col])
            ic = col + '_IVAR'
            iv = float(specphot[ic]) if ic in snames else 0.
            s  = format(v, fmt)
            if iv > 0.:
                s += f' ± {format(1./np.sqrt(iv), fmt)}'
            return s + (f' {unit}' if unit else '')

        print('  specphot:')
        r2, r2c, r2p = [format(reduced_chi2(specphot.value, fit), '.3f') for fit in (None, 'CONT', 'PHOT')]
        print(f'    rchi2 = {r2}   rchi2_cont = {r2c}   rchi2_phot = {r2p}')
        print(f'    vdisp = {_sv("VDISP", ".1f", "km/s")}   logmstar = {_sv("LOGMSTAR")}   age = {_sv("AGE", ".2f", "Gyr")}')
        print(f'    sfr = {_sv("SFR", ".2f", "Msun/yr")}   zzsun = {_sv("ZZSUN")}   AV = {_sv("AV")}')
        dn4000     = format(float(specphot['DN4000']),       '.3f') if 'DN4000'       in snames else '---'
        dn4000_obs = format(float(specphot['DN4000_OBS']),   '.3f') if 'DN4000_OBS'   in snames else '---'
        dn4000_mod = format(float(specphot['DN4000_MODEL']), '.3f') if 'DN4000_MODEL' in snames else '---'
        print(f'    dn4000 = {dn4000}  (obs = {dn4000_obs},  model = {dn4000_mod})')

    return spectra_out
