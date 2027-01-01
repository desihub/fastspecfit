"""
fastspecfit.test.test_emline_constraints
=========================================
Unit tests for EmlineConstraints and its integration with EMFitTools.
Tests cover file loading, consistency validation, line_bounds correctness,
amplitude constraint completeness, and EMFitTools wiring.  Fitting results
are not tested here.
"""
import os
import numpy as np
import pytest


# ── shared fixtures ───────────────────────────────────────────────────────────

@pytest.fixture(scope='module')
def ec():
    from fastspecfit.emlines import EmlineConstraints
    return EmlineConstraints()


@pytest.fixture(scope='module')
def line_table(ec):
    """Table of the lines to fit."""
    from fastspecfit.linetable import LineTable
    return ec.select_lines(LineTable().table)


@pytest.fixture(scope='module')
def emfit(line_table, ec):
    from fastspecfit.emlines import EMFitTools
    return EMFitTools(line_table, ec)


# ── Group 1: loading and error handling ──────────────────────────────────────

class TestLoading:

    def test_default_file_exists(self, ec):
        assert os.path.isfile(ec.file)

    def test_default_path_via_importlib(self, ec):
        # The path must be resolved through importlib.resources (same as LineTable),
        # so it should contain the package name in its path.
        assert 'fastspecfit' in ec.file

    def test_explicit_path_roundtrip(self, tmp_path):
        import shutil
        from fastspecfit.emlines import EmlineConstraints
        src = EmlineConstraints().file
        dest = str(tmp_path / 'constraints_copy.yaml')
        shutil.copy(src, dest)
        ec2 = EmlineConstraints(constraints_file=dest)
        assert ec2.file == dest
        assert set(ec2.profiles.keys()) == {'narrow_only', 'narrow_broad'}

    def test_missing_file_raises(self):
        from fastspecfit.emlines import EmlineConstraints
        with pytest.raises(FileNotFoundError, match='does not exist'):
            EmlineConstraints(constraints_file='/nonexistent/path/constraints.yaml')

    def test_profiles_present(self, ec):
        assert 'narrow_only' in ec.profiles
        assert 'narrow_broad' in ec.profiles

    def test_fitting_strategy_per_profile(self, ec):
        assert set(ec.final_pass.keys()) == {'narrow_only', 'narrow_broad'}

        for pname in ('narrow_only', 'narrow_broad'):
            fp = ec.final_pass[pname]
            assert fp['enabled']       is True
            assert fp['warm_start']    is True
            assert fp['adopt_if']      == 'chi2_improves'
            assert fp['inherit_in_mc'] is True
            assert 'mode' not in fp

    def test_group_final_pass(self, ec):
        gfp = ec.group_final_pass

        # narrow_only: both groups release vshift and sigma
        assert gfp['narrow_only.forbidden']['free_vshift']   is True
        assert gfp['narrow_only.forbidden']['free_sigma']    is False
        assert gfp['narrow_only.narrow_balmer']['free_vshift'] is True
        assert gfp['narrow_only.narrow_balmer']['free_sigma']  is False

        # narrow_broad: narrow_all frees vshift only
        assert gfp['narrow_broad.narrow_all']['free_vshift']  is False
        assert gfp['narrow_broad.narrow_all']['free_sigma']   is False
        # oiii_doublet and broad_balmer stay fully tied
        assert gfp['narrow_broad.oiii_doublet']['free_vshift'] is False
        assert gfp['narrow_broad.oiii_doublet']['free_sigma']  is False
        assert gfp['narrow_broad.broad_balmer']['free_vshift'] is False
        assert gfp['narrow_broad.broad_balmer']['free_sigma']  is False

        # global groups stay fully tied
        assert gfp['global.civ_1549']['free_vshift'] is False
        assert gfp['global.mgii_pair']['free_vshift']  is False
        assert gfp['global.lya_nv']['free_vshift'] is False
        assert gfp['global.lya_nv']['free_sigma']  is False

        # delta bounds: narrow groups use 100/100, broad groups use 500/1000
        assert gfp['global.civ_1549']['delta_sigma_max'] == 1000.0
        assert gfp['narrow_broad.narrow_all']['delta_vshift_max']  == 100.0
        assert gfp['narrow_broad.narrow_all']['delta_sigma_max']   == 100.0
        assert gfp['narrow_broad.broad_balmer']['delta_vshift_max'] == 500.0
        assert gfp['narrow_broad.broad_balmer']['delta_sigma_max']  == 1000.0
        assert gfp['global.mgii_pair']['delta_vshift_max'] == 500.0
        assert gfp['global.mgii_pair']['delta_sigma_max']   == 1000.0

    def test_locked_members(self, ec):
        gfp = ec.group_final_pass

        # Every group must carry a locked_members set.
        for key, val in gfp.items():
            assert 'locked_members' in val, f"'{key}' missing locked_members"

        # narrow_only.forbidden: only the constrained line of each doublet is
        # locked, since it moves with its reference line.
        forbidden_locked = gfp['narrow_only.forbidden']['locked_members']
        for line in (
            'oii_3726',                # doublet_ratios
            'sii_6731',                # doublet_ratios
            'nii_6548',                # amplitude_constraints.fixed
            'oiii_4959',               # amplitude_constraints.fixed
            'oii_7330',                # amplitude_constraints.fixed
            'nev_3346',                # amplitude_constraints.fixed
            'neiii_3968',              # amplitude_constraints.fixed
            'oi_6364',                 # amplitude_constraints.fixed
            'ariii_7751',              # amplitude_constraints.fixed
        ):
            assert line in forbidden_locked, \
                f"Expected '{line}' in narrow_only.forbidden locked_members"

        # The other members of the forbidden group must not be locked.
        for line in ('oii_3729', 'sii_6716', 'nev_3426', 'neiii_3869', 'oi_6300', 'nii_6584', 'oiii_4363', 'nii_5755', 'siii_6312', 'siii_9069'):
            assert line not in forbidden_locked, \
                f"'{line}' should not be in narrow_only.forbidden locked_members"

        # narrow_balmer has no doublet members.
        assert gfp['narrow_only.narrow_balmer']['locked_members'] == set()

        assert ec.paired_lines['nev_3426'] == ['nev_3346']
        assert ec.paired_lines['oii_3729'] == ['oii_3726']

        # global mgii_pair: the ratio is fixed, so only MgII 2796 is locked.
        mgii_locked = gfp['global.mgii_pair']['locked_members']
        assert 'mgii_2796' in mgii_locked
        assert 'mgii_2803' not in mgii_locked

        # narrow_broad.oiii_doublet: only the member is locked.
        oiii_locked = gfp['narrow_broad.oiii_doublet']['locked_members']
        assert 'oiii_4959' in oiii_locked
        assert 'oiii_5007' not in oiii_locked


# ── Group 2: consistency check ────────────────────────────────────────────────

class TestConsistencyCheck:

    def test_bundled_files_pass(self):
        from fastspecfit.emlines import EmlineConstraints
        from fastspecfit.linetable import LineTable
        EmlineConstraints(line_table=LineTable().table)   # must not raise

    def test_select_lines(self, ec):
        """Only the lines in the constraints file are fit."""
        from fastspecfit.linetable import LineTable
        master = LineTable().table
        table = ec.select_lines(master)
        assert set(table['name']) == set(ec.line_roles)
        assert 'pa9' in master['name'] and 'pa9' not in table['name']
        assert 'role' not in master.colnames # not modified

        roles = dict(table.iterrows('name', 'role'))
        assert roles['civ_1549'] == 'broad'
        assert roles['halpha'] == roles['oiii_5007'] == 'narrow'
        assert roles['halpha_broad'] == 'broad_balmer'

        # lines of the same doublet or with the same label are listed once
        titles = dict(table.iterrows('name', 'nicename'))
        assert titles['oiii_5007'] == r'[OIII]-$\lambda\lambda$4959,5007'
        assert titles['h8'] == titles['neiii_3869'] == r'[NeIII]-$\lambda$3869+H8'

    def test_panel_titles(self):
        """Each ion is listed once per QA panel, and the panels are small."""
        from importlib import resources
        from fastspecfit.emlines import EmlineConstraints
        from fastspecfit.linetable import LineTable
        hii = str(resources.files('fastspecfit').joinpath('data/emline-constraints-hii.yaml'))
        table = EmlineConstraints(hii).select_lines(LineTable().table)
        titles = dict(table.iterrows('name', 'nicename'))
        assert titles['hei_4388'] == titles['hei_4471'] == r'HeI-$\lambda\lambda$4388,4471'
        assert titles['hgamma'] == r'[FeII]-$\lambda\lambda$4288,4360+H$\gamma$+[OIII]-$\lambda$4363'
        assert titles['h12'] == r'H9--H12+HeI-$\lambda$3820'
        for title in set(table['nicename']):
            assert len(set(table['restwave'][table['nicename'] == title])) <= 6

    def test_spread_labels(self):
        """Overlapping labels are separated; isolated ones do not move."""
        from fastspecfit.qa import _spread_labels
        pos = np.array([50., 10., 11., 10.5, 80.])
        new = _spread_labels(pos, 2.)
        assert np.all(np.argsort(new) == np.argsort(pos))
        assert np.min(np.diff(np.sort(new))) >= 2. - 1e-9
        assert new[0] == 50. and new[4] == 80.
        assert np.isclose(np.mean(new[1:4]), 10.5)

    @staticmethod
    def _group(raw, name, profile='narrow_only'):
        group, = [g for g in raw['profiles'][profile]['kinematic_groups'] if g['name'] == name]
        return group

    @staticmethod
    def _free_civ(raw):
        """Move CIV from its own group to free_lines, which use the default role and priors."""
        raw['global']['kinematic_groups'] = [g for g in raw['global']['kinematic_groups'] if g['name'] != 'civ_1549']
        raw['global']['free_lines'] = ['civ_1549']
        return raw['global']

    @pytest.mark.parametrize('edit, match', [
        (lambda raw, group: group(raw, 'forbidden').pop('role'), 'must have a role'),
        (lambda raw, group: group(raw, 'forbidden').update(role='wide'), 'must have a role'),
        (lambda raw, group: TestConsistencyCheck._free_civ(raw).pop('default_role'), 'default_role'),
        (lambda raw, group: group(raw, 'forbidden').update(role='broad'), 'same role and bounds'),
        (lambda raw, group: group(raw, 'forbidden')['bounds']['sigma'].update(max=500.), 'same role and bounds'),
        (lambda raw, group: group(raw, 'forbidden')['bounds']['sigma'].update(min=800.), 'sigma bounds'),
        (lambda raw, group: group(raw, 'forbidden')['bounds']['vshift'].update(min=-100.), 'symmetric'),
        (lambda raw, group: group(raw, 'forbidden')['members'].append('hbeta'), 'more than once'),
        (lambda raw, group: group(raw, 'forbidden')['members'].append('civ_1549'), 'more than once'),
        (lambda raw, group: group(raw, 'forbidden')['members'].remove('oi_6300'), 'missing lines'),
        (lambda raw, group: [raw['profiles'][p]['fixed_lines'].append('pa9') for p in raw['profiles']], 'not fit in any'),
        (lambda raw, group: raw.update(moments=[{'label': 'PA9', 'lines': ['pa9']}]), 'moment group'),
        (lambda raw, group: raw['amplitude_constraints']['fixed'][0].update(ref='pa9'), "amplitude constraint of 'nii_6548'"),
        (lambda raw, group: raw['global'].update(max_mask_sigma=-1.), 'max_mask_sigma'),
        (lambda raw, group: raw['profiles']['narrow_only'].update(followers=['hbeta']), 'only the narrow_broad profile'),
        (lambda raw, group: raw['profiles']['narrow_broad'].update(followers=['pa9']), 'not members'),
        (lambda raw, group: raw['profiles']['narrow_broad'].update(followers=['nii_6584']), 'all the lines of a doublet'),
        (lambda raw, group: raw['profiles']['narrow_broad'].update(
            optional_lines={'narrow_balmer': {'lines': ['halpha'], 'test': {'max_sigma': -1.}}}), 'max_sigma'),
    ])
    def test_rules(self, ec, tmp_path, edit, match):
        """The rules listed at the top of the constraints file are enforced."""
        import yaml
        from fastspecfit.emlines import EmlineConstraints
        with open(ec.file) as fh:
            raw = yaml.safe_load(fh)
        edit(raw, self._group)
        bad = tmp_path / 'bad.yaml'
        bad.write_text(yaml.dump(raw))
        with pytest.raises(ValueError, match=match):
            EmlineConstraints(str(bad))

    @pytest.mark.parametrize('edit, match', [
        (lambda raw, wing: raw['components'][0].update(suffix='Wing_1'), 'suffix'),
        (lambda raw, wing: raw['components'][0]['lines'].append('hbeta'), 'not placed'),
        (lambda raw, wing: raw['components'].append(raw['components'][0]), 'more than once'),
        (lambda raw, wing: raw['combined'][0].update(label='oiii_5007'), 'same name'),
        (lambda raw, wing: wing['initial'].update(sigma=2000.), 'outside its bounds'),
        (lambda raw, wing: wing['test'].update(snr=3.), 'can only have'),
        (lambda raw, wing: wing['test'].update(min_core_snr=-1.), 'min_core_snr'),
        (lambda raw, wing: wing.update(narrow_core=1), 'narrow_core'),
        (lambda raw, wing: raw['global']['kinematic_groups'][0].update(tie_core=True), 'tie_core'), # no components
        (lambda raw, wing: raw['profiles']['narrow_only']['kinematic_groups'][0].update(test={}), "'global' section"),
        (lambda raw, wing: raw['combined'][0]['lines'].append('hbeta'), 'different wavelengths'),
        (lambda raw, wing: None, None), # no errors
    ])
    def test_component_rules(self, wing_constraints, tmp_path, edit, match):
        """Rules for additional components and optional kinematic groups."""
        import copy, yaml
        from fastspecfit.emlines import EmlineConstraints
        from fastspecfit.linetable import LineTable
        raw = copy.deepcopy(wing_constraints)
        edit(raw, raw['global']['kinematic_groups'][-1])
        filename = tmp_path / 'wing.yaml'
        filename.write_text(yaml.dump(raw))
        master = LineTable().table
        if match is not None:
            with pytest.raises(ValueError, match=match):
                EmlineConstraints(str(filename)).select_lines(master)
            return

        ec = EmlineConstraints(str(filename))
        table = ec.select_lines(master)
        names = list(table['name'])
        assert names.index('oiii_5007_wing') == names.index('oiii_5007') + 1
        assert 'oiii_5007_wing' not in master['name']

        # the ratio of the doublet is inherited
        ratios = {entry['line']: (entry['ref'], entry['factor']) for entry in ec.amplitude_fixed}
        assert ratios['oiii_4959_wing'] == ('oiii_5007_wing', ratios['oiii_4959'][1])

        # optional lines are not masked if they are not fit
        assert not ec.unmasked_lines
        assert EmlineConstraints(str(filename), optional_lines=False).unmasked_lines == {'oiii_4959_wing', 'oiii_5007_wing'}

        # catalogs from before the wing was added
        older = [f'{name.upper()}_AMP' for name in names if not name.endswith('_wing')]
        assert set(ec.select_lines(master, older)['name']) == set(names) - {'oiii_4959_wing', 'oiii_5007_wing'}

    def test_broad_halpha_required(self, ec, tmp_path):
        """A line list with broad lines must include broad H-alpha, but the
        broad lines are optional."""
        import yaml
        from fastspecfit.emlines import EmlineConstraints
        with open(ec.file) as fh:
            raw = yaml.safe_load(fh)
        custom = tmp_path / 'custom.yaml'

        # another line becomes the anchor of the broad lines
        raw['profiles']['narrow_only']['fixed_lines'].remove('halpha_broad')
        group = self._group(raw, 'broad_balmer', 'narrow_broad')
        assert group['anchor'] == 'halpha_broad'
        group['members'].remove('hbeta_broad')
        group['anchor'] = 'hbeta_broad'
        raw['moments'] = []
        custom.write_text(yaml.dump(raw))
        with pytest.raises(ValueError, match=r"not fit: \['halpha_broad'\]"):
            EmlineConstraints(str(custom))

        raw['profiles']['narrow_only']['fixed_lines'] = []
        raw['profiles']['narrow_broad']['kinematic_groups'].remove(group)
        custom.write_text(yaml.dump(raw))
        roles = EmlineConstraints(str(custom)).line_roles
        assert 'halpha' in roles and 'broad_balmer' not in roles.values()

    @pytest.mark.parametrize('constraints_file', [
        'emline-constraints.yaml', 'emline-constraints-hii.yaml', 'emline-constraints-qso.yaml',
        'emline-constraints-v3.yaml'])
    def test_blends(self, constraints_file):
        """A blend is never fit together with its individual lines."""
        from importlib import resources
        from fastspecfit.emlines import EmlineConstraints
        lines = set(EmlineConstraints(str(resources.files('fastspecfit').joinpath(f'data/{constraints_file}'))).line_roles)
        for blend, parts in {'siliv_oiv_1399': {'siliv_1396'}, 'ciii_siliii_1908': {'ciii_1908', 'siliii_1892'}}.items():
            assert blend not in lines or not parts & lines

    def test_extra_yaml_line_raises(self, line_table, tmp_path):
        import yaml
        from fastspecfit.emlines import EmlineConstraints

        with open(EmlineConstraints().file) as fh:
            raw = yaml.safe_load(fh)

        # Inject a line name that does not exist in emlines.ecsv.
        raw['profiles']['narrow_only'].setdefault('free_lines', [])
        raw['profiles']['narrow_only']['free_lines'].append('nonexistent_line_xyz')

        bad_yaml = tmp_path / 'bad_constraints.yaml'
        with open(bad_yaml, 'w') as fh:
            yaml.dump(raw, fh)

        raw['profiles']['narrow_broad'].setdefault('free_lines', [])
        raw['profiles']['narrow_broad']['free_lines'].append('nonexistent_line_xyz')
        with open(bad_yaml, 'w') as fh:
            yaml.dump(raw, fh)

        with pytest.raises(ValueError, match='not in the emission-line table'):
            EmlineConstraints(constraints_file=str(bad_yaml), line_table=line_table)


    def test_split_doublet_raises(self, tmp_path):
        import yaml
        from fastspecfit.emlines import EmlineConstraints, _getlist

        with open(EmlineConstraints().file) as fh:
            raw = yaml.safe_load(fh)

        # Move [OIII] 4959 out of its kinematic group and make it a free line.
        profile = raw['profiles']['narrow_only']
        for g in _getlist(profile, 'kinematic_groups') + _getlist(raw['global'], 'kinematic_groups'):
            if 'oiii_4959' in _getlist(g, 'members'):
                g['members'].remove('oiii_4959')
                break
        else:
            pytest.fail('oiii_4959 is not a group member in narrow_only')
        profile.setdefault('free_lines', [])
        profile['free_lines'].append('oiii_4959')

        bad_yaml = tmp_path / 'split_doublet.yaml'
        with open(bad_yaml, 'w') as fh:
            yaml.dump(raw, fh)

        with pytest.raises(ValueError, match='same kinematic group'):
            EmlineConstraints(constraints_file=str(bad_yaml))


def test_hii_lines(ec):
    """The HII-region list uses the same line table as the default one."""
    from importlib import resources
    from fastspecfit.emlines import EmlineConstraints
    from fastspecfit.linetable import LineTable
    master = LineTable().table
    hii = EmlineConstraints(str(resources.files('fastspecfit').joinpath('data/emline-constraints-hii.yaml')), master)
    table = hii.select_lines(master)
    assert len(table) > len(ec.line_roles)
    assert 'pa9' in table['name'] and 'civ_1549' not in table['name']
    # every known line is used by at least one of the lists, except the
    # individual lines of the blends and the ones which are only for quasars
    assert set(master['name']) - set(ec.line_roles) - set(hii.line_roles) == {
        'siliv_1396', 'siliii_1892', 'ciii_1908', 'oi_1304', 'heii_1640', 'heii_4686_broad'}
    # broad Balmer lines are not fit in HII regions
    assert 'broad_balmer' not in hii.line_roles.values()


# ── Group 3: line_bounds ──────────────────────────────────────────────────────

class TestLineBounds:

    def test_narrow_forbidden_anchor(self, ec):
        # oiii_5007 is the anchor of the forbidden group in narrow_only.
        sigma_min, sigma_max, vshift_max = ec.line_bounds('oiii_5007')
        assert sigma_min >= 0.
        assert 0. < sigma_max <= 1000.
        assert vshift_max > 0.

    def test_narrow_balmer_member(self, ec):
        sigma_min, sigma_max, vshift_max = ec.line_bounds('hbeta')
        assert 0. < sigma_max <= 1000.
        assert vshift_max <= 1000.

    def test_broad_balmer_line(self, ec):
        sigma_min, sigma_max, vshift_max = ec.line_bounds('hbeta_broad')
        assert sigma_max > 1000.    # broad Balmer group allows much wider sigma
        assert vshift_max >= 2000.

    def test_uv_free_line(self, ec):
        # civ_1549 is in global.free_lines and gets global default bounds.
        sigma_min, sigma_max, vshift_max = ec.line_bounds('civ_1549')
        assert sigma_max > 1000.
        assert vshift_max >= 2000.

    def test_global_micro_group_line(self, ec):
        # nv_1240 is tied to lyalpha; civ_1549 is in its own group, and can be more shifted.
        assert ec.line_bounds('nv_1240') == ec.line_bounds('lyalpha') == (1., 6000., 2500.)
        assert ec.line_bounds('civ_1549') == (1., 6000., 4000.)
        # mgii_2796 is a member of the global mgii_pair kinematic pair.
        sigma_min, sigma_max, vshift_max = ec.line_bounds('mgii_2796')
        assert sigma_max > 1000.
        # heii_4686 is tied to the other narrow lines.
        assert ec.line_bounds('heii_4686') == ec.line_bounds('hbeta')

    def test_fixed_in_one_profile_gets_real_bounds(self, ec):
        """Regression: hgamma_broad is in narrow_only.fixed_lines but belongs to
        the broad_balmer kinematic group in narrow_broad.  line_bounds must
        return the non-zero bounds from the kinematic group, not zeros."""
        sigma_min, sigma_max, vshift_max = ec.line_bounds('hgamma_broad')
        assert sigma_max > 0., \
            'Expected non-zero sigma_max; got zeros because fixed_lines was checked first'

    def test_all_bounds_are_floats(self, ec, line_table):
        """Every line in emlines.ecsv must return float-typed bounds (not str)."""
        for name in line_table['name']:
            bounds = ec.line_bounds(name)
            for val in bounds:
                assert isinstance(val, float), \
                    f"line '{name}': expected float bound, got {type(val).__name__} ({val!r})"

    def test_all_sigma_bounds_ordered(self, ec, line_table):
        """sigma_min <= sigma_max for every line that is not purely fixed."""
        for name in line_table['name']:
            sigma_min, sigma_max, *_ = ec.line_bounds(name)
            assert sigma_min <= sigma_max, \
                f"line '{name}': sigma_min={sigma_min} > sigma_max={sigma_max}"

    def test_unknown_line_raises(self, ec):
        with pytest.raises(ValueError, match='not found'):
            ec.line_bounds('completely_unknown_line_zz99')


# ── Group 4: doublet and amplitude constraints ────────────────────────────────

class TestAmplitudeConstraints:

    def test_doublet_ratios_all_present(self, ec):
        names = {dr['param_name'] for dr in ec.doublet_ratios}
        assert 'oii_doublet_ratio'  in names
        assert 'sii_doublet_ratio'  in names

    def test_doublet_ratio_bounds_are_floats(self, ec):
        for dr in ec.doublet_ratios:
            lo = float(dr['bounds']['min'])
            hi = float(dr['bounds']['max'])
            assert isinstance(lo, float)
            assert isinstance(hi, float)
            assert lo < hi, f"{dr['param_name']}: min >= max"

    def test_doublet_ratio_initial_within_bounds(self, ec):
        for dr in ec.doublet_ratios:
            lo  = float(dr['bounds']['min'])
            hi  = float(dr['bounds']['max'])
            ini = float(dr['initial'])
            assert lo <= ini <= hi, \
                f"{dr['param_name']}: initial {ini} outside [{lo}, {hi}]"

    def test_ratio_columns(self, ec, line_table):
        # Derived from the constraint file, in rest-wavelength order.
        assert ec.ratio_columns(line_table) == [
            'MGII_DOUBLET_RATIO', 'NEV_DOUBLET_RATIO', 'OII_DOUBLET_RATIO',
            'NEIII_DOUBLET_RATIO', 'OIII_DOUBLET_RATIO', 'OIII_DOUBLET_RATIO_WING',
            'OI_DOUBLET_RATIO', 'NII_DOUBLET_RATIO', 'SII_DOUBLET_RATIO', 'OIIRED_DOUBLET_RATIO',
            'ARIII_DOUBLET_RATIO']

    def test_ratio_columns_skip_missing_lines(self, ec, line_table):
        subset = line_table[line_table['name'] != 'mgii_2796']
        assert 'MGII_DOUBLET_RATIO' not in ec.ratio_columns(subset)

    def test_amplitude_fixed_all_present(self, ec):
        lines = {fc['line'] for fc in ec.amplitude_fixed}
        assert 'nii_6548'  in lines
        assert 'oiii_4959' in lines
        assert 'oii_7330'  in lines
        assert 'mgii_2796' in lines

    def test_amplitude_fixed_factors_correct(self, ec):
        # Tolerance of 1e-3 catches gross errors while allowing for YAML
        # floating-point representation (factors are ~0.3–0.8).
        factors = {fc['line']: float(fc['factor']) for fc in ec.amplitude_fixed}
        assert abs(factors['nii_6548']  - 1. / 3.0326) < 1e-3
        assert abs(factors['oiii_4959'] - 1. / 2.9643) < 1e-3
        assert abs(factors['oii_7330']  - 1. / 1.225)  < 1e-3
        assert abs(factors['mgii_2796'] - 1.5 * 2803.53 / 2796.352) < 1e-3

    def test_shared_ratios(self, ec):
        """The default and HII-region lists have the same fixed ratios, and a
        ratio which is only fixed in one of them has the same definition."""
        from importlib import resources
        from fastspecfit.emlines import EmlineConstraints
        hii = EmlineConstraints(str(resources.files('fastspecfit').joinpath('data/emline-constraints-hii.yaml')))
        fixed = {e['line']: (e['ref'], e['factor']) for e in hii.amplitude_fixed}
        shared = [e for e in ec.amplitude_fixed if e['line'] in fixed]
        assert {e['line'] for e in shared} >= {'nev_3346', 'neiii_3968', 'oi_6364', 'ariii_7751'}
        for entry in shared:
            assert fixed[entry['line']] == (entry['ref'], entry['factor'])

        ratios = [{e['param_name'].upper(): (e['line'], e['ref']) for e in c.amplitude_fixed + c.doublet_ratios}
                  for c in (ec, hii)]
        common = set(ratios[0]) & set(ratios[1])
        assert 'OIII_DOUBLET_RATIO' in common
        for name in common:
            assert ratios[0][name] == ratios[1][name], name

    def test_mgii_ratio_is_physical(self):
        """The ratio is fixed in the default list, but not for HII regions."""
        import yaml
        from importlib import resources
        with open(resources.files('fastspecfit').joinpath('data/emline-constraints-hii.yaml')) as fh:
            ratios = yaml.safe_load(fh)['amplitude_constraints']['doublet_ratios']
        bounds, = [r['bounds'] for r in ratios if r['param_name'] == 'mgii_doublet_ratio']
        assert (bounds['min'], bounds['max']) == (1., 2.)


    def test_kinematic_priors(self, ec, line_table, tmp_path):
        import yaml
        from fastspecfit.emlines import EmlineConstraints, EMFitTools, ParamType

        assert ec.group_prior['narrow_only.forbidden'] == (100., 100.)
        assert ec.group_prior[''] == ec.default_prior == (1000., 1000.)
        assert set(ec.group_prior) == set(ec.group_final_pass) | {''}

        emfit = EMFitTools(line_table, ec)
        emfit.compute_inrange_lines(0.2)
        for linemodel in emfit.build_linemodels():
            isamp = emfit.param_table['type'].value == ParamType.AMPLITUDE
            assert np.all(np.isinf(linemodel['prior_sigma'][isamp]))
            assert np.all(np.isfinite(linemodel['prior_sigma'][~isamp]))

        # priors are optional, but must be sensible
        def _write(prior):
            with open(ec.file) as fh:
                raw = yaml.safe_load(fh)
            TestConsistencyCheck._free_civ(raw)['default_prior'] = prior
            outfile = str(tmp_path / 'constraints_prior.yaml')
            with open(outfile, 'w') as fh:
                yaml.safe_dump(raw, fh)
            return outfile

        assert EmlineConstraints(_write(None)).default_prior == (np.inf, np.inf)
        assert EmlineConstraints(_write({'vshift': 50., 'sigma': None})).default_prior == (50., np.inf)
        for bad in ({'vshift': -1.}, {'width': 100.}, {'sigma': {'center': 2000.}},
                    {'sigma': {'center': None, 'width': 100.}}, {'sigma': {'center': 2e4, 'width': 100.}}):
            with pytest.raises(ValueError, match='prior'):
                EmlineConstraints(_write(bad))

        # the center is optional, and defaults to the initial value
        ec2 = EmlineConstraints(_write({'vshift': 1000., 'sigma': {'center': 2000., 'width': 900.}}))
        assert ec2.default_prior == (1000., 900.)
        emfit = EMFitTools(line_table, ec2)
        emfit.compute_inrange_lines(2.5)
        linemodel, _ = emfit.build_linemodels()
        initials = np.arange(len(linemodel), dtype=float)
        prior_mean = emfit.get_prior_mean(linemodel, initials)
        _, vshift, sigma = emfit.line_table['params'][emfit.line_map['civ_1549']]
        assert linemodel['prior_sigma'][sigma] == 900.
        assert prior_mean[sigma] == 2000.
        # the UV lines have their own prior centers
        uv = ('', 'global.lya_nv', 'global.mgii_pair', 'global.siliv_oiv_1399', 'global.aliii_1857', 'global.ciii_siliii_1908')
        others = np.array([gname not in uv for gname in linemodel['group_name']])
        assert np.array_equal(prior_mean[others], initials[others])
        assert prior_mean[vshift] == initials[vshift]

    @pytest.mark.parametrize('constraints_file', ['emline-constraints.yaml', 'emline-constraints-hii.yaml'])
    def test_allow_negative_default(self, constraints_file, tmp_path):
        """Signed amplitudes are the default, even if the key is missing."""
        import yaml
        from importlib import resources
        from fastspecfit.emlines import EmlineConstraints
        bundled = str(resources.files('fastspecfit').joinpath(f'data/{constraints_file}'))
        assert EmlineConstraints(bundled).allow_negative is True

        with open(bundled) as fh:
            raw = yaml.safe_load(fh)
        del raw['amplitude_constraints']['allow_negative']
        outfile = str(tmp_path / constraints_file)
        with open(outfile, 'w') as fh:
            yaml.safe_dump(raw, fh)
        assert EmlineConstraints(outfile).allow_negative is True

    @staticmethod
    def _write_allow_negative(ec, tmp_path, value):
        import yaml
        with open(ec.file) as fh:
            raw = yaml.safe_load(fh)
        raw['amplitude_constraints']['allow_negative'] = value
        outfile = str(tmp_path / 'constraints_negative.yaml')
        with open(outfile, 'w') as fh:
            yaml.safe_dump(raw, fh)
        return outfile

    @pytest.mark.parametrize('allow_negative', [True, False])
    def test_allow_negative_bounds(self, ec, line_table, tmp_path, allow_negative):
        from fastspecfit.emlines import EmlineConstraints, EMFitTools, ParamType
        outfile = self._write_allow_negative(ec, tmp_path, allow_negative)
        ec2 = EmlineConstraints(constraints_file=outfile)
        assert ec2.allow_negative is allow_negative

        # every amplitude lower bound (excluding the doublet ratios, which
        # keep their own bounds) is either zero or symmetric about zero
        emfit2 = EMFitTools(line_table, ec2)
        _, bounds = emfit2._initial_guesses_and_bounds({}, np.zeros(10))
        amp_idx = emfit2.line_table['params'][:, ParamType.AMPLITUDE]
        amp_idx = np.setdiff1d(amp_idx, emfit2.doublet_idx)
        assert np.all(bounds[amp_idx, 1] > 0.)
        assert np.all(bounds[amp_idx, 0] == (-bounds[amp_idx, 1] if allow_negative else 0.))

    def test_allow_negative_not_bool_raises(self, ec, tmp_path):
        from fastspecfit.emlines import EmlineConstraints
        outfile = self._write_allow_negative(ec, tmp_path, 'yes please')
        with pytest.raises(ValueError, match='allow_negative'):
            EmlineConstraints(constraints_file=outfile)


# ── Group 5: EMFitTools wiring ────────────────────────────────────────────────

class TestEMFitToolsIntegration:

    def test_doublet_idx_count_matches_constraints(self, emfit, ec):
        assert len(emfit.doublet_idx) == len(ec.doublet_ratios)

    def test_doublet_param_names_match_constraints(self, emfit, ec):
        expected = {dr['param_name'] for dr in ec.doublet_ratios}
        actual   = set(emfit.param_table['name'][emfit.doublet_idx])
        assert actual == expected

    @pytest.mark.parametrize('kwargs', [{}, {'initial_linesigma_broad': 5000., 'initial_linevshift_broad': -2000.}])
    def test_no_bound_violations_after_initial_guesses(self, emfit, kwargs):
        """_initial_guesses_and_bounds must produce no out-of-bounds initials.

        Regressions: hgamma_broad_sigma had initial=1000 but bound=(0, 0), and the
        width of the line mask can be larger than the maximum of one line (AlIII 1857).
        """
        dummy_linepix = {}
        dummy_flux    = np.ones(1000)
        initials, bounds = emfit._initial_guesses_and_bounds(
            dummy_linepix, dummy_flux, **kwargs)

        violations = []
        for i, (iv, (lb, ub)) in enumerate(zip(initials, bounds)):
            if lb == ub == 0.:
                continue   # truly fixed parameter; optimizer never sees it
            if iv < lb or iv > ub:
                violations.append(
                    (emfit.param_table['name'][i], iv, lb, ub))

        assert violations == [], \
            'Initial values outside bounds:\n' + '\n'.join(
                f'  {n}: {iv:.4g} not in [{lb:.4g}, {ub:.4g}]'
                for n, iv, lb, ub in violations)

    def test_build_linemodels_returns_two_tables(self, emfit):
        emfit.compute_inrange_lines(redshift=0.1)
        broad, nobroad = emfit.build_linemodels()
        assert set(broad.colnames)   >= {'free', 'fixed', 'tiedtoparam', 'tiedfactor'}
        assert set(nobroad.colnames) >= {'free', 'fixed', 'tiedtoparam', 'tiedfactor'}
        assert len(broad) == len(nobroad) == len(emfit.param_table)

    def test_nobroad_broad_lines_are_fixed(self, emfit):
        """narrow_only profile: broad Balmer lines must be fixed in linemodel_nobroad."""
        emfit.compute_inrange_lines(redshift=0.1)
        _, nobroad = emfit.build_linemodels()
        for line_name in ('halpha_broad', 'hbeta_broad', 'hgamma_broad'):
            if line_name not in emfit.line_map:
                continue
            for p in emfit.line_table['params'][emfit.line_map[line_name]]:
                assert nobroad['fixed'][p], \
                    f'{line_name} param {p} should be fixed in linemodel_nobroad'

    def test_broad_broad_lines_are_free(self, emfit):
        """narrow_broad profile: broad Balmer anchor must not be fixed in linemodel_broad."""
        emfit.compute_inrange_lines(redshift=0.1)
        broad, _ = emfit.build_linemodels()
        anchor = 'halpha_broad'
        if anchor in emfit.line_map:
            amp, vshift, sigma = emfit.line_table['params'][emfit.line_map[anchor]]
            # Amplitude may still be fixed if the line is out of range,
            # but vshift and sigma should be free when in range.
            if emfit.line_in_range[emfit.line_map[anchor]]:
                assert broad['free'][vshift] or not broad['fixed'][vshift]
                assert broad['free'][sigma]  or not broad['fixed'][sigma]


# ── Group 6: singletons wiring ────────────────────────────────────────────────

class TestSingletonsWiring:

    def test_constraints_populated(self, templates):
        from fastspecfit.singlecopy import sc_data
        from fastspecfit.emlines import EmlineConstraints
        sc_data.initialize(template_file=templates)
        assert isinstance(sc_data.constraints, EmlineConstraints)
        assert os.path.isfile(sc_data.constraints.file)

    def test_custom_constraints_file(self, templates, tmp_path):
        import shutil
        from fastspecfit.singlecopy import sc_data
        from fastspecfit.emlines import EmlineConstraints
        src  = EmlineConstraints().file
        dest = str(tmp_path / 'custom_constraints.yaml')
        shutil.copy(src, dest)
        sc_data.initialize(template_file=templates, constraints_file=dest)
        assert sc_data.constraints.file == dest
        # Restore default for subsequent tests.
        sc_data.initialize(template_file=templates)
