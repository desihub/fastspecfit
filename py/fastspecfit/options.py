"""
fastspecfit.options
===================

Command-line options shared by ``fastspec``, ``fastphot``, ``stackfit``,
``fastqa``, and ``mpi-fastspecfit``.

An option which is defined here is automatically forwarded by
``mpi-fastspecfit``; see :func:`format_options`.

"""
import argparse
import os
import re

from fastspecfit import __version__
from fastspecfit.components import QuasarContinuum
from fastspecfit.cosmo import COSMOLOGY_MODELS, DEFAULT_COSMOLOGY, DEFAULT_OMEGA_M
from fastspecfit.logger import log
from fastspecfit.modes import get_mode
from fastspecfit.templates import Templates, VDISP_NOMINAL, VDISP_BOUNDS, TAUV_BOUNDS, DUST_SLOPE, DUST_SLOPE_BOUNDS
from fastspecfit.util import FLUXCAL_UNCERTAINTY, NMONTE_DEFAULT, SMOOTH_KNOT_SPACING


def add_version_option(parser):
    """Add ``--version``, which prints the version of FastSpecFit and exits.

    This is separate from the other options because it is not forwarded by
    ``mpi-fastspecfit``.

    Parameters
    ----------
    parser : :class:`argparse.ArgumentParser`
        Parser to update.

    """
    parser.add_argument('--version', action='version', version=f'fastspecfit {__version__}',
                        help='Print the version of FastSpecFit and exit.')


def add_model_options(parser):
    """Add the options which define the model, for both the fitting and the QA.

    Parameters
    ----------
    parser : :class:`argparse.ArgumentParser`
        Parser to update.

    """
    group = parser.add_argument_group('Physical model and photometry')
    group.add_argument('--templates', type=str, default=None, help='Optional full path and filename to the templates.')
    group.add_argument('--templateversion', type=str, default=Templates.DEFAULT_TEMPLATEVERSION, help='Template version number.')
    group.add_argument('--imf', type=str, default=Templates.DEFAULT_IMF, help='Initial mass function.')
    group.add_argument('--emlinesfile', type=str, default=None, help='Table of all the known emission lines.')
    group.add_argument('--constraintsfile', type=str, default=None, help='YAML file with the emission lines to fit and their constraints; the default depends on the fitting mode.')
    group.add_argument('--cosmology', type=str, default=None, choices=COSMOLOGY_MODELS,
                       help='Use an alternate cosmology model instead of the tabulated DESI fiducial cosmology.')
    group.add_argument('--omega-m', type=float, default=DEFAULT_OMEGA_M,
                       help='Matter density parameter; only used with --cosmology flatLCDM (h is fixed at 1).')
    group.add_argument('--mapdir', type=str, default=None, help='Optional directory name for the dust maps.')
    group.add_argument('--fphotodir', type=str, default=None, help='Top-level location of the source photometry.')
    group.add_argument('--fphotofile', type=str, default=None, help='Photometric information file.')


def infer_model_options(args, header):
    """Set the options which define the model from the header of a catalog.

    Options which are not ``None`` take precedence over the header, and the
    default is used if the header does not have the information. The locations
    of the dust maps and photometry (``mapdir`` and ``fphotodir``) are not
    inferred because they depend on the machine.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Options defined by :func:`add_model_options`, updated in place.
    header : :class:`fitsio.FITSHDR`
        Primary header of the catalog.

    """
    from importlib import resources
    from desiutil.depend import getdep, hasdep

    infer_constraints = args.constraintsfile is None

    def dep(key):
        return getdep(header, key) if hasdep(header, key) else None

    if args.templates is None:
        args.templates = _infer_templates(dep('FTEMPLATES_FILE'), args.templateversion, args.imf)

    # use the current version of these files for older catalogs, since the
    # names of their emission lines are updated on read; the exception is the
    # line list, which changed in version 4.0.0
    older = 'FITMODE' not in header
    for key, depname in (('emlinesfile', 'EMLINES_FILE'), ('constraintsfile', 'CONSTRAINTS_FILE'),
                         ('fphotofile', 'FPHOTO_FILE')):
        if getattr(args, key) is None:
            setattr(args, key, _infer_datafile(dep(depname), use_installed=older))

    default, older_default = [str(resources.files('fastspecfit').joinpath('data', basename)) for basename in
                              ('emline-constraints.yaml', 'emline-constraints-v3.yaml')]
    if older and infer_constraints and args.constraintsfile in (None, default):
        args.constraintsfile = older_default

    if args.cosmology is None and 'COSMO' in header:
        cosmology = header['COSMO'].strip()
        if cosmology != DEFAULT_COSMOLOGY:
            args.cosmology = cosmology
            if args.omega_m is None:
                args.omega_m = header['OMEGAM']
    if args.omega_m is None:
        args.omega_m = DEFAULT_OMEGA_M


def _infer_templates(filename, version=None, imf=None):
    """Full path to the templates listed in the header, optionally with a
    different version or IMF."""
    # e.g., ftemplates-chabrier-2.2.0.fits
    match = re.fullmatch(r'(.+?)-(.+)-([^-]+)\.fits', filename or '')
    if match is None:
        if filename is not None:
            _raise(f'Unable to locate the templates {filename}; use --templates.', FileNotFoundError)
        log.warning('The catalog does not list its templates; using the default ones.')
        match = re.fullmatch(r'(.+?)-(.+)-([^-]+)\.fits',
                             f'ftemplates-{Templates.DEFAULT_IMF}-{Templates.DEFAULT_TEMPLATEVERSION}.fits')
    prefix, header_imf, header_version = match.groups()
    imf, version = imf or header_imf, version or header_version
    filename = f'{prefix}-{imf}-{version}.fits'

    templates = os.path.join(os.path.expandvars(os.environ.get('FTEMPLATES_DIR', '')), version, filename)
    if 'FTEMPLATES_DIR' not in os.environ or not os.path.isfile(templates):
        _raise(f'Templates {filename} not found in $FTEMPLATES_DIR/{version}; use --templates.', FileNotFoundError)
    return templates


def _infer_datafile(filename, use_installed=False):
    """Find a parameter file from its full path in the header.

    A file which is part of fastspecfit is read from this installation if the
    original one no longer exists or if ``use_installed`` is ``True``.

    """
    from importlib import resources

    if filename is None:
        return None

    exists = os.path.isfile(filename)
    if use_installed or not exists:
        dirname, basename = os.path.split(filename)
        if basename == 'emlines-hii.ecsv': # merged into emlines.ecsv in version 4.0.0
            basename = 'emlines.ecsv'
        installed = resources.files('fastspecfit').joinpath('data', basename)
        if dirname.endswith(os.path.join('fastspecfit', 'data')) and installed.is_file():
            return str(installed)
    if not exists:
        _raise(f'File {filename}, which was used to generate this catalog, not found; '
               'use --emlinesfile, --constraintsfile, or --fphotofile.', FileNotFoundError)
    return filename


def _raise(errmsg, exception):
    log.critical(errmsg)
    raise exception(errmsg)


def add_fitting_options(parser):
    """Add all the options which affect the fitting results or the output.

    Parameters
    ----------
    parser : :class:`argparse.ArgumentParser`
        Parser to update.

    """
    add_model_options(parser)

    group = parser.add_argument_group('Monte Carlo')
    group.add_argument('--seed', type=int, default=1, help='Random seed for Monte Carlo reproducibility; ignored if --input-seeds is passed.')
    group.add_argument('--input-seeds', type=str, default=None, help='Comma-separated list of input random-number seeds corresponding to the (required) --targetids input.')
    group.add_argument('--nmonte', type=int, default=NMONTE_DEFAULT, help='Number of Monte Carlo realizations.')

    group = parser.add_argument_group('Fitting options')
    group.add_argument('--zmin', type=float, default=None, help='Override the default minimum redshift required for modeling.')
    group.add_argument('--vdisp-nominal', type=float, default=VDISP_NOMINAL, help='Nominal (default) velocity dispersion in km/s.')
    group.add_argument('--vdisp-bounds', type=float, default=VDISP_BOUNDS, nargs=2, metavar=('MIN', 'MAX'),
                       help='Minimum and maximum velocity dispersion in km/s, given as two space-separated values, e.g. --vdisp-bounds 50 500.')
    group.add_argument('--tauv-bounds', type=float, default=None, nargs=2, metavar=('MIN', 'MAX'),
                       help='Minimum and maximum V-band optical depth, given as two space-separated values, e.g. --tauv-bounds 0 2; '
                       'equal values fix tau(V), e.g. --tauv-bounds 0 0. If not set, use '
                       f'{TAUV_BOUNDS[0]:g} {TAUV_BOUNDS[1]:g}, or fix tau(V) at zero for quasars.')
    group.add_argument('--fit-dust-slope', action='store_true',
                       help=f'Fit for the power-law slope of the dust attenuation curve, which is otherwise fixed at {DUST_SLOPE} '
                       f'(or {QuasarContinuum.DUST_SLOPE} for quasars, which do not support this option).')
    group.add_argument('--dust-slope-bounds', type=float, default=None, nargs=2, metavar=('MIN', 'MAX'),
                       help='Minimum and maximum slope of the dust attenuation curve, given as two space-separated values; implies '
                       '--fit-dust-slope, except that equal values fix the slope, e.g. --dust-slope-bounds -1 -1. If not set, '
                       f'--fit-dust-slope uses {DUST_SLOPE_BOUNDS[0]} {DUST_SLOPE_BOUNDS[1]}.')
    group.add_argument('--vdisp-nbin', type=int, default=6, help='Number of grid points for the velocity dispersion chi2 scan.')
    group.add_argument('--no-broadlinefit', default=True, action='store_false', dest='broadlinefit',
                       help='Do not model broad Balmer and helium line-emission.')
    group.add_argument('--no-optional-lines', default=True, action='store_false', dest='optional_lines',
                       help='Do not fit the optional groups of emission lines in the constraints file, e.g., the [OIII] wings.')
    group.add_argument('--ignore-photometry', default=False, action='store_true', help='Ignore the broadband photometry during model fitting.')
    group.add_argument('--ignore-quasarnet', dest='use_quasarnet', default=True, action='store_false', help='Do not use QuasarNet to improve QSO redshifts.')
    group.add_argument('--constrain-age', action='store_true', help='Constrain the age of the SED.')
    group.add_argument('--no-smooth-continuum', action='store_true', help='Do not fit the smooth continuum.')
    group.add_argument('--smooth-knot-spacing', type=float, default=SMOOTH_KNOT_SPACING, help='Approximate knot spacing of the smooth-continuum spline in Angstroms.')
    group.add_argument('--uncertainty-floor', type=float, default=0.01, help='Minimum fractional uncertainty to add in quadrature to the formal inverse variance spectrum.')
    group.add_argument('--fluxcal-uncertainty', type=float, default=None,
                       help='Fractional uncertainty of the flux calibration at 3600 and 9800 Angstroms, modeled as a linear tilt '
                       'of the whole spectrum in the joint fit to the spectrum and photometry; zero for none. If not set, use '
                       f'{FLUXCAL_UNCERTAINTY}, or zero for stacked spectra.')

    group = parser.add_argument_group('Output')
    group.add_argument('--write-models', action='store_true', help='Write the best-fitting model spectra to a MODELS extension.')


def get_tauv_bounds(args, mode='fastspec'):
    """Bounds on tau(V); equal if it is fixed.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed options.
    mode : str or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode, which sets the default. Defaults to ``'fastspec'``.

    Returns
    -------
    :class:`tuple`

    """
    if args.tauv_bounds is not None:
        return tuple(args.tauv_bounds)
    if 'quasar' in get_mode(mode).components:
        return (QuasarContinuum.TAUV, QuasarContinuum.TAUV)
    return tuple(TAUV_BOUNDS)


def get_dust_slope_bounds(args, mode='fastspec'):
    """Bounds on the slope of the dust attenuation curve; equal if it is fixed.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed options.
    mode : str or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode, which sets the default. Defaults to ``'fastspec'``.

    Returns
    -------
    :class:`tuple`

    """
    if 'quasar' in get_mode(mode).components:
        slope = QuasarContinuum.DUST_SLOPE
        bounds = (slope, slope) if args.dust_slope_bounds is None else tuple(args.dust_slope_bounds)
        if args.dust_slope_bounds is None and args.fit_dust_slope or bounds[0] != bounds[1]:
            _raise('Fitting the slope of the dust attenuation curve of quasars is not supported.', ValueError)
        return bounds
    if args.dust_slope_bounds is not None:
        return tuple(args.dust_slope_bounds)
    return DUST_SLOPE_BOUNDS if args.fit_dust_slope else (DUST_SLOPE, DUST_SLOPE)


def check_fitting_options(args):
    """Raise an exception if any of the fitting options are invalid.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed options, including ``targetids``.

    """
    errmsg = None
    tauv_lo, tauv_hi = get_tauv_bounds(args)
    slope_lo, slope_hi = get_dust_slope_bounds(args)
    if tauv_lo < 0. or tauv_lo > tauv_hi:
        errmsg = f'tauv_bounds must be (lo, hi) with 0 <= lo <= hi; got {tuple(args.tauv_bounds)}'
    elif not slope_lo <= slope_hi <= 0.:
        errmsg = f'dust_slope_bounds must be (lo, hi) with lo <= hi <= 0; got {(slope_lo, slope_hi)}'
    elif args.smooth_knot_spacing <= 0.:
        errmsg = f'smooth_knot_spacing must be positive; got {args.smooth_knot_spacing}'
    elif args.fluxcal_uncertainty is not None and args.fluxcal_uncertainty < 0.:
        errmsg = f'fluxcal_uncertainty must not be negative; got {args.fluxcal_uncertainty}'
    elif args.input_seeds is not None and args.targetids is None:
        errmsg = 'input_seeds requires targetids.'

    if errmsg is not None:
        log.critical(errmsg)
        raise ValueError(errmsg)


def format_options(args, add_options):
    """Convert parsed options back to command-line arguments.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed options.
    add_options : callable
        Function which defines the options to convert, i.e.,
        :func:`add_fitting_options` or :func:`add_model_options`.

    Returns
    -------
    :class:`list` of :class:`str`
        Command-line arguments for all the options which do not have their
        default value.

    """
    parser = argparse.ArgumentParser(add_help=False)
    add_options(parser)

    options = []
    for action in parser._actions:
        name, value = action.option_strings[-1], getattr(args, action.dest)
        if action.nargs == 0: # flag
            if value != action.default:
                options.append(name)
        elif action.nargs is not None: # more than one value
            if value is not None and (action.default is None or tuple(value) != tuple(action.default)):
                options.extend([name, *map(str, value)])
        elif value != action.default:
            options.append(f'{name}={value}')
    return options
