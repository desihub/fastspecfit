"""
fastspecfit.options
===================

Command-line options shared by ``fastspec``, ``fastphot``, ``stackfit``,
``fastqa``, and ``mpi-fastspecfit``.

An option which is defined here is automatically forwarded by
``mpi-fastspecfit``; see :func:`format_options`.

"""
import argparse

from fastspecfit.cosmo import COSMOLOGY_MODELS
from fastspecfit.logger import log
from fastspecfit.templates import Templates, VDISP_NOMINAL, VDISP_BOUNDS, TAUV_BOUNDS
from fastspecfit.util import NMONTE_DEFAULT, SMOOTH_KNOT_SPACING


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
    group.add_argument('--emlinesfile', type=str, default=None, help='Emission line parameter file.')
    group.add_argument('--constraintsfile', type=str, default=None, help='Emission-line kinematic constraint YAML file.')
    group.add_argument('--cosmology', type=str, default=None, choices=COSMOLOGY_MODELS,
                       help='Use an alternate cosmology model instead of the tabulated DESI fiducial cosmology.')
    group.add_argument('--omega-m', type=float, default=0.3,
                       help='Matter density parameter; only used with --cosmology flatLCDM (h is fixed at 1).')
    group.add_argument('--mapdir', type=str, default=None, help='Optional directory name for the dust maps.')
    group.add_argument('--fphotodir', type=str, default=None, help='Top-level location of the source photometry.')
    group.add_argument('--fphotofile', type=str, default=None, help='Photometric information file.')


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
    group.add_argument('--tauv-bounds', type=float, default=TAUV_BOUNDS, nargs=2, metavar=('MIN', 'MAX'),
                       help='Minimum and maximum V-band optical depth, given as two space-separated values, e.g. --tauv-bounds 0 2; '
                       'equal values fix tau(V), e.g. --tauv-bounds 0 0.')
    group.add_argument('--vdisp-nbin', type=int, default=6, help='Number of grid points for the velocity dispersion chi2 scan.')
    group.add_argument('--no-broadlinefit', default=True, action='store_false', dest='broadlinefit',
                       help='Do not model broad Balmer and helium line-emission.')
    group.add_argument('--ignore-photometry', default=False, action='store_true', help='Ignore the broadband photometry during model fitting.')
    group.add_argument('--ignore-quasarnet', dest='use_quasarnet', default=True, action='store_false', help='Do not use QuasarNet to improve QSO redshifts.')
    group.add_argument('--constrain-age', action='store_true', help='Constrain the age of the SED.')
    group.add_argument('--no-smooth-continuum', action='store_true', help='Do not fit the smooth continuum.')
    group.add_argument('--smooth-knot-spacing', type=float, default=SMOOTH_KNOT_SPACING, help='Approximate knot spacing of the smooth-continuum spline in Angstroms.')
    group.add_argument('--uncertainty-floor', type=float, default=0.01, help='Minimum fractional uncertainty to add in quadrature to the formal inverse variance spectrum.')
    group.add_argument('--minsnr-balmer-broad', type=float, default=2.5, help='Minimum broad Balmer S/N to force broad+narrow-line model.')

    group = parser.add_argument_group('Output')
    group.add_argument('--write-models', action='store_true', help='Write the best-fitting model spectra to a MODELS extension.')


def check_fitting_options(args):
    """Raise an exception if any of the fitting options are invalid.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed options, including ``targetids``.

    """
    errmsg = None
    tauv_lo, tauv_hi = args.tauv_bounds
    if tauv_lo < 0. or tauv_lo > tauv_hi:
        errmsg = f'tauv_bounds must be (lo, hi) with 0 <= lo <= hi; got {tuple(args.tauv_bounds)}'
    elif args.smooth_knot_spacing <= 0.:
        errmsg = f'smooth_knot_spacing must be positive; got {args.smooth_knot_spacing}'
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
            if tuple(value) != tuple(action.default):
                options.extend([name, *map(str, value)])
        elif value != action.default:
            options.append(f'{name}={value}')
    return options
