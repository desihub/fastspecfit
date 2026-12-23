"""
fastspecfit.test.test_options
=============================

Tests for the shared command-line options.

"""
import argparse
import pytest

# a non-default value for every option which affects the fitting results
NONDEFAULT = {
    'templates': 'templates.fits', 'templateversion': '9.9.9', 'imf': 'salpeter',
    'emlinesfile': 'emlines.ecsv', 'constraintsfile': 'constraints.yaml',
    'cosmology': 'flatLCDM', 'omega_m': 0.25, 'mapdir': 'maps',
    'fphotodir': 'phot', 'fphotofile': 'phot.yaml',
    'seed': 0, 'input_seeds': '3,4', 'nmonte': 0,
    'zmin': 0.1, 'vdisp_nominal': 200., 'vdisp_bounds': [0., 300.],
    'tauv_bounds': [0., 0.], 'vdisp_nbin': 8, 'broadlinefit': False,
    'ignore_photometry': True, 'use_quasarnet': False, 'constrain_age': True,
    'no_smooth_continuum': True, 'smooth_knot_spacing': 300.,
    'uncertainty_floor': 0., 'minsnr_balmer_broad': 0., 'write_models': True,
}


def _get_args(**kwargs):
    """Mimic the arguments of mpi-fastspecfit."""
    from fastspecfit.options import add_fitting_options
    parser = argparse.ArgumentParser()
    add_fitting_options(parser)
    args = parser.parse_args([])
    assert set(vars(args)) == set(NONDEFAULT) # update NONDEFAULT with any new option
    defaults = dict(makeqa=False, mp=1, targetids='1,2', verbose=False,
                    ntargets=None, firsttarget=None)
    for key, val in {**defaults, **kwargs}.items():
        setattr(args, key, val)
    return args


def test_forward_fitting_options():
    """mpi-fastspecfit forwards every fitting option, including zeros."""
    from fastspecfit.fastspecfit import parse
    from fastspecfit.mpi import build_cmdargs

    _, cmdargs, _ = build_cmdargs(_get_args(), 'redrock.fits', 'out.fits')
    assert cmdargs == 'redrock.fits -o=out.fits --mp=1 --targetids=1,2' # all defaults
    default = parse(cmdargs.split())

    _, cmdargs, _ = build_cmdargs(_get_args(**NONDEFAULT), 'redrock.fits', 'out.fits')
    args = parse(cmdargs.split())
    for key, val in NONDEFAULT.items():
        assert getattr(args, key) == val != getattr(default, key), key


def test_forward_model_options():
    """mpi-fastspecfit --makeqa forwards the model options to fastqa."""
    from fastspecfit.mpi import build_cmdargs
    from fastspecfit.options import add_model_options
    from fastspecfit.qa import parse

    _, cmdargs, _ = build_cmdargs(_get_args(makeqa=True, **NONDEFAULT), 'qadir', 'fastspec.fits')
    args = parse(cmdargs.split())

    parser = argparse.ArgumentParser()
    add_model_options(parser)
    for key in vars(parser.parse_args([])):
        assert getattr(args, key) == NONDEFAULT[key], key


@pytest.mark.parametrize('kwargs', [
    {'tauv_bounds': [1., 0.]}, {'tauv_bounds': [-1., 0.]},
    {'smooth_knot_spacing': 0.}, {'input_seeds': '1,2', 'targetids': None}])
def test_check_fitting_options(kwargs):
    from fastspecfit.options import check_fitting_options
    args = _get_args()
    check_fitting_options(args)
    for key, val in kwargs.items():
        setattr(args, key, val)
    with pytest.raises(ValueError):
        check_fitting_options(args)
