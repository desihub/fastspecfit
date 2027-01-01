"""
fastspecfit.test.test_options
=============================

Tests for the shared command-line options.

"""
import argparse
import pytest

from fastspecfit.templates import Templates

# a non-default value for every option which affects the fitting results
NONDEFAULT = {
    'templates': 'templates.fits', 'templateversion': '9.9.9', 'imf': 'salpeter',
    'emlinesfile': 'emlines.ecsv', 'constraintsfile': 'constraints.yaml',
    'cosmology': 'flatLCDM', 'omega_m': 0.25, 'mapdir': 'maps',
    'fphotodir': 'phot', 'fphotofile': 'phot.yaml',
    'seed': 0, 'nmonte': 0,
    'zmin': 0.1, 'vdisp_nominal': 200., 'vdisp_bounds': [0., 300.],
    'tauv_bounds': [0., 0.], 'fit_dust_slope': True, 'dust_slope_bounds': [-1., -0.5], 'vdisp_nbin': 8, 'broadlinefit': False,
    'optional_lines': False,
    'ignore_photometry': True, 'use_quasarnet': False, 'constrain_age': True,
    'no_smooth_continuum': True, 'smooth_knot_spacing': 300.,
    'uncertainty_floor': 0., 'fluxcal_uncertainty': 0.03, 'write_models': True,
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
    {'dust_slope_bounds': [-0.4, -1.3]}, {'dust_slope_bounds': [-1., 0.5]},
    {'smooth_knot_spacing': 0.}, {'fluxcal_uncertainty': -0.1}])
def test_check_fitting_options(kwargs):
    from fastspecfit.options import check_fitting_options
    args = _get_args()
    check_fitting_options(args)
    for key, val in kwargs.items():
        setattr(args, key, val)
    with pytest.raises(ValueError):
        check_fitting_options(args)


@pytest.mark.parametrize('option', ['--input-seeds', '--input-redshifts'])
def test_inputs_require_targetids(option):
    from fastspecfit.fastspecfit import parse
    with pytest.raises(ValueError, match='requires targetids'):
        parse(['redrock.fits', '-o=out.fits', f'{option}=1,2'])


def test_dust_slope_bounds():
    """The slope is fixed by default, and either option frees it."""
    from fastspecfit.options import get_dust_slope_bounds
    assert get_dust_slope_bounds(_get_args()) == (-0.7, -0.7)
    assert get_dust_slope_bounds(_get_args(fit_dust_slope=True)) == (-1.3, -0.4)
    assert get_dust_slope_bounds(_get_args(dust_slope_bounds=[-1., -1.])) == (-1., -1.)


def _infer(header, **kwargs):
    """Infer the options from a header; by default none are specified."""
    from fastspecfit.options import infer_model_options
    names = ('templates', 'templateversion', 'imf', 'emlinesfile', 'constraintsfile',
             'fphotofile', 'cosmology', 'omega_m')
    args = argparse.Namespace(**{**dict.fromkeys(names), **kwargs})
    infer_model_options(args, header)
    return args


def _header(**kwargs):
    from desiutil.depend import setdep
    header = {'FITMODE': 'fastspec'}
    for key, val in kwargs.items():
        if key.endswith('_FILE'):
            setdep(header, key, val)
        else:
            header[key] = val
    return header


@pytest.fixture
def fake_templates(tmp_path, monkeypatch):
    default = Templates.DEFAULT_TEMPLATEVERSION
    for version, imf in ((default, 'chabrier'), ('9.9.9', 'chabrier'), ('9.9.9', 'salpeter')):
        (tmp_path / version).mkdir(exist_ok=True)
        (tmp_path / version / f'ftemplates-{imf}-{version}.fits').touch()
    monkeypatch.setenv('FTEMPLATES_DIR', str(tmp_path))
    return tmp_path


def test_infer_templates(fake_templates, monkeypatch):
    """Command-line options, then the header, then the defaults."""
    header = _header(FTEMPLATES_FILE='ftemplates-salpeter-9.9.9.fits')
    assert _infer(header).templates == str(fake_templates / '9.9.9/ftemplates-salpeter-9.9.9.fits')
    assert _infer(header, imf='chabrier').templates.endswith('9.9.9/ftemplates-chabrier-9.9.9.fits')
    assert _infer(header, templates='mine.fits').templates == 'mine.fits'
    assert _infer(_header()).templates.endswith(f'ftemplates-chabrier-{Templates.DEFAULT_TEMPLATEVERSION}.fits')

    # never silently use different templates
    with pytest.raises(FileNotFoundError, match='--templates'):
        _infer(header, templateversion=Templates.DEFAULT_TEMPLATEVERSION) # no salpeter
    with pytest.raises(FileNotFoundError, match='--templates'):
        _infer(_header(FTEMPLATES_FILE='custom.fits'))
    monkeypatch.delenv('FTEMPLATES_DIR')
    with pytest.raises(FileNotFoundError, match='--templates'):
        _infer(header)


def test_infer_datafiles(tmp_path):
    """Custom files are read from their original location, and those which are
    part of fastspecfit from this installation if they are missing or old."""
    from importlib import resources
    installed = str(resources.files('fastspecfit').joinpath('data/emlines.ecsv'))
    custom = tmp_path / 'emlines.ecsv'
    custom.touch()
    assert _infer(_header(EMLINES_FILE=str(custom)), templates='x').emlinesfile == str(custom)
    assert _infer(_header(EMLINES_FILE=str(custom)), templates='x', emlinesfile='y').emlinesfile == 'y'
    assert _infer(_header(), templates='x').emlinesfile is None

    with pytest.raises(FileNotFoundError, match='--emlinesfile'):
        _infer(_header(EMLINES_FILE=str(tmp_path / 'missing.ecsv')), templates='x')

    original = tmp_path / 'fastspecfit' / 'data' / 'emlines.ecsv'
    header = _header(EMLINES_FILE=str(original))
    assert _infer(header, templates='x').emlinesfile == installed
    original.parent.mkdir(parents=True)
    original.touch()
    assert _infer(header, templates='x').emlinesfile == str(original)
    del header['FITMODE'] # before version 4.0.0
    assert _infer(header, templates='x').emlinesfile == installed

    # which had a different line list
    constraints = str(original.with_name('emline-constraints.yaml'))
    for kwargs in ({}, {'CONSTRAINTS_FILE': constraints}):
        header = _header(**kwargs)
        del header['FITMODE']
        assert _infer(header, templates='x').constraintsfile == installed.replace(
            'emlines.ecsv', 'emline-constraints-v3.yaml')
        assert _infer(header, templates='x', constraintsfile='y').constraintsfile == 'y'

    # the HII-region line table was merged into the default one
    header = _header(EMLINES_FILE=str(original.with_name('emlines-hii.ecsv')))
    assert _infer(header, templates='x').emlinesfile == installed


def test_infer_cosmology():
    args = _infer(_header(COSMO='DESI'), templates='x')
    assert (args.cosmology, args.omega_m) == (None, 0.3)
    header = _header(COSMO='flatLCDM', OMEGAM=0.25)
    args = _infer(header, templates='x')
    assert (args.cosmology, args.omega_m) == ('flatLCDM', 0.25)
    assert _infer(header, templates='x', omega_m=0.4).omega_m == 0.4
    args = _infer(_header(), templates='x', cosmology='flatLCDM')
    assert (args.cosmology, args.omega_m) == ('flatLCDM', 0.3)
