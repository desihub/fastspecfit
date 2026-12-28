"""
fastspecfit.test.test_modes
===========================

Tests for the registry of fitting modes.

"""
import numpy as np
import pytest


def test_get_mode():
    """Modes can be looked up by name and are returned unchanged."""
    from fastspecfit.modes import FITMODES, get_mode
    for name, mode in FITMODES.items():
        assert mode.name == name
        assert get_mode(name) is mode
        assert get_mode(mode) is mode
    with pytest.raises(ValueError, match='Unknown fitting mode'):
        get_mode('notamode')


def test_drivers():
    """The driver and QA functions of every mode can be imported."""
    from fastspecfit.modes import FITMODES
    for mode in FITMODES.values():
        assert callable(mode.get_driver())
        assert callable(mode.get_qa())
        assert mode.get_driver().__name__ == mode.name


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
@pytest.mark.parametrize('name', ['fastspec', 'fastphot', 'stackfit'])
def test_read_fitmode(name, request, tmp_path):
    """The mode is recorded in the header, or else inferred from the contents."""
    import fitsio
    from shutil import copyfile
    from fastspecfit.io import read_fitmode

    outfile = request.getfixturevalue(f'{name}_output')
    assert fitsio.read_header(outfile)['FITMODE'] == name
    assert read_fitmode(outfile).name == name

    # catalogs generated before FITMODE was introduced
    oldfile = str(tmp_path / 'old.fits')
    copyfile(outfile, oldfile)
    with fitsio.FITS(oldfile, 'rw') as F:
        F[0].delete_key('FITMODE')
    assert 'FITMODE' not in fitsio.read_header(oldfile)
    assert read_fitmode(oldfile).name == name


def test_mpi_mode_option(tmp_path):
    """mpi-fastspecfit --fastphot is an alias for --mode fastphot."""
    import runpy, sys
    from importlib.resources import files
    from unittest import mock

    script = files('fastspecfit').joinpath('../../bin/mpi-fastspecfit').resolve()
    if not script.is_file():
        pytest.skip('requires a source checkout')
    main = runpy.run_path(str(script))['main']

    for options, expected in ((['--fastphot'], 'fastphot'), (['--mode', 'fastphot'], 'fastphot'),
                              (['--mode', 'fastspec'], 'fastspec'), ([], 'fastspec')):
        argv = ['mpi-fastspecfit', '--nompi', '--merge', '--outdir-data', str(tmp_path)] + options
        with mock.patch.object(sys, 'argv', argv), \
             mock.patch('fastspecfit.mpi.merge_fastspecfit') as merge:
            main()
        assert merge.call_args.kwargs['mode'] == expected

    # stackfit is not supported in production
    argv = ['mpi-fastspecfit', '--nompi', '--mode', 'stackfit']
    with mock.patch.object(sys, 'argv', argv), pytest.raises(SystemExit):
        main()


def test_component_columns():
    """SPECPHOT only has the stellar columns if the mode fits stars."""
    from dataclasses import replace
    from types import SimpleNamespace
    from fastspecfit.io import get_output_dtype
    from fastspecfit.modes import get_mode

    phot = SimpleNamespace(bands=['r'], synth_bands=['r'], absmag_bands=['sdss_r'], band_shift=[0.1])

    def columns(mode):
        return get_output_dtype('loa', phot, None, 5, specphot=True, mode=mode)[0].names

    mode = get_mode('fastspec')
    stars, nostars = columns(mode), columns(replace(mode, components=()))
    assert set(nostars) < set(stars)
    missing = set(stars) - set(nostars)
    assert {'COEFF', 'VDISP', 'TAUV', 'LOGMSTAR', 'DN4000'} <= missing
    assert not any(col.startswith(('CHI2', 'NDATA', 'NFREE', 'ABSMAG', 'LOGL_')) for col in missing)


def test_min_sigma():
    """The minimum uncertainties are of parameters of known components."""
    from types import SimpleNamespace
    from fastspecfit.io import get_output_dtype
    from fastspecfit.modes import FITMODES, MIN_SIGMA

    phot = SimpleNamespace(bands=['r'], synth_bands=['r'], absmag_bands=['sdss_r'], band_shift=[0.1])
    for component, min_sigma in MIN_SIGMA.items():
        modes = [mode for mode in FITMODES.values() if component in mode.components]
        assert modes, component
        for mode in modes:
            columns = get_output_dtype('loa', phot, None, 5, specphot=True, mode=mode)[0].names
            for column, sigma in min_sigma.items():
                assert sigma > 0.
                assert {column, f'{column}_IVAR'} <= set(columns), column


def test_ivar_units():
    """The units of every inverse variance are those of the measurement ** -2."""
    import astropy.units as u
    from types import SimpleNamespace
    from fastspecfit.emlines import EmlineConstraints
    from fastspecfit.io import get_output_dtype
    from fastspecfit.linetable import LineTable

    phot = SimpleNamespace(bands=['r'], synth_bands=['r'], absmag_bands=['sdss_r'], band_shift=[0.1])
    constraints = EmlineConstraints()
    linetable = constraints.select_lines(LineTable().table)
    ncheck = 0
    for specphot in (True, False):
        dtype, units, _ = get_output_dtype('loa', phot, linetable, 5, specphot=specphot,
                                           constraints=constraints, nsmoothknots=[3, 3, 3])
        for name in dtype.names:
            if 'IVAR' in name:
                ivar, unit = [u.Unit(units.get(col, '')) for col in (name, name.replace('_IVAR', ''))]
                assert np.isclose((ivar * unit**2).to(u.dimensionless_unscaled), 1., rtol=1e-6), name
                ncheck += 1
    assert ncheck > 100


def test_companions():
    """The file of each FASTSPEC column depends on the type of measurement."""
    from fastspecfit.modes import get_mode

    assert get_mode('fastphot').companions == ()
    mode = get_mode('fastspec')
    assert mode.companions == ('lines', 'extra')
    for line in ('OIII_5007', 'HALPHA_BROAD'):
        for name in ('AMP', 'FLUX', 'EW', 'SIGMA', 'VSHIFT'):
            assert mode.get_companion(f'{line}_{name}') == 'lines'
            assert mode.get_companion(f'{line}_{name}_IVAR') == 'lines'
        for name in ('BOXFLUX', 'BOXFLUX_IVAR', 'CONT', 'CHI2', 'NPIX'):
            assert mode.get_companion(f'{line}_{name}') == 'extra'
    for name in ('APERCORR', 'SMOOTHKNOTS_B', 'OII_DOUBLET_RATIO'):
        assert mode.get_companion(name) == 'extra'
