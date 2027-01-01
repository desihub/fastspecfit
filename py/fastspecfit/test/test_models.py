"""
fastspecfit.test.test_models
============================

Tests of models.build_models, which rebuilds the model spectra from a catalog.

"""
import numpy as np
import pytest
from dataclasses import replace

pytestmark = pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")


def _read(filename, **kwargs):
    from fastspecfit.io import read_fastspecfit
    return read_fastspecfit(filename, **kwargs)


@pytest.fixture(scope='module')
def coadd(filenames):
    from desispec.io import read_spectra
    return read_spectra(str(filenames['redrockfile']).replace('redrock-', 'coadd-'))


def _unmasked(wave, coadd, targetid):
    """True for wavelengths which are not masked in any camera."""
    row = np.flatnonzero(coadd.fibermap['TARGETID'] == targetid)[0]
    good = np.ones(len(wave), bool)
    for cam in coadd.bands:
        mask = (coadd.mask[cam][row] != 0) | (coadd.ivar[cam][row] == 0.)
        mask[:3] = mask[-3:] = True
        for badwave in coadd.wave[cam][mask]:
            good[np.abs(wave - badwave) < 0.5] = False
    return good


@pytest.mark.parametrize('output', ['fastspec_output', 'fastspec_smooth_output', 'fastspec_nondefault_output',
                                    'fastspec_fixedtauv_output', 'fastqso_output'])
def test_reproduce_models(output, request, coadd, templates):
    """With the resolution matrix, the models match the MODELS extension."""
    from fastspecfit.models import build_models

    cat = _read(request.getfixturevalue(output), read_models=True)
    result = build_models(cat, coadd=coadd, templates=templates)
    stellar, smooth, lines = cat.models[0]
    good = _unmasked(result.wave, coadd, cat.meta['TARGETID'][0])

    assert np.allclose(result.wave, cat.models_wave)
    assert np.any(smooth != 0.) and np.any(lines != 0.)
    assert np.allclose(result.continuum[good], stellar[good], atol=1e-4)
    assert np.allclose(result.smooth[good], smooth[good], atol=1e-5)
    # the line parameters are rounded in the catalog (see io.get_output_dtype), which
    # matters the most for the sides of a strong, narrow line
    assert np.allclose(result.lines[good], lines[good], atol=5e-4*np.max(lines))


def test_reproduce_stack_models(filenames, templates, tmp_path):
    """Stacked spectra have one camera and different flux units."""
    import fitsio
    from fastspecfit.fastspecfit import stackfit
    from fastspecfit.models import build_models

    outfile = str(tmp_path / 'stackfit.fits')
    stackfile = str(filenames['stackfile'])
    stackfit(args=[stackfile, '-o', outfile, '--templates', templates, '--nmonte', '0', '--write-models'])

    cat = _read(outfile, read_models=True)
    wave, res = fitsio.read(stackfile, 'WAVE'), fitsio.read(stackfile, 'RES')
    result = build_models(cat, coadd={'brz': (wave, res[0])}, templates=templates)
    good = np.interp(result.wave, wave, fitsio.read(stackfile, 'IVAR')[0] > 0.) == 1.
    good[:4] = good[-4:] = False # always masked
    for flux, model in zip((result.continuum, result.smooth, result.lines), cat.models[0]):
        assert np.allclose(flux[good], model[good], atol=1e-5)


def test_full_resolution(fastspec_output, templates):
    """Without the resolution matrix, the lines have the measured fluxes and
    the wavelengths are arbitrary."""
    from fastspecfit.models import build_models

    cat = _read(fastspec_output, read_models=True)
    result = build_models(cat, templates=templates)
    assert np.isclose(result.wave[0], 3600.) and np.isclose(result.wave[-1], 9824.)
    assert np.allclose(result.total, result.continuum + result.smooth + result.lines)

    linewave = 5008.24 * (1. + cat.meta['Z'][0])
    I = np.abs(result.wave - linewave) < 20.
    flux = np.sum(result.lines[I]) * np.median(np.diff(result.wave))
    total = cat.fastfit['OIII_5007_FLUX'][0] + cat.fastfit['OIII_5007_WING_FLUX'][0]
    assert np.isclose(flux, total, rtol=0.01)

    # the smooth continuum matches the fit all the way to the ends of the
    # spectrum, even if the first knot is not there, and is zero beyond them
    wave = np.arange(3000., 11000., 0.8)
    result = build_models(cat, wave=wave, templates=templates)
    assert np.array_equal(result.wave, wave)
    assert np.all(np.isfinite(result.total)) and np.all(result.continuum > 0.)
    assert np.all(result.smooth[(wave < 3600.) | (wave > 9824.)] == 0.)
    assert cat.fastfit['SMOOTHKNOTS_B'][0][0] > 3700.
    smooth = np.interp(wave, cat.models_wave, cat.models[0, 1])
    for lo, hi in ((3601., 5755.), (5805., 7515.), (7625., 9820.)): # no camera overlaps
        I = (wave > lo) & (wave < hi)
        assert np.allclose(result.smooth[I], smooth[I], atol=1e-3)


def test_fastphot_models(fastphot_output, templates, coadd):
    """Photometry-only fits just have a stellar continuum."""
    from fastspecfit.models import build_models

    cat = _read(fastphot_output)
    result = build_models(cat, templates=templates)
    assert np.all(result.continuum > 0.)
    assert np.all(result.smooth == 0.) and np.all(result.lines == 0.)
    with pytest.raises(ValueError, match='does not fit spectra'):
        build_models(cat, coadd=coadd, templates=templates)


def test_old_catalogs(fastspec_output):
    """The models of catalogs from before 4.0.0 are read, not rebuilt."""
    from fastspecfit.models import build_models

    cat = _read(fastspec_output, read_models=True)
    header = {key: cat.header[key] for key in ('SPECPROD', 'COADDTYP')}
    old = replace(cat, header=header)
    result = build_models(old)
    assert np.array_equal(result.wave, cat.models_wave)
    for flux, model in zip((result.continuum, result.smooth, result.lines), cat.models[0]):
        assert np.array_equal(flux, model)

    with pytest.raises(ValueError, match='cannot be rebuilt'):
        build_models(old, wave=np.arange(4000., 5000.))
    with pytest.raises(ValueError, match='read_models=True'): # e.g., a merged catalog
        build_models(replace(old, models=None))


def test_continuum_components(fastspec_output, templates, monkeypatch):
    """A fitting mode can have any number of continuum components."""
    from fastspecfit import models

    cat = _read(fastspec_output)
    stellar = models.build_models(cat, templates=templates)
    assert list(stellar.components) == ['stellar']

    # different wavelengths than the stellar templates
    monkeypatch.setitem(models.CONTINUUM_MODELS, 'constant', lambda specphot, redshift, tools, fluxnorm:
                        (np.linspace(1000., 2e4, 100), np.full(100, 2.)))
    cat.mode = replace(cat.mode, components=('stellar', 'constant'))
    result = models.build_models(cat, templates=templates)
    assert list(result.components) == ['stellar', 'constant']
    assert np.allclose(result.continuum, stellar.continuum + 2.)
    assert np.allclose(result.total, stellar.total + 2.)

    for components in ((), ('stellar', 'unknown')):
        cat.mode = replace(cat.mode, components=components)
        with pytest.raises(ValueError, match='not supported'):
            models.build_models(cat, templates=templates)


def test_invalid_input(fastspec_output, templates, coadd):
    from fastspecfit.models import build_models

    cat = _read(fastspec_output)
    cat.meta['TARGETID'] += 1
    with pytest.raises(ValueError, match='Expected one spectrum'):
        build_models(cat, coadd=coadd, templates=templates)

    cat.fastfit.remove_column('SMOOTHCOEFF_B')
    cat.fastfit.remove_column('SMOOTHKNOTS_B')
    with pytest.raises(ValueError, match='SMOOTHKNOTS'):
        build_models(cat, templates=templates)
