"""
fastspecfit.test.test_stacking
==============================
Unit tests for stacking.py, using synthetic spectra.

"""
import numpy as np
import pytest
from astropy.table import Table

from fastspecfit.stacking import (MeanCoadd, StackSpectrum, prepare_spectra,
                                  stack_spectra, write_stacks)
from fastspecfit.util import C_LIGHT

LINEWAVE, LINEFLUX, LINESIGMA = 5008.24, 100., 100. # [A, flux, km/s]
STACKWAVE = np.arange(4920., 5100., 0.8)


def gaussian_resolution(npix, sigma, ndiag=11):
    """Gaussian resolution matrix with width ``sigma`` in pixels."""
    kernel = np.exp(-0.5 * ((np.arange(ndiag) - ndiag // 2) / sigma)**2)
    return np.tile(kernel[:, np.newaxis] / np.sum(kernel), (1, npix))


def make_spectra(nobj=20, zrange=(0.4, 0.45), noise=0., lineflux=LINEFLUX, continuum=0., seed=1):
    """Rest-frame spectra of one emission line observed at different redshifts
    with different resolutions and (wavelength-dependent) noise."""
    rng = np.random.default_rng(seed)
    spectra = []
    for z in rng.uniform(*zrange, nobj):
        wave = np.arange(4900. * (1. + z), 5120. * (1. + z), 0.8) / (1. + z)
        res_sigma = rng.uniform(0.55, 0.85) # observed frame [A]
        sigma = np.hypot(LINESIGMA / C_LIGHT * LINEWAVE, res_sigma / (1. + z))
        flux = continuum + lineflux / np.sqrt(2. * np.pi) / sigma * \
            np.exp(-0.5 * ((wave - LINEWAVE) / sigma)**2)
        ivar = rng.uniform(0.5, 2.) * (1. + 0.5 * np.sin(wave / 7.))
        if noise > 0.:
            ivar /= noise**2
            flux += rng.normal(size=len(wave)) / np.sqrt(ivar)
        spectra.append(StackSpectrum(wave, flux, ivar, gaussian_resolution(len(wave), res_sigma / 0.8)))
    return spectra


def fit_line(stack):
    """Fit the line using the stacked resolution matrix; return its integrated
    flux and intrinsic width."""
    from scipy.optimize import least_squares
    from fastspecfit.emline_fit.model import emline_model
    from fastspecfit.resolution import Resolution, SIGMA0_ANGSTROM

    res = Resolution(stack['res'])

    def residuals(params):
        model = emline_model(np.array([LINEWAVE]), np.array([params[0], 0., params[1]]),
                             np.log(stack['wave']), 0., SIGMA0_ANGSTROM)
        return res.dot_deconv(model) - stack['flux']

    amp, sigma = least_squares(residuals, [20., 130.], bounds=([0., 10.], [1e4, 1e3])).x
    return amp * np.sqrt(2. * np.pi) * sigma / C_LIGHT * LINEWAVE, sigma


class TestMeanCoadd:

    @pytest.mark.parametrize('weighting', ['ivar', 'uniform'])
    @pytest.mark.parametrize('zrange', [(0.05, 0.1), (0.4, 0.45), (0.8, 1.2)])
    def test_line_recovery(self, weighting, zrange):
        """The stacked resolution matrix gives the intrinsic flux and width."""
        stack = stack_spectra(make_spectra(zrange=zrange), STACKWAVE, weighting=weighting)
        flux, sigma = fit_line(stack)
        assert np.isclose(flux, LINEFLUX, rtol=0.01)
        assert np.isclose(sigma, LINESIGMA, rtol=0.03)

    @pytest.mark.parametrize('weighting', ['ivar', 'uniform'])
    def test_formal_uncertainties(self, weighting):
        """The scatter of wide-bin averages matches the formal uncertainties."""
        pulls = []
        for seed in range(200):
            stack = stack_spectra(make_spectra(nobj=5, noise=1., lineflux=0., seed=seed),
                                  STACKWAVE, weighting=weighting)
            for indx in np.array_split(np.arange(len(STACKWAVE)), 4):
                ivar = stack['ivar'][indx]
                pulls.append(np.sum(ivar * stack['flux'][indx]) / np.sqrt(np.sum(ivar)))
        assert np.isclose(np.std(pulls), 1., atol=0.1)

    def test_masked_pixels(self):
        """Masked pixels do not affect the stack, even with bad fluxes."""
        spectra = make_spectra(nobj=3, lineflux=0., continuum=1.)
        for spec in spectra:
            spec.flux[100:110] = 1e5
            spec.ivar[100:110] = 0.
        stack = stack_spectra(spectra, STACKWAVE)
        assert np.allclose(stack['flux'][stack['ivar'] > 0.], 1.)

    def test_no_coverage(self):
        """Pixels with no data have zero flux and ivar, not NaN."""
        stackwave = np.arange(4800., 5100., 0.8)
        stack = stack_spectra(make_spectra(), stackwave, nboot=10)
        for key in ('flux', 'ivar', 'res'):
            assert np.all(np.isfinite(stack[key]))
        assert np.all(stack['ivar'][stackwave < 4890.] == 0.)
        assert np.all(stack['ivar'][stackwave > 4910.] > 0.)

    def test_unrecognized_weighting_raises(self):
        with pytest.raises(ValueError, match='weighting'):
            MeanCoadd(make_spectra(nobj=1), STACKWAVE, weighting='median')


class TestStackSpectra:

    def test_object_weights(self):
        spectra = make_spectra(nobj=1, lineflux=0., continuum=1.) + \
            make_spectra(nobj=1, lineflux=0., continuum=4.)
        stack = stack_spectra(spectra, STACKWAVE, weights=[2., 1.], weighting='uniform')
        assert np.allclose(stack['flux'], 2.)

    def test_normalize(self):
        """Objects are normalized, and rejected if they cannot be."""
        spectra = make_spectra(nobj=1, lineflux=0., continuum=1.) + \
            make_spectra(nobj=1, lineflux=0., continuum=4.) + \
            make_spectra(nobj=1, lineflux=0., continuum=-1.)
        stack = stack_spectra(spectra, STACKWAVE, weights=[1., 2., 3.], normwave=(5040., 5080.))
        assert stack['nobj'] == 2
        assert np.allclose(stack['flux'], 1.)

    def test_all_rejected_raises(self):
        with pytest.raises(ValueError, match='No spectra'):
            stack_spectra(make_spectra(nobj=2), STACKWAVE, normwave=(6000., 6100.))

    def test_bootstrap(self):
        """The bootstrap uncertainties include the object-to-object scatter."""
        nobj, scatter = 100, 0.3
        rng = np.random.default_rng(1)
        spectra = [spec._replace(flux=spec.flux + scatter * rng.normal())
                   for spec in make_spectra(nobj=nobj, noise=0.01, lineflux=0., continuum=1.)]
        formal = stack_spectra(spectra, STACKWAVE, weighting='uniform')
        boot = stack_spectra(spectra, STACKWAVE, weighting='uniform', nboot=300)
        assert np.array_equal(formal['flux'], boot['flux'])
        assert np.isclose(np.median(boot['ivar'])**-0.5, scatter / np.sqrt(nobj), rtol=0.2)
        assert np.median(formal['ivar'])**-0.5 < 0.1 * scatter / np.sqrt(nobj)

    def test_default_wavelengths(self):
        spectra = make_spectra()
        stack = stack_spectra(spectra)
        assert np.allclose(np.diff(stack['wave']), 0.8)
        assert stack['wave'][0] == min(spec.wave[0] for spec in spectra)

    def test_alternative_coadder(self):
        """A different coaddition class can be used, including its arguments."""
        class FirstObject(object):
            def __init__(self, spectra, stackwave, scale=1.):
                self.C = MeanCoadd(spectra[:1], stackwave)
                self.scale = scale

            def coadd(self, weights, resolution=True):
                flux, ivar, res = self.C.coadd(weights[:1], resolution=resolution)
                return self.scale * flux, ivar / self.scale**2, res

        spectra = make_spectra()
        expect = stack_spectra(spectra[:1], STACKWAVE)
        stack = stack_spectra(spectra, STACKWAVE, coadder=FirstObject, scale=2.)
        assert np.allclose(stack['flux'], 2. * expect['flux'])


class TestPrepareSpectra:

    @staticmethod
    def _spectra(nobj=2, resolution=True):
        from desispec.spectra import Spectra
        wave = {'b': 3600. + 0.8 * np.arange(200), 'r': 3600. + 0.8 * np.arange(180, 380)}
        ones = {band: np.ones((nobj, 200)) for band in wave}
        mask = {band: np.zeros((nobj, 200), dtype='u4') for band in wave}
        mask['b'][:, 50] = 1
        res = {band: np.tile(gaussian_resolution(200, 0.9), (nobj, 1, 1)) for band in wave}
        return Spectra(bands=['b', 'r'], wave=wave, flux=ones, ivar=ones, mask=mask,
                       resolution_data=res if resolution else None,
                       fibermap=Table({'TARGETID': np.arange(nobj)}))

    def test_prepare(self):
        from desiutil.dust import dust_transmission
        redshift, ebv, zstack = np.array([0.1, 0.5]), np.array([0., 0.1]), 0.2
        spectra = self._spectra()
        prepared = prepare_spectra(spectra, redshift, stack_redshift=zstack, ebv=ebv)
        assert np.all(spectra.ivar['b'] == 1.) # input not modified
        obswave = 3600. + 0.8 * np.arange(380)
        for spec, z, oneebv in zip(prepared, redshift, ebv):
            assert np.allclose(spec.wave, obswave * (1. + zstack) / (1. + z))
            assert spec.res.shape == (11, 380)
            factor = (1. + z) / (1. + zstack) / dust_transmission(obswave, oneebv)
            # the masked pixel and the edges which are not covered by the other camera
            good = spec.ivar > 0.
            assert np.array_equal(np.where(~good)[0], [0, 1, 2, 50, 377, 378, 379])
            assert np.allclose(spec.flux[good], factor[good])
            assert np.allclose(spec.ivar[20:40], 1. / factor[20:40]**2)

    def test_missing_resolution_raises(self):
        with pytest.raises(ValueError, match='Resolution'):
            prepare_spectra(self._spectra(resolution=False), np.zeros(2), ebv=np.zeros(2))

    def test_redshift_mismatch_raises(self):
        with pytest.raises(ValueError, match='redshifts'):
            prepare_spectra(self._spectra(), np.zeros(3), ebv=np.zeros(3))


class TestWriteStacks:

    def test_read_stacked(self, tmp_path):
        """The output can be read by stackfit."""
        from fastspecfit.cosmo import TabulatedDESI
        from fastspecfit.io import DESISpectra
        from fastspecfit.photometry import Photometry

        stackwave = np.arange(4800., 5100., 0.8) # includes pixels with no data
        stacks = [stack_spectra(make_spectra(seed=seed), stackwave) for seed in (1, 2)]
        stackfile = str(tmp_path / 'stacks.fits')
        write_stacks(stackfile, stacks, Table({'STACKID': [3, 7], 'Z': [0.1, 0.2], 'NOBJ': [20, 20]}))

        Spec = DESISpectra(phot=Photometry(fitstack=True), cosmo=TabulatedDESI())
        data, meta = Spec.read_stacked([stackfile])
        assert list(meta['STACKID']) == [3, 7]
        for onedata, stack in zip(data, stacks):
            assert np.array_equal(onedata['wave0'][0], stackwave)
            assert np.allclose(onedata['flux0'][0], stack['flux'])
            assert np.allclose(onedata['ivar0'][0], stack['ivar'])
            assert np.allclose(onedata['res0'][0].data0, stack['res'])

    def test_bad_inputs_raise(self, tmp_path):
        stackfile = str(tmp_path / 'stacks.fits')
        stack = stack_spectra(make_spectra(nobj=1), STACKWAVE)
        other = stack_spectra(make_spectra(nobj=1), STACKWAVE + 1.)
        with pytest.raises(ValueError, match='Missing required column'):
            write_stacks(stackfile, [stack], Table({'STACKID': [0]}))
        with pytest.raises(ValueError, match='do not match'):
            write_stacks(stackfile, [stack], Table({'STACKID': [0, 1], 'Z': [0., 0.]}))
        with pytest.raises(ValueError, match='same wavelengths'):
            write_stacks(stackfile, [stack, other], Table({'STACKID': [0, 1], 'Z': [0., 0.]}))
