"""
fastspecfit.test.test_templates
===============================

"""
import os
import numpy as np
import pytest


# See conftest.py for fixtures used by multiple unit tests.

def test_templates_nofilename(templatedir, template_version, templates):
    from fastspecfit.templates import Templates
    os.environ['FTEMPLATES_DIR'] = str(templatedir.parent)
    temp = Templates()
    assert(os.path.isfile(temp.file))


def test_templates(templates):
    from fastspecfit.templates import Templates
    temp = Templates(template_file=templates)
    assert(os.path.isfile(temp.file))
    assert(hasattr(temp, 'pixkms_bounds'))


# ── vdisp_nominal_kernel ──────────────────────────────────────────────────────

@pytest.fixture(scope='module')
def loaded_T(templates):
    from fastspecfit.templates import Templates
    return Templates(template_file=templates)


class TestVdispNominal:
    """Tests for the vdisp_nominal / vdisp_nominal_kernel distinction."""

    def test_kernel_attribute_value(self, loaded_T):
        """vdisp_nominal_kernel == sqrt(vdisp_nominal² − SIGMA_C3K²)."""
        from fastspecfit.templates import Templates, VDISP_NOMINAL
        expected = float(np.sqrt(max(0., VDISP_NOMINAL**2 - Templates.SIGMA_C3K**2)))
        assert np.isclose(loaded_T.vdisp_nominal_kernel, expected)

    def test_vdisp_kernel(self, loaded_T):
        """The kernel excludes the resolution of the templates."""
        assert np.isclose(np.hypot(loaded_T.vdisp_kernel(200.), loaded_T.SIGMA_C3K), 200.)
        assert loaded_T.vdisp_kernel(loaded_T.SIGMA_C3K) == 0.
        assert loaded_T.vdisp_kernel(10.) == 0.

    def test_kernel_less_than_nominal(self, loaded_T):
        """Pre-convolution kernel is always less than the reported σ_stars."""
        assert loaded_T.vdisp_nominal_kernel < loaded_T.vdisp_nominal

    def test_flux_nomvdisp_uses_kernel(self, loaded_T):
        """flux_nomvdisp is broadened by vdisp_nominal_kernel."""
        T = loaded_T
        broadened_kernel = T.convolve_vdisp(T.flux, T.vdisp_nominal_kernel)
        assert np.allclose(T.flux_nomvdisp, broadened_kernel)

    def test_reversed_bounds_raises(self, templates):
        """Reversed vdisp_bounds raises ValueError with a clear message."""
        from fastspecfit.templates import Templates
        with pytest.raises(ValueError, match='lo <= hi'):
            Templates(template_file=templates, vdisp_bounds=(500., 50.))


# ── σ–M* relation constants and kernel formula ────────────────────────────────

class TestVdispSigmaRelation:

    def test_default_coefficients(self):
        from fastspecfit.templates import VDISP_SIGMA_RELATION
        assert VDISP_SIGMA_RELATION == (2.30, 0.25)

    def test_lower_bound_is_50(self):
        from fastspecfit.templates import VDISP_BOUNDS
        assert VDISP_BOUNDS[0] == 50.

    def test_formula_at_reference_mass(self):
        """At log M* = 11, σ_stars = 10^a exactly (the b term vanishes)."""
        from fastspecfit.templates import VDISP_SIGMA_RELATION
        a, b = VDISP_SIGMA_RELATION
        vdisp_stars = 10.**(a + b * (11.0 - 11.))
        assert np.isclose(vdisp_stars, 10.**a)

    def test_kernel_roundtrip(self):
        """sqrt(kernel² + SIGMA_C3K²) recovers σ_stars to floating-point precision."""
        from fastspecfit.templates import Templates, VDISP_SIGMA_RELATION, VDISP_BOUNDS
        a, b = VDISP_SIGMA_RELATION
        vdisp_stars = 10.**(a + b * (11.0 - 11.))
        vdisp_kernel = float(np.sqrt(max(0., vdisp_stars**2 - Templates.SIGMA_C3K**2)))
        vdisp_kernel = float(np.clip(vdisp_kernel, *VDISP_BOUNDS))
        assert np.isclose(np.sqrt(vdisp_kernel**2 + Templates.SIGMA_C3K**2), vdisp_stars)

    def test_low_mstar_clamps_to_lower_bound(self):
        """Very low M* (σ_stars < SIGMA_C3K) clamps kernel to vdisp_bounds[0]."""
        from fastspecfit.templates import Templates, VDISP_SIGMA_RELATION, VDISP_BOUNDS
        a, b = VDISP_SIGMA_RELATION
        vdisp_stars = 10.**(a + b * (6.0 - 11.))  # ~11 km/s << SIGMA_C3K ~42 km/s
        vdisp_kernel = float(np.sqrt(max(0., vdisp_stars**2 - Templates.SIGMA_C3K**2)))
        vdisp_kernel = float(np.clip(vdisp_kernel, *VDISP_BOUNDS))
        assert vdisp_kernel == VDISP_BOUNDS[0]


# ── velocity-dispersion convolution at PIXKMS_BOUNDS ──────────────────────────

class TestConvolveVdispEdges:
    """The convolved range is padded, so its edge pixels are not darkened."""

    VDISPS = (75., 250., 500.)

    def _edges(self, T, ncheck=20):
        lo, hi = T.pixkms_bounds
        return np.r_[lo:lo+ncheck, hi-ncheck:hi]

    def test_constant_preserved(self, loaded_T):
        T = loaded_T
        flux = np.ones(T.npix)
        for vdisp in self.VDISPS + (600.,):
            conv = T.convolve_vdisp(flux, vdisp)
            assert np.allclose(conv, 1., rtol=0., atol=1e-10)

    def test_powerlaw_preserved(self, loaded_T):
        """A smooth power law is unchanged to well below the old edge dip."""
        T = loaded_T
        flux = (T.wave / 5000.)**(-2.)
        edges = self._edges(T)
        for vdisp in self.VDISPS:
            conv = T.convolve_vdisp(flux, vdisp)
            assert np.allclose(conv[edges] / flux[edges], 1., rtol=0., atol=1e-3)


# ── file layouts ──────────────────────────────────────────────────────────────

@pytest.fixture(scope='module')
def all_T(templates):
    """The default templates at every wavelength, and the header of WAVE."""
    import fitsio
    from fastspecfit.templates import Templates
    return Templates(template_file=templates, maxtemplatewave=np.inf), fitsio.read_header(templates, 'WAVE')


def test_combined(all_T, tmp_path):
    """Read a file with the older layout (before version 4.0.0)."""
    from astropy.io import fits
    from fastspecfit.templates import Templates

    T, wavehdr = all_T
    hdus = fits.HDUList([
        fits.PrimaryHDU(T.flux.T), fits.ImageHDU((T.flux - T.flux_nolines).T, name='LINEFLUX'),
        fits.ImageHDU(T.dustflux, name='DUSTFLUX'), fits.ImageHDU(T.wave, name='WAVE'),
        fits.BinTableHDU(T.info, name='METADATA')])
    hdus[0].header['EXTNAME'], hdus[0].header['VERSION'] = 'FLUX', '2.3.0'
    hdus['METADATA'].header['IMF'] = 'chabrier'
    for key in ('PIXWAVLO', 'PIXWAVHI', 'PIXKMS', 'SIGC3K'):
        hdus['WAVE'].header[key] = wavehdr[key]
    outfile = str(tmp_path / 'ftemplates-chabrier-2.3.0.fits')
    hdus.writeto(outfile)

    old = Templates(template_file=outfile, maxtemplatewave=np.inf)
    assert (old.version, old.imf, old.logzsol, old.has_components) == ('2.3.0', 'chabrier', 0., False)
    np.testing.assert_array_equal(old.flux, T.flux)
    np.testing.assert_allclose(old.flux_nolines, T.flux_nolines, rtol=1e-6)
    np.testing.assert_array_equal(old.dustflux, T.dustflux)
    for col in ('age', 'mstar', 'sfr', 'dt'):
        np.testing.assert_array_equal(old.info[col], T.info[col])

    # there is only one metallicity and one dust emission spectrum
    with pytest.raises(ValueError, match='no templates with'):
        Templates(template_file=outfile, logzsol=-0.5)
    with pytest.raises(ValueError, match='is fixed'):
        old.dust_emission()


@pytest.fixture(scope='module')
def components_file(all_T, tmp_path_factory):
    """File with separate components (version 4.0.0 and later) at three
    metallicities, made from the default templates; only the youngest age has
    additional nebular emission."""
    from astropy.io import fits
    from astropy.table import Table

    T, wavehdr = all_T
    wave, stars, info = T.wave, T.flux_nolines, T.info
    nage = len(info)
    logzsol = np.array([-0.5, 0., 0.3])
    hbeta = np.zeros((3, nage))
    hbeta[:, 0] = 1e-7

    # F_nu proportional to qpah, and with a different slope in the PDRs
    dustwave = np.geomspace(1e4, 1e7, 1001)
    qpah = np.array([0.5, 3., 4.])
    dust = qpah[:, np.newaxis, np.newaxis] * np.array([dustwave**-2., 1e4 * dustwave**-3.])

    hdus = fits.HDUList([
        fits.PrimaryHDU(),
        fits.ImageHDU(wave, name='WAVE'),
        fits.BinTableHDU(Table({'LOGZSOL': logzsol, 'TE': [12500., 10000., 1000.]}), name='METALLICITY'),
        fits.BinTableHDU(Table({'AGE': info['age'], 'DT': info['dt']}), name='AGE'),
        fits.BinTableHDU(Table({'MSTAR': np.tile(info['mstar'], (3, 1)), 'SFR': np.tile(info['sfr'], (3, 1)),
                                'HBETA': hbeta}), name='SSPINFO'),
        fits.ImageHDU(stars * np.array([2., 1., 0.5])[:, np.newaxis, np.newaxis], name='STARS'),
        fits.ImageHDU(np.outer([1e-3, 2e-3, 4e-3], np.ones(len(wave))), name='NEBCONT'),
        fits.BinTableHDU(Table({'TE': [5000., 10000., 15000.]}), name='NEBINFO'),
        fits.ImageHDU(3. * hbeta[:, :, np.newaxis], name='LINES'),
        fits.ImageHDU(np.array([6564.6]), name='LINEWAVE'),
        fits.ImageHDU(dust, name='DUST'), fits.ImageHDU(dustwave, name='DUSTWAVE'),
        fits.ImageHDU(qpah, name='DUSTQPAH')])
    hdus[0].header['VERSION'], hdus[0].header['IMF'] = '4.0.0', 'chabrier'
    for key in ('PIXWAVLO', 'PIXWAVHI', 'PIXKMS', 'SIGC3K'):
        hdus['WAVE'].header[key] = wavehdr[key]
    outfile = tmp_path_factory.mktemp('components') / 'ftemplates-chabrier-4.0.0.fits'
    hdus.writeto(outfile)
    return str(outfile)


def test_components(components_file, loaded_T):
    """The components are added together correctly at each metallicity."""
    from fastspecfit.templates import Templates
    from fastspecfit.util import trapz

    T = Templates(template_file=components_file)
    assert (T.logzsol, T.ntemplates) == (0., loaded_T.ntemplates)
    # only version 4.1.0 and later has iron templates
    assert T.fe == {}
    I = (loaded_T.fewave > 2250.) & (loaded_T.fewave < 2650.)
    for name in ('DESI', 'COMBINED'):
        assert trapz(loaded_T.fe[name][I], x=loaded_T.fewave[I]) == pytest.approx(1.)
    assert loaded_T.fe_name == 'DESI'
    assert loaded_T.fe_fwhm['DESI'] > loaded_T.fe_fwhm['COMBINED']
    assert Templates(template_file=loaded_T.file, iron_template='COMBINED').fe_name == 'COMBINED'
    with pytest.raises(ValueError):
        Templates(template_file=loaded_T.file, iron_template='unknown')
    for col in ('age', 'mstar', 'sfr', 'dt'):
        np.testing.assert_array_equal(T.info[col], loaded_T.info[col])

    # the temperature is interpolated, and limited to the grid
    for logzsol, scale, nebcont in ((-0.5, 2., 3e-3), (0., 1., 2e-3), (0.3, 0.5, 1e-3)):
        T = Templates(template_file=components_file, logzsol=logzsol)
        np.testing.assert_allclose(T.info['zzsun'], logzsol)
        np.testing.assert_allclose(T.flux_nolines[1:], scale * loaded_T.flux_nolines[1:])
        np.testing.assert_allclose(T.flux_nolines[0], scale * loaded_T.flux_nolines[0] + 1e-7 * nebcont)
        lineflux = T.flux - T.flux_nolines
        assert np.all(lineflux[1:] == 0.)
        assert trapz(lineflux[0], x=T.wave) == pytest.approx(3e-7, rel=1e-2)

    with pytest.raises(ValueError, match='no templates with'):
        Templates(template_file=components_file, logzsol=-1.)


def test_dust_emission(components_file):
    """The spectrum has unit luminosity, and the PDRs change its shape."""
    from fastspecfit.templates import Templates
    from fastspecfit.util import trapz

    T = Templates(template_file=components_file)
    np.testing.assert_array_equal(T.dustflux, T.dust_emission())
    full = Templates(template_file=components_file, maxtemplatewave=1e8)
    assert trapz(full.dust_emission(gamma=0.5), x=full.wave) == pytest.approx(1., rel=0.02)
    slope = lambda gamma: np.divide(*np.interp([2e4, 2e5], T.wave, T.dust_emission(gamma=gamma)))
    assert slope(0.) == pytest.approx(100., rel=0.02)
    assert slope(1.) == pytest.approx(1000., rel=0.02)

    with pytest.raises(ValueError, match='qpah'):
        T.dust_emission(qpah=10.)
