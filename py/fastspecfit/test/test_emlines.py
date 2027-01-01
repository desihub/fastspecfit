"""
fastspecfit.test.test_emlines
==============================
Unit tests for emlines.py covering EMFitTools initialization,
compute_inrange_lines, build_linemodels, the chi2 static method,
and the build_coadded_models module-level function.

Methods requiring real spectra, resolution matrices, or templates
(optimize, bestfit, emline_specfit, etc.) are covered indirectly by the
integration tests in test_fastspecfit.py; populate_emtable is only tested
here for its handling of masked pixels and equivalent widths.
"""
import numpy as np
import pytest
from astropy.table import Table


# ── shared fixtures ───────────────────────────────────────────────────────────

def _make_emfit(**kwargs):
    from fastspecfit.linetable import LineTable
    from fastspecfit.emlines import EMFitTools, EmlineConstraints
    constraints = EmlineConstraints()
    return EMFitTools(constraints.select_lines(LineTable().table), constraints, **kwargs)


@pytest.fixture(scope='module')
def emfit():
    return _make_emfit()


# ── ParamType ─────────────────────────────────────────────────────────────────

class TestParamType:

    def test_values(self):
        from fastspecfit.emlines import ParamType
        assert int(ParamType.AMPLITUDE) == 0
        assert int(ParamType.VSHIFT) == 1
        assert int(ParamType.SIGMA) == 2

    def test_ordering(self):
        from fastspecfit.emlines import ParamType
        assert ParamType.AMPLITUDE < ParamType.VSHIFT < ParamType.SIGMA


# ── EMFitTools initialization ─────────────────────────────────────────────────

class TestEMFitToolsInit:

    def test_param_table_length(self, emfit):
        assert len(emfit.param_table) == 3 * len(emfit.line_table)

    def test_line_map_complete(self, emfit):
        for name in emfit.line_table['name']:
            assert name in emfit.line_map

    def test_line_map_values_are_valid_indices(self, emfit):
        nlines = len(emfit.line_table)
        for idx in emfit.line_map.values():
            assert 0 <= idx < nlines

    def test_doublet_targets_in_doublet_idx(self, emfit):
        """Known doublet targets appear in doublet_idx."""
        known_targets = {'oii_3726', 'sii_6731'}
        target_indices = {emfit.line_map[n] for n in known_targets}
        assert target_indices.issubset(set(emfit.doublet_idx.tolist()))

    def test_isBroad_isNarrow_mutually_exclusive(self, emfit):
        """isBroad and isNarrow are mutually exclusive (broad Balmer lines belong to neither)."""
        assert not np.any(emfit.isBroad & emfit.isNarrow)

    def test_param_types_cover_all_three(self, emfit):
        from fastspecfit.emlines import ParamType
        types = set(int(t) for t in emfit.param_table['type'])
        for pt in ParamType:
            assert int(pt) in types

    def test_param_table_has_modelname(self, emfit):
        assert 'modelname' in emfit.param_table.colnames

    def test_stronglines_flag_reduces_table(self, emfit):
        """stronglines=True produces a smaller line table."""
        emfit_strong = _make_emfit(stronglines=True)
        assert len(emfit_strong.line_table) < len(emfit.line_table)


# ── compute_inrange_lines ─────────────────────────────────────────────────────

class TestComputeInrangeLines:

    def test_result_shape(self):
        emfit = _make_emfit()
        emfit.compute_inrange_lines(0.)
        assert emfit.line_in_range.shape == (len(emfit.line_table),)

    def test_z0_common_optical_lines_in_range(self):
        """At z=0 the key optical lines are within the default 3600-9900 Å window."""
        emfit = _make_emfit()
        emfit.compute_inrange_lines(0.)
        for linename in ('halpha', 'hbeta', 'oiii_5007', 'oii_3729'):
            idx = emfit.line_map[linename]
            assert emfit.line_in_range[idx], f'{linename} expected in range at z=0'

    def test_z5_far_fewer_lines_than_z0(self):
        """At z=5 far fewer lines are in range than at z=0 (most optical lines are shifted out)."""
        emfit_z0 = _make_emfit()
        emfit_z5 = _make_emfit()
        emfit_z0.compute_inrange_lines(0.)
        emfit_z5.compute_inrange_lines(5.)
        assert np.sum(emfit_z5.line_in_range) < np.sum(emfit_z0.line_in_range) // 4

    def test_narrow_wavelims_reduce_in_range_count(self):
        emfit_wide   = _make_emfit()
        emfit_narrow = _make_emfit()
        emfit_wide.compute_inrange_lines(0., wavelims=(3600., 9900.))
        emfit_narrow.compute_inrange_lines(0., wavelims=(5000., 7000.))
        assert np.sum(emfit_narrow.line_in_range) < np.sum(emfit_wide.line_in_range)

    def test_no_lines_outside_wavelims(self):
        """No in-range line falls outside the specified wavelength limits."""
        emfit = _make_emfit()
        wlo, whi = 5000., 7000.
        emfit.compute_inrange_lines(0., wavelims=(wlo, whi))
        in_range_waves = emfit.line_table['restwave'][emfit.line_in_range]
        assert np.all(in_range_waves > wlo)
        assert np.all(in_range_waves < whi)


# ── build_linemodels ──────────────────────────────────────────────────────────

class TestBuildLinemodels:

    @pytest.fixture(scope='class')
    def linemodels(self):
        emfit = _make_emfit()
        emfit.compute_inrange_lines(0.1)
        broad, nobroad = emfit.build_linemodels()
        return emfit, broad, nobroad

    def test_columns_present(self, linemodels):
        _, broad, nobroad = linemodels
        for col in ('free', 'fixed', 'tiedtoparam', 'tiedfactor'):
            assert col in broad.colnames
            assert col in nobroad.colnames

    def test_row_count_equals_param_table(self, linemodels):
        emfit, broad, nobroad = linemodels
        expected = len(emfit.param_table)
        assert len(broad) == expected
        assert len(nobroad) == expected

    def test_free_fixed_mutually_exclusive(self, linemodels):
        _, broad, nobroad = linemodels
        for lm in (broad, nobroad):
            assert not np.any(lm['free'] & lm['fixed'])

    def test_broad_has_at_least_as_many_free_params(self, linemodels):
        """Broad model must free at least as many parameters as narrow-only model."""
        _, broad, nobroad = linemodels
        assert np.sum(broad['free']) >= np.sum(nobroad['free'])

    def test_out_of_range_params_fixed_or_tied(self, linemodels):
        """Every parameter of an out-of-range line is either fixed or tied."""
        emfit, broad, _ = linemodels
        out_of_range = ~emfit.line_in_range
        for line_idx in np.where(out_of_range)[0]:
            for param_idx in emfit.line_table['params'][line_idx]:
                row = broad[param_idx]
                assert row['fixed'] or (row['tiedtoparam'] != -1), \
                    f"Out-of-range param {param_idx} is neither fixed nor tied"

    def test_tiedfactor_zero_for_untied(self, linemodels):
        """tiedfactor must be 0 for parameters that are not tied."""
        _, broad, nobroad = linemodels
        for lm in (broad, nobroad):
            untied = lm['tiedtoparam'] == -1
            assert np.all(lm['tiedfactor'][untied] == 0.)


# ── chi2 (static method) ──────────────────────────────────────────────────────

class TestChi2:

    def _lm(self, n_free):
        """Minimal linemodel Table with n_free free parameters."""
        n = n_free + 2
        free = np.zeros(n, dtype=bool)
        free[:n_free] = True
        return Table({'free': free})

    def _call(self, lm, flux, ivar, model, **kwargs):
        from fastspecfit.emlines import EMFitTools
        wave = np.arange(len(flux), dtype=float)
        return EMFitTools.chi2(lm, wave, flux, ivar, model, **kwargs)

    def test_perfect_fit_zero_chi2(self):
        flux = np.ones(20)
        chi2 = self._call(self._lm(3), flux, np.ones(20), flux)
        assert chi2 == 0.

    def test_nonzero_residuals_positive_chi2(self):
        flux  = np.ones(20)
        model = np.zeros(20)
        chi2 = self._call(self._lm(2), flux, np.ones(20), model)
        assert chi2 > 0.

    def test_dof_zero_returns_zero(self):
        """When free params exceed good pixels, dof <= 0 and chi2 is returned as 0."""
        flux = np.ones(10)
        chi2 = self._call(self._lm(15), flux, np.ones(10), np.zeros(10))
        assert chi2 == 0.

    def test_return_dof_tuple(self):
        flux = np.ones(20)
        ivar = np.ones(20)
        result = self._call(self._lm(3), flux, ivar, flux, return_dof=True)
        assert len(result) == 3
        chi2, dof, nfree = result
        assert nfree == 3
        assert dof == 17
        assert chi2 == 0.

    def test_nfree_patches_reduces_dof(self):
        """Adding nfree_patches decreases dof, increasing chi2 for the same residuals."""
        lm    = self._lm(2)
        flux  = np.ones(20)
        ivar  = np.ones(20)
        model = np.zeros(20)
        chi2_no  = self._call(lm, flux, ivar, model)
        chi2_yes = self._call(lm, flux, ivar, model, nfree_patches=3)
        assert chi2_yes > chi2_no

    def test_continuum_model_applied(self):
        """continuum_model is added to emlineflux_model before computing chi2."""
        lm   = self._lm(2)
        flux = np.ones(20)
        ivar = np.ones(20)
        chi2 = self._call(lm, flux, ivar, np.zeros(20),
                          continuum_model=np.ones(20))
        assert chi2 == 0.

    def test_zero_ivar_pixels_excluded(self):
        """Pixels with ivar=0 do not count toward dof or chi2."""
        lm   = self._lm(2)
        n    = 20
        flux = np.ones(n)
        # Half the pixels masked; same residuals → fewer good pixels
        ivar_full = np.ones(n)
        ivar_half = np.zeros(n)
        ivar_half[:n//2] = 1.
        model = np.zeros(n)
        _, dof_full, _ = self._call(lm, flux, ivar_full, model, return_dof=True)
        _, dof_half, _ = self._call(lm, flux, ivar_half, model, return_dof=True)
        assert dof_half < dof_full


# ── build_coadded_models ──────────────────────────────────────────────────────

class TestBuildCoaddedModels:

    @pytest.fixture
    def inputs(self):
        dwave = 0.8
        n = 200
        wave = 3600. + dwave * np.arange(n)
        data = {'coadd_wave': wave}
        emlinewave        = wave.copy()
        emlineflux_model  = np.ones(n)
        continuum_flux    = np.full(n, 2.)
        smooth_continuum  = np.full(n, 0.5)
        return data, emlinewave, emlineflux_model, continuum_flux, smooth_continuum

    def test_returns_four_values(self, inputs):
        from fastspecfit.emlines import build_coadded_models
        assert len(build_coadded_models(*inputs)) == 4

    def test_output_arrays_same_length(self, inputs):
        from fastspecfit.emlines import build_coadded_models
        wave_out, cont_out, emline_out, _ = build_coadded_models(*inputs)
        assert len(wave_out) == len(cont_out) == len(emline_out)

    def test_wave_spacing_preserved(self, inputs):
        from fastspecfit.emlines import build_coadded_models
        dwave_in = inputs[0]['coadd_wave'][1] - inputs[0]['coadd_wave'][0]
        wave_out, *_ = build_coadded_models(*inputs)
        assert np.allclose(np.diff(wave_out), dwave_in, rtol=1e-3)

    def test_spectra_table_columns(self, inputs):
        from fastspecfit.emlines import build_coadded_models
        _, _, _, spectra = build_coadded_models(*inputs)
        for col in ('CONTINUUM', 'SMOOTHCONTINUUM', 'EMLINEMODEL'):
            assert col in spectra.colnames

    def test_spectra_table_has_wcs_meta(self, inputs):
        from fastspecfit.emlines import build_coadded_models
        _, _, _, spectra = build_coadded_models(*inputs)
        for key in ('CRVAL1', 'CDELT1', 'NAXIS1'):
            assert key in spectra.meta

    def test_flat_continuum_interpolated_correctly(self, inputs):
        """Flat continuum_flux=2 should interpolate to ~2 on the output grid."""
        from fastspecfit.emlines import build_coadded_models
        _, cont_out, _, _ = build_coadded_models(*inputs)
        assert np.allclose(cont_out, 2., atol=1e-4)


# ── populate_emtable ──────────────────────────────────────────────────────────

class TestPopulateEmtable:
    """Regression tests for https://github.com/desihub/fastspecfit/issues/283
    (masked pixels) and https://github.com/desihub/fastspecfit/issues/329
    (equivalent widths).

    """

    HALPHA_AMP, NII_AMP, SII_AMP, SII_RATIO, SIGMA = 20., 9., 5., 0.8, 120.

    def _populate(self, maskline=None, masklimits=None, cont=1., conterr=0.05, sign=1.,
                  absorption=False):
        """Populate the table for noiseless narrow H-alpha+[NII] and [SII], masking
        pixels within `masklimits` (in units of the line-width) of `maskline`. The lines
        are in absorption if `sign` is negative. If `absorption`, then the pixels
        are masked because of absorption, i.e., the flux there is from the model.

        """
        from fastspecfit.emlines import ParamType
        from fastspecfit.emline_fit import EMLine_find_peak_amplitudes_and_fluxes
        from fastspecfit.resolution import Resolution
        from fastspecfit.util import C_LIGHT

        redshift = 0.
        wave = np.arange(6300., 6800., 0.8)
        npix = len(wave)
        camerapix = np.array([[0, npix]])
        resolution = np.exp(-0.5 * (np.arange(-5, 6) / 0.9)**2)
        resolution = np.tile(resolution / resolution.sum(), (npix, 1)).T
        resolution_matrices = (Resolution(resolution),)

        emfit = _make_emfit()
        emfit.compute_inrange_lines(redshift, wavelims=(wave[0], wave[-1]))
        _, linemodel = emfit.build_linemodels()
        line_params = emfit.line_table['params'].value
        restwave = emfit.line_table['restwave'].value

        def get_values(scale):
            values = np.zeros(len(linemodel))
            for name, amp in (('halpha', self.HALPHA_AMP),
                              ('nii_6584', self.NII_AMP),
                              ('nii_6548', self.NII_AMP * 0.32975),
                              ('sii_6716', self.SII_AMP),
                              ('sii_6731', self.SII_RATIO / scale)): # ratio, not amplitude
                iamp, _, isigma = line_params[emfit.line_map[name]]
                values[iamp] = amp * scale
                values[isigma] = self.SIGMA
            parameters = values.copy()
            parameters[emfit.doublet_idx] *= parameters[emfit.doublet_src]
            obsamps, line_fluxes = EMLine_find_peak_amplitudes_and_fluxes(
                parameters, wave, redshift, restwave, resolution_matrices, camerapix)
            return values, obsamps, line_fluxes

        values, obsamps, line_fluxes = get_values(sign)
        linemodel['value'] = values
        linemodel.meta['obsamps'] = obsamps
        linemodel.meta['line_fluxes'] = line_fluxes
        model = emfit.bestfit(linemodel, redshift, wave, resolution_matrices, camerapix)

        # corrupt the flux in masked pixels, which should not affect chi2
        flux = model.copy()
        ivar = np.ones(npix)
        absorbed = np.zeros(npix, bool)
        if maskline is not None:
            linewave = restwave[emfit.line_map[maskline]]
            nsig = (wave - linewave) / (linewave * self.SIGMA / C_LIGHT)
            masked = (nsig > masklimits[0]) & (nsig < masklimits[1])
            ivar[masked] = 0.
            if absorption:
                absorbed = masked
            else:
                flux[masked] += 10.

        # Monte Carlo realizations with a 5% scatter in the amplitudes
        signs = np.array([-1., 1., -1., 1.])
        scales = 1. + 0.05 * signs
        monte = [np.array(arr) for arr in zip(*[get_values(sign * scale) for scale in scales])]
        flux_monte = np.tile(model, (len(scales), 1))
        nolines_monte = np.ones_like(flux_monte) * (cont + conterr * signs)[:, np.newaxis] # continuum
        results_monte = (*monte, flux_monte, nolines_monte)

        fastfit = {}
        emfit.populate_emtable(
            fastfit, linemodel, model, wave, flux, ivar, np.full(npix, cont),
            redshift, resolution_matrices, camerapix, results_monte=results_monte,
            absorbed=absorbed)

        return fastfit

    def _check_model_columns(self, fastfit, reference, line):
        for col in ('AMP', 'MODELAMP', 'SIGMA', 'FLUX', 'FLUX_IVAR', 'AMP_IVAR'):
            assert reference[f'{line}_{col}'] > 0.
            assert np.isclose(fastfit[f'{line}_{col}'], reference[f'{line}_{col}'])
        assert np.isclose(fastfit[f'{line}_FLUX'] * np.sqrt(fastfit[f'{line}_FLUX_IVAR']), 20.)

        # no pixel-level measurements
        assert fastfit[f'{line}_NPIX'] == 0
        for col in ('BOXFLUX', 'CONT', 'EW', 'CHI2'):
            assert f'{line}_{col}' in reference
            assert f'{line}_{col}' not in fastfit

    def test_partly_masked_anchor_is_kept(self):
        """A kinematic anchor with one side of its profile masked is not dropped."""
        reference = self._populate()
        fastfit = self._populate('halpha', (-0.3, 2.3))
        self._check_model_columns(fastfit, reference, 'HALPHA')
        # the neighboring, unmasked line is unaffected
        assert np.isclose(fastfit['NII_6584_FLUX'], reference['NII_6584_FLUX'])
        assert fastfit['NII_6584_NPIX'] > 0

    def test_masked_core_is_dropped(self):
        """A line with a free amplitude is dropped if nearly all its profile is masked."""
        fastfit = self._populate('halpha', (-1.8, 1.8))
        assert fastfit['HALPHA_NPIX'] == 0
        for col in ('AMP', 'MODELAMP', 'FLUX', 'FLUX_IVAR', 'SIGMA'):
            assert f'HALPHA_{col}' not in fastfit
        assert fastfit['NII_6584_FLUX'] > 0.

    def test_dropped_doublet_line(self):
        """The ratio is not written if only that line of the doublet is dropped;
        otherwise, the model would have a line with zero width."""
        reference = self._populate()
        assert np.isclose(reference['SII_DOUBLET_RATIO'], self.SII_RATIO)
        assert np.isclose(reference['SII_6731_MODELAMP'], self.SII_AMP * self.SII_RATIO)

        fastfit = self._populate('sii_6731', (-1.8, 1.8))
        assert np.isclose(fastfit['SII_6716_FLUX'], reference['SII_6716_FLUX'])
        for col in ('SII_6731_SIGMA', 'SII_DOUBLET_RATIO', 'SII_DOUBLET_RATIO_IVAR'):
            assert col not in fastfit

    def test_absorbed_lines(self):
        """A line whose core is absorbed is dropped, even if most of the pixels
        within 3 sigma are good, but not if the other line of its doublet is good."""
        fastfit = self._populate('halpha', (-1.6, 1.6), absorption=True)
        assert fastfit['HALPHA_NPIX'] == 0 and 'HALPHA_FLUX' not in fastfit
        assert fastfit['NII_6584_FLUX'] > 0.

        reference = self._populate()
        for line, limits in (('halpha', (-1.6, 0.)), ('nii_6548', (-1.6, 1.6))):
            fastfit = self._populate(line, limits, absorption=True)
            assert fastfit[f'{line.upper()}_NPIX'] > 0
            assert np.isclose(fastfit[f'{line.upper()}_FLUX'], reference[f'{line.upper()}_FLUX'])

    def test_fully_tied_line_is_kept(self):
        """A fully tied line is kept (with FLUX_IVAR) even if it is entirely masked."""
        reference = self._populate()
        fastfit = self._populate('nii_6548', (-3.5, 3.5))
        self._check_model_columns(fastfit, reference, 'NII_6548')

    def test_lightly_masked_line(self):
        """Pixel-level measurements are reported below the masking threshold."""
        fastfit = self._populate('halpha', (0., 1.))
        assert fastfit['HALPHA_NPIX'] > 0
        for col in ('FLUX', 'FLUX_IVAR', 'BOXFLUX', 'CONT', 'EW'):
            assert fastfit[f'HALPHA_{col}'] > 0.

    def test_masked_pixels_excluded_from_chi2(self):
        """Masked pixels do not contribute to CHI2 or NPIX."""
        reference = self._populate()
        fastfit = self._populate('halpha', (0., 1.))
        assert fastfit['HALPHA_NPIX'] < reference['HALPHA_NPIX']
        assert np.isclose(fastfit['HALPHA_CHI2'], 0.)

    @pytest.mark.parametrize('cont,measured', [
        (1.0, True), (0.51, True), (0.49, False), (1e-4, False), (-0.1, False), (-1., False)])
    def test_ew_minimum_continuum(self, cont, measured):
        """The equivalent width needs a positive continuum with S/N > 1."""
        fastfit = self._populate(cont=cont, conterr=0.5)
        # the flux and continuum are always measured
        assert fastfit['HALPHA_FLUX'] > 0. and fastfit['HALPHA_FLUX_IVAR'] > 0.
        assert np.isclose(fastfit['HALPHA_CONT'], cont)
        assert np.isclose(fastfit['HALPHA_CONT_IVAR'], 1. / 0.5**2)
        assert ('HALPHA_EW' in fastfit) == ('HALPHA_EW_IVAR' in fastfit) == measured
        if measured:
            assert np.isclose(fastfit['HALPHA_EW'], fastfit['HALPHA_FLUX'] / cont)

    def test_negative_ew(self):
        """The equivalent width has the same sign as the flux."""
        reference = self._populate()
        fastfit = self._populate(sign=-1.)
        assert fastfit['HALPHA_FLUX'] < 0.
        assert np.isclose(fastfit['HALPHA_EW'], -reference['HALPHA_EW'])
        assert np.isclose(fastfit['HALPHA_EW_IVAR'], reference['HALPHA_EW_IVAR'])


# ── interpolate_masked_flux ───────────────────────────────────────────────────

class TestInterpolateMaskedFlux:

    def test_overlapping_cameras(self):
        """Each camera is interpolated independently, including in the overlap."""
        from fastspecfit.emlines import interpolate_masked_flux
        wave = np.hstack((np.arange(0., 100.), np.arange(80., 180.)))
        camerapix = np.array([[0, 100], [100, 200]])
        truth = np.hstack((wave[:100], 1000. - wave[100:]))
        good = np.ones(200, bool)
        good[[50, 51, 90, 91, 105, 106, 150]] = False
        flux = np.where(good, truth, -99.)
        interpolate_masked_flux(wave, flux, good, camerapix)
        assert np.allclose(flux, truth)

    def test_fully_masked_camera(self):
        from fastspecfit.emlines import interpolate_masked_flux
        wave = np.arange(20.)
        flux = np.ones(20)
        good = wave < 10.
        interpolate_masked_flux(wave, flux, good, np.array([[0, 10], [10, 20]]))
        assert np.all(flux[:10] == 1.) and np.all(flux[10:] == 0.)


# ── synthphot_spectrum ────────────────────────────────────────────────────────

class TestSynthphotSpectrum:

    @staticmethod
    def _synthphot(masked, badflux=0.):
        """Observed spectrum equal to the model (including the smooth continuum),
        except in masked pixels.

        """
        from fastspecfit.emlines import synthphot_spectrum
        from fastspecfit.photometry import Photometry
        wave = np.arange(3600., 9824., 0.8)
        model = 1. + wave / 5000.
        smooth = np.full_like(wave, 0.1)
        data = {'photsys': 'S',
                'coadd_flux': np.where(masked(wave), badflux, model + smooth),
                'coadd_ivar': np.where(masked(wave), 0., 1.)}
        specphot = {}
        synthphot_spectrum(Photometry(), data, specphot, wave, model, smooth)
        return specphot

    def test_masked_pixels(self):
        """Masked pixels do not bias the photometry of the observed spectrum."""
        full = self._synthphot(lambda wave: np.zeros(len(wave), bool))
        gappy = self._synthphot(lambda wave: (wave > 6200.) & (wave < 6500.))
        for band in 'GRZ':
            assert full[f'FLUX_SYNTH_{band}'] > full[f'FLUX_SYNTH_SPECMODEL_{band}'] > 0.
            for col in (f'FLUX_SYNTH_{band}', f'FLUX_SYNTH_SPECMODEL_{band}'):
                assert np.isclose(gappy[col], full[col])


# ── chi2_improves ─────────────────────────────────────────────────────────────

@pytest.mark.parametrize('ndof', [1, 5, 15])
def test_chi2_improves(ndof):
    """Noise alone passes the test 1% of the time."""
    from scipy.stats import chi2
    from fastspecfit.emlines import chi2_improves
    threshold = chi2.isf(0.01, ndof)
    assert chi2_improves(threshold + 0.01, ndof)
    assert not chi2_improves(threshold - 0.01, ndof)
    assert not chi2_improves(ndof + 1., ndof)


def test_chi2_improves_no_new_parameters():
    from fastspecfit.emlines import chi2_improves
    assert not chi2_improves(100., 0)


# ── EMFitTools.line_snr ───────────────────────────────────────────────────────

def test_line_snr():
    """S/N matches that of each line's own model, with the sign of the amplitude."""
    from fastspecfit.resolution import Resolution

    emfit = _make_emfit()
    wave = np.arange(3600., 7000., 0.8)
    emfit.compute_inrange_lines(0., wavelims=(wave[0], wave[-1]))
    args = (0., wave)
    res = ((Resolution(np.ones((1, len(wave)))),), np.array([[0, len(wave)]]))
    ivar = np.linspace(1., 4., len(wave))
    ivar[::7] = 0.

    def _linemodel(**amps):
        params = emfit.line_table['params'].value
        values = np.zeros(len(emfit.param_table))
        values[params[:, 2]] = 150.
        for line, amp in amps.items():
            values[params[emfit.line_map[line], 0]] = amp
        return Table({'value': values})

    # the "amplitude" of oii_3726 is its ratio with respect to oii_3729
    amps = {'halpha': 2., 'hbeta': -1., 'oii_3729': 3., 'oii_3726': 0.7}
    snr = emfit.line_snr(_linemodel(**amps), *args, ivar, *res)

    for line in ('halpha', 'hbeta', 'oii_3729'):
        model = emfit.bestfit(_linemodel(**{line: amps[line]}), *args, *res)
        expected = np.sign(amps[line]) * np.sqrt(np.sum(ivar * model**2))
        assert np.isclose(snr[emfit.line_map[line]], expected)
    model = (emfit.bestfit(_linemodel(oii_3729=3., oii_3726=0.7), *args, *res) -
             emfit.bestfit(_linemodel(oii_3729=3.), *args, *res))
    assert np.isclose(snr[emfit.line_map['oii_3726']], np.sqrt(np.sum(ivar * model**2)))
    assert snr[emfit.line_map['oiii_5007']] == 0. # zero amplitude
    assert snr[emfit.line_map['siii_9532']] == 0. # out of range


# ── optional components ───────────────────────────────────────────────────────

def _select_linemodel(raw, tmp_path, wave, lines, masked=None, optional_lines=True, broadlinefit=False):
    """Choose the line model of a synthetic spectrum with a noise of 0.1 per pixel.

    ``lines`` has the name, amplitude, velocity shift, and width of each Gaussian,
    and ``masked`` is a range of wavelengths. Returns a function to look up the
    best-fit values of a line, and the ``adopted`` and ``tests`` outputs.
    """
    import yaml
    from fastspecfit.emlines import EmlineConstraints, EMFitTools, select_linemodel
    from fastspecfit.linetable import LineTable
    from fastspecfit.resolution import Resolution
    from fastspecfit.util import C_LIGHT

    filename = tmp_path / 'constraints.yaml'
    filename.write_text(yaml.dump(raw))
    constraints = EmlineConstraints(str(filename), optional_lines=optional_lines)
    emfit = EMFitTools(constraints.select_lines(LineTable().table), constraints)

    flux = np.zeros(len(wave))
    restwave = dict(emfit.line_table.iterrows('name', 'restwave'))
    for line, amp, vshift, sigma in lines:
        vel = C_LIGHT * np.log(wave / restwave[line] / (1. + vshift / C_LIGHT))
        flux += amp * np.exp(-0.5 * (vel / sigma)**2)

    profile = np.exp(-0.5 * (np.arange(-5, 6) / 1.1)**2)
    profile /= profile.sum()
    res = Resolution(np.repeat(profile[:, np.newaxis], len(wave), axis=1))
    flux = np.convolve(flux, profile, mode='same')
    flux += np.random.default_rng(1).normal(scale=0.1, size=len(wave))
    ivar = np.full(len(wave), 100.)
    if masked is not None:
        ivar[(wave > masked[0]) & (wave < masked[1])] = 0.

    emfit.compute_inrange_lines(0., wavelims=(wave[0], wave[-1]))
    initials, bounds = emfit._initial_guesses_and_bounds({}, flux)
    best, adopted, tests = select_linemodel(
        emfit, initials, bounds, wave, flux, ivar, 0., (res,),
        np.array([[0, len(wave)]]), broadlinefit=broadlinefit)

    values = best[0]['value'].value
    params = emfit.line_table['params'].value
    return lambda line: values[params[emfit.line_map[line]]], adopted, tests


@pytest.mark.parametrize('core_amp, wing_amp, test, kwargs, expected', [
    (10., 3., {}, {}, 'adopted'),
    (10., 0., {}, {}, 'rejected'),
    (10., 3., {'min_sigma': 300.}, {}, 'adopted'),
    (10., 3., {'min_sigma': 500.}, {}, 'rejected'),
    # only 4959 has good pixels, so only its S/N counts
    (10., 3., {}, {'masked': (4980., 5040.)}, 'adopted'),
    (10., 3., {'min_snr': 15.}, {}, 'adopted'),
    (10., 3., {'min_snr': 15.}, {'masked': (4980., 5040.)}, 'rejected'),
    (0., 0., {}, {}, 'not tried'), # no core
    (10., 3., {}, {'optional_lines': False}, 'not tried'),
])
def test_select_linemodel(wing_constraints, tmp_path, core_amp, wing_amp, test, kwargs, expected):
    """An optional wing is only kept if it is needed, even if it is redshifted."""
    import copy
    raw = copy.deepcopy(wing_constraints)
    raw['global']['kinematic_groups'][-1]['test'].update(test)

    lines = [(line, factor * amp, vshift, sigma)
             for line, factor in (('oiii_5007', 1.), ('oiii_4959', 0.33735))
             for amp, vshift, sigma in ((core_amp, 0., 80.), (wing_amp, 150., 400.))]
    values, adopted, tests = _select_linemodel(raw, tmp_path, np.arange(4900., 5100., 0.8), lines, **kwargs)

    assert adopted == ({'global.wing'} if expected == 'adopted' else set())
    assert ('global.wing' in tests) == (expected != 'not tried')
    if 'global.wing' in tests:
        assert tests['global.wing'][1] == 3 # new free parameters
    if expected == 'adopted':
        assert np.allclose(values('oiii_5007_wing'), (wing_amp, 150., 400.), rtol=0.2 if kwargs else 0.1)
    else:
        assert np.all(values('oiii_5007_wing') == 0.)


@pytest.mark.parametrize('narrow_core', [True, False])
def test_narrow_core(wing_constraints, tmp_path, narrow_core):
    """With ``narrow_core``, the core is the narrower component, even if the wing is
    much brighter, in which case the fit starts from the wrong one."""
    import copy
    raw = copy.deepcopy(wing_constraints)
    raw['global']['kinematic_groups'][-1]['narrow_core'] = narrow_core

    lines = [(line, factor * amp, vshift, sigma)
             for line, factor in (('oiii_5007', 1.), ('oiii_4959', 0.33735))
             for amp, vshift, sigma in ((4., 0., 80.), (10., -200., 500.))]
    values, adopted, _ = _select_linemodel(raw, tmp_path, np.arange(4900., 5100., 0.8), lines)
    assert adopted == {'global.wing'}
    core, wing = ('oiii_5007', 'oiii_5007_wing') if narrow_core else ('oiii_5007_wing', 'oiii_5007')
    assert np.allclose(values(core), (4., 0., 80.), rtol=0.1, atol=10.)
    assert np.allclose(values(wing), (10., -200., 500.), rtol=0.1)


@pytest.mark.parametrize('sigma, max_sigma, keep', [(150., 500., True), (600., 500., False), (600., 700., True)])
def test_followers(tmp_path, sigma, max_sigma, keep):
    """In quasars, narrow H-beta has the width of the forbidden lines, even if the
    broad line is not a Gaussian, and is not fit if these are too broad."""
    import yaml
    from importlib import resources
    with open(resources.files('fastspecfit').joinpath('data/emline-constraints-qso.yaml')) as F:
        raw = yaml.safe_load(F)
    raw['profiles']['narrow_broad']['optional_lines']['narrow_balmer']['test']['max_sigma'] = max_sigma

    lines = [('oiii_5007', 5., 0., sigma), ('oiii_4959', 5. * 0.33735, 0., sigma), ('hbeta', 2., 0., sigma),
             ('hbeta_broad', 10., 0., 900.), ('hbeta_broad', 10., 0., 1800.)]
    values, adopted, tests = _select_linemodel(raw, tmp_path, np.arange(4600., 5150., 0.8), lines, broadlinefit=True)
    name = 'narrow_broad.narrow_balmer'
    assert (name in adopted) == keep
    assert tests[name][0] > 100. # needed for a good fit, whether or not it is kept
    assert np.isclose(values('oiii_5007')[2], sigma, rtol=0.1)
    if keep:
        assert values('hbeta')[2] == values('oiii_5007')[2]
    else:
        assert values('hbeta')[0] == 0.


@pytest.mark.parametrize('wing_amp, sigma', [(3., 80.), (0., 80.), (0., 200.)])
def test_select_linemodel_shared_group(wing_constraints, tmp_path, wing_amp, sigma):
    """A wing of [SII], which has the same kinematics as [OIII] by default, is not
    needed only because the lines have different widths."""
    import copy
    raw = copy.deepcopy(wing_constraints)
    raw.pop('combined')
    raw['components'] = [{'suffix': 'wing', 'lines': ['sii_6716', 'sii_6731']}]
    raw['global']['kinematic_groups'][-1].update(anchor='sii_6731_wing', members=['sii_6716_wing'])

    lines = [('oiii_5007', 10., 0., 80.), ('oiii_4959', 3.3735, 0., 80.)]
    for line in ('sii_6716', 'sii_6731'):
        lines += [(line, 10., 0., sigma), (line, wing_amp, 0., 500.)]
    values, adopted, tests = _select_linemodel(raw, tmp_path, np.arange(4900., 6900., 0.8), lines)

    if wing_amp > 0.:
        assert adopted == {'global.wing'}
        assert np.allclose(values('sii_6716_wing')[[0, 2]], (wing_amp, 500.), rtol=0.2)
        assert np.isclose(values('oiii_5007')[2], 80., rtol=0.05) # not affected
    else:
        assert not adopted
        assert tests['global.wing'][0] < 20. # chi2 does not improve


@pytest.mark.parametrize('test, adopt', [
    (None, True), # defaults
    ({'min_sigma': 700.}, True),
    ({'min_sigma': 900.}, False),
    ({'min_snr': 50.}, False),
    ({'nsigma': 30.}, False),
])
def test_select_broad_model(wing_constraints, tmp_path, test, adopt):
    """The limits of the broad Balmer lines are in the constraints file."""
    import copy
    from fastspecfit.emlines import BROAD_MODEL
    raw = copy.deepcopy(wing_constraints)
    group, = [g for g in raw['profiles']['narrow_broad']['kinematic_groups'] if g['name'] == 'broad_balmer']
    group.pop('test')
    if test is not None:
        group['test'] = test

    lines = [('halpha', 10., 0., 80.), ('halpha_broad', 1., 0., 800.)]
    values, adopted, tests = _select_linemodel(raw, tmp_path, np.arange(6300., 6900., 0.8), lines, broadlinefit=True)
    assert BROAD_MODEL in tests
    assert adopted == ({BROAD_MODEL} if adopt else set())
    assert np.isclose(values('halpha_broad')[2], 800. if adopt else 0., rtol=0.1)


@pytest.mark.parametrize('narrow_amp', [10., 0., -1.])
def test_required_broad_lines(wing_constraints, tmp_path, narrow_amp):
    """The broad Balmer lines of quasars are always fit, and the narrow ones are
    only kept if they are needed, and cannot be negative."""
    import copy
    from fastspecfit.emlines import BROAD_MODEL
    raw = copy.deepcopy(wing_constraints)
    profile = raw['profiles']['narrow_broad']
    group, = [g for g in profile['kinematic_groups'] if g['name'] == 'broad_balmer']
    group.update(required=True, test={'min_snr': 50.}) # the test fails
    profile['optional_lines'] = {'narrow_balmer': {'lines': ['halpha'], 'nonnegative': True}}

    lines = [('halpha', narrow_amp, 0., 80.), ('halpha_broad', 3., 0., 1500.),
             ('nii_6584', 5., 0., 80.), ('nii_6548', 5. * 0.32975, 0., 80.)]
    values, adopted, tests = _select_linemodel(raw, tmp_path, np.arange(6300., 6900., 0.8), lines, broadlinefit=True)
    name = 'narrow_broad.narrow_balmer'
    assert adopted == ({BROAD_MODEL, name} if narrow_amp > 0. else {BROAD_MODEL})
    assert name in tests
    assert np.isclose(values('halpha_broad')[2], 1500., rtol=0.1)
    assert np.isclose(values('halpha')[0], max(narrow_amp, 0.), rtol=0.1)
    # H-alpha is the anchor of these lines, but they do not depend on it
    assert np.allclose(values('nii_6584')[[0, 2]], (5., 80.), rtol=0.1)


def test_combine_components():
    from fastspecfit.emlines import combine_components
    from fastspecfit.util import C_LIGHT

    # two identical components are the same as one
    flux, vshift, fwhm = combine_components(np.ones(2), np.full(2, -100.), np.full(2, 300.), 5000.)
    assert np.isclose(flux, 2. * np.sqrt(2. * np.pi) * 300. / C_LIGHT * 5000. * (1. - 100. / C_LIGHT))
    assert np.isclose(vshift, -100.)
    assert np.isclose(fwhm, 2. * np.sqrt(2. * np.log(2.)) * 300., rtol=1e-4)

    # a faint, broad component changes the velocity shift but hardly the width
    _, vshift, fwhm = combine_components(np.array([10., 0.1]), np.array([0., 500.]), np.array([50., 3000.]), 5000.)
    assert vshift > 100. and np.isclose(fwhm, 118., rtol=0.05)

    assert combine_components(-np.ones(1), np.zeros(1), np.ones(1), 5000.)[1:] == (0., 0.)


# ── line_flux_error ───────────────────────────────────────────────────────────

def _flux_error_inputs():
    """Two overlapping cameras with wavelength-dependent noise."""
    from fastspecfit.resolution import Resolution
    waves = [np.arange(3600., 5800., 0.8), np.arange(5760., 7620., 0.8)]
    camerapix = np.array([[0, len(waves[0])], [len(waves[0]), sum(map(len, waves))]])
    profile = np.exp(-0.5 * (np.arange(-5, 6) / 1.1)**2)
    profile /= profile.sum()
    res = tuple(Resolution(np.repeat(profile[:, np.newaxis], len(w), axis=1)) for w in waves)
    wave = np.hstack(waves)
    return wave, np.linspace(1., 4., len(wave)), res, camerapix


def test_line_flux_error():
    """Agrees with the scatter in the best-fitting flux of a line of known shape."""
    from fastspecfit.emline_fit import EMLine_build_model
    from fastspecfit.emlines import line_flux_error

    wave, ivar, res, camerapix = _flux_error_inputs()
    ivar[::9] = 0.
    good = ivar > 0.
    linewaves, sigma = np.array([4500., 5780., 6800.]), 120. # the second is covered by both cameras
    fluxerr = line_flux_error(linewaves, sigma, wave, ivar, res, camerapix)

    rng = np.random.default_rng(1)
    noise = np.zeros((4000, len(wave)))
    noise[:, good] = rng.normal(size=(4000, good.sum())) / np.sqrt(ivar[good])
    for linewave, err in zip(linewaves, fluxerr):
        model = EMLine_build_model(0., np.array([1., 0., sigma]), np.array([linewave]),
                                   wave, res, camerapix)
        flux = np.sum(model) * 0.8
        if linewave == 5780.:
            flux /= 2. # covered by both cameras
        amps = noise @ (ivar * model) / np.sum(ivar * model**2)
        assert np.isclose(err, np.std(amps) * flux, rtol=0.05)


def test_line_flux_error_edge_cases():
    from fastspecfit.emlines import line_flux_error
    wave, ivar, res, camerapix = _flux_error_inputs()

    # wider lines have larger uncertainties; per-line widths are allowed
    err = line_flux_error(4500., np.array([75., 150., 1200.]), wave, ivar, res, camerapix)
    assert err.shape == (3,) and np.all(np.diff(err) > 0.)

    # no good pixels: out of range and fully masked
    ivar[(wave > 4400.) & (wave < 4600.)] = 0.
    assert np.all(np.isinf(line_flux_error([9000., 4500.], 100., wave, ivar, res, camerapix)))

    with pytest.raises(ValueError, match='positive'):
        line_flux_error(4500., 0., wave, ivar, res, camerapix)
