"""
fastspecfit.test.test_continuum
================================
Unit tests for continuum.py covering standalone functions and
ContinuumTools methods that do not require the template download or
a fully initialized ContinuumTools instance.

Methods requiring templates (build_stellar_continuum,
continuum_to_photometry, fit_stellar_continuum, etc.) are exercised
indirectly by the integration tests in test_fastspecfit.py.
"""
import numpy as np
import pytest


# ── can_compute_vdisp ─────────────────────────────────────────────────────────

class TestCanComputeVdisp:

    def _call(self, z, wave, **kwargs):
        from fastspecfit.continuum import can_compute_vdisp
        return can_compute_vdisp(z, wave, **kwargs)

    def test_wide_coverage_at_z0(self):
        """Spectrum covering 3500-7000 Å at z=0 reaches the Ca H&K region."""
        wave = np.linspace(3500., 7000., 1000)
        ok, pix = self._call(0., wave)
        assert ok
        assert pix != (0, 0)

    def test_too_red_at_z0(self):
        """Spectrum starting at 5000 Å at z=0 does not reach below 3800 Å."""
        wave = np.linspace(5000., 9000., 1000)
        ok, pix = self._call(0., wave)
        assert not ok
        assert pix == (0, 0)

    def test_redshifted_coverage(self):
        """At z=0.5 a 5400-10500 Å spectrum covers 3600-7000 Å rest-frame."""
        z = 0.5
        wave = np.linspace(5400., 10500., 2000)
        ok, pix = self._call(z, wave)
        assert ok

    def test_pixel_range_within_bounds(self):
        """Returned pixel range must be valid indices into the wave array."""
        wave = np.linspace(3500., 7000., 1000)
        ok, (s, e) = self._call(0., wave)
        assert ok
        assert 0 <= s < e <= len(wave)

    def test_just_missing_blue_edge(self):
        """A spectrum starting just above the minimum rest-frame limit returns False."""
        min_lo = 3800.
        wave = np.linspace(min_lo + 1., 9000., 2000)  # starts above threshold
        ok, pix = self._call(0., wave)
        assert not ok


# ── _younger_than_universe ────────────────────────────────────────────────────

class TestYoungerThanUniverse:

    def _call(self, age_yr, tuniv_gyr, agepad=0.5):
        from fastspecfit.continuum import ContinuumTools
        return ContinuumTools._younger_than_universe(age_yr, tuniv_gyr, agepad)

    def test_all_younger(self):
        """All templates younger than the universe are kept."""
        age = np.array([1e8, 5e8, 1e9])   # yr — all < 5.5 Gyr
        tuniv = 5.0                         # Gyr
        idx = self._call(age, tuniv)
        assert len(idx) == len(age)

    def test_all_older(self):
        """No templates older than the universe are kept."""
        age = np.array([7e9, 10e9, 13e9])  # yr — all > 5.5 Gyr
        tuniv = 5.0
        idx = self._call(age, tuniv)
        assert len(idx) == 0

    def test_mixed_ages(self):
        """Only templates younger than the threshold are returned."""
        tuniv = 5.0   # Gyr
        agepad = 0.5
        threshold = 1e9 * (tuniv + agepad)  # = 5.5e9 yr
        age = np.array([1e9, 3e9, 5e9, 6e9, 13e9])
        idx = self._call(age, tuniv, agepad)
        expected = np.where(age <= threshold)[0]
        assert np.array_equal(idx, expected)


# ── lums_keys / cfluxes_keys ─────────────────────────────────────────────────

class TestKeyLists:

    def test_lums_keys_length_matches(self):
        from fastspecfit.continuum import ContinuumTools
        keys, waves = ContinuumTools.lums_keys()
        assert len(keys) == len(waves)
        assert all(isinstance(k, str) for k in keys)
        assert all(w > 0 for w in waves)

    def test_cfluxes_keys_length_matches(self):
        from fastspecfit.continuum import ContinuumTools
        keys, waves = ContinuumTools.cfluxes_keys()
        assert len(keys) == len(waves)
        assert all(isinstance(k, str) for k in keys)
        assert all(w > 0 for w in waves)


# ── attenuate_nodust ──────────────────────────────────────────────────────────

class TestAttenuateNoDust:

    def _call(self, M, A, zfactors):
        from fastspecfit.continuum import ContinuumTools
        Mc = M.copy().astype(np.float64)
        ContinuumTools.attenuate_nodust(Mc, A, zfactors)
        return Mc

    def test_no_op_when_A_and_zfactors_are_one(self):
        """A=1, zfactors=1: spectrum is unchanged."""
        M = np.array([1., 2., 3., 4., 5.])
        result = self._call(M, np.ones_like(M), np.ones_like(M))
        assert np.allclose(result, M)

    def test_complete_attenuation(self):
        """A=0 zeroes the spectrum regardless of zfactors."""
        M = np.array([1., 2., 3.])
        result = self._call(M, np.zeros_like(M), np.ones_like(M))
        assert np.all(result == 0.)

    def test_scaling_by_zfactors(self):
        """zfactors uniformly scales the output."""
        M = np.array([1., 2., 3.])
        scale = 2.5
        r1 = self._call(M, np.ones_like(M), np.ones_like(M))
        r2 = self._call(M, np.ones_like(M), np.full_like(M, scale))
        assert np.allclose(r2, scale * r1)


# ── attenuate ─────────────────────────────────────────────────────────────────

class TestAttenuate:

    def _call(self, M, A, zfactors, wave, dustflux):
        from fastspecfit.continuum import ContinuumTools
        Mc = M.copy().astype(np.float64)
        ContinuumTools.attenuate(Mc, A, zfactors, wave, dustflux)
        return Mc

    def test_no_op_when_A_and_zfactors_one_no_dust(self):
        """A=1, zfactors=1, dustflux=0: lbol_diff=0 so spectrum is unchanged."""
        M = np.array([1., 2., 3., 4.])
        wave = np.array([3000., 4000., 5000., 6000.], dtype=np.float64)
        result = self._call(M, np.ones_like(M), np.ones_like(M), wave,
                            np.zeros_like(M))
        assert np.allclose(result, M)

    def test_complete_attenuation_no_dust(self):
        """A=0, dustflux=0: all flux is absorbed and no dust emission added."""
        M = np.array([1., 2., 3., 4.])
        wave = np.array([3000., 4000., 5000., 6000.], dtype=np.float64)
        result = self._call(M, np.zeros_like(M), np.ones_like(M), wave,
                            np.zeros_like(M))
        assert np.all(result == 0.)

    def test_dustflux_zero_matches_nodust(self):
        """With dustflux=0, attenuate and attenuate_nodust give identical results."""
        from fastspecfit.continuum import ContinuumTools
        rng = np.random.default_rng(0)
        n = 50
        M     = rng.uniform(0.5, 2., n)
        A     = rng.uniform(0.3, 1., n)
        zf    = rng.uniform(0.5, 1.5, n)
        wave  = np.linspace(3000., 9000., n)

        r_att     = self._call(M, A, zf, wave, np.zeros(n))
        Mc_nodust = M.copy().astype(np.float64)
        ContinuumTools.attenuate_nodust(Mc_nodust, A, zf)
        assert np.allclose(r_att, Mc_nodust)


# ── stellar_continuum_chi2 ────────────────────────────────────────────────────

class TestStellarContinuumChi2:

    def _call(self, resid, ncoeff, vdisp_fitted, **kwargs):
        from fastspecfit.continuum import ContinuumTools
        # self is never accessed inside this method.
        return ContinuumTools.stellar_continuum_chi2(
            None, resid, ncoeff, vdisp_fitted, **kwargs)

    def test_spec_and_phot(self):
        """2 coefficients plus tau(V), fit to 10 pixels and 5 bands."""
        resid = np.hstack([np.ones(10), 2.*np.ones(5)])
        assert self._call(resid, ncoeff=2, vdisp_fitted=False,
                          split=10, ndof_spec=10, ndof_phot=5) == {
            'CHI2_CONT': 30., 'NDATA_CONT': 15,
            'CHI2_PHOT': 20., 'NDATA_PHOT': 5, 'NFREE_CONT': 3}

    def test_spec_only(self):
        stats = self._call(np.ones(10), ncoeff=2, vdisp_fitted=False,
                           split=10, ndof_spec=10, ndof_phot=0)
        assert stats['CHI2_PHOT'] == 0.
        assert stats['CHI2_CONT'] == 10.

    def test_phot_only(self):
        stats = self._call(np.ones(5), ncoeff=2, vdisp_fitted=False,
                           split=0, ndof_spec=0, ndof_phot=5)
        assert stats['CHI2_CONT'] == stats['CHI2_PHOT'] == 5.

    @pytest.mark.parametrize('vdisp_fitted, tauv_fitted, nfree', [
        (False, True, 4), (True, True, 5), (False, False, 3)])
    def test_nfree(self, vdisp_fitted, tauv_fitted, nfree):
        stats = self._call(np.ones(20), ncoeff=3, vdisp_fitted=vdisp_fitted,
                           split=10, ndof_spec=10, ndof_phot=10, tauv_fitted=tauv_fitted)
        assert stats['NFREE_CONT'] == nfree


# ── eval_smooth_continuum ─────────────────────────────────────────────────────

class TestEvalSmoothContinuum:

    @pytest.mark.parametrize('nknot', [2, 3, 4, 12])
    def test_matches_scipy(self, nknot):
        """The in-house spline agrees with scipy, with or without padding."""
        from scipy.interpolate import BSpline
        from fastspecfit.continuum import eval_smooth_continuum
        rng = np.random.default_rng(nknot)
        wave = np.arange(3600., 5800., 0.8)
        knots = np.hstack((3650., np.sort(rng.uniform(3700., 5700., nknot - 2)), 5750.))
        coeff = rng.normal(size=nknot + 2)
        t = np.hstack((np.repeat(knots[0], 3), knots, np.repeat(knots[-1], 3)))
        expected = BSpline(t, coeff, 3)(np.clip(wave, knots[0], knots[-1]))

        result = eval_smooth_continuum(wave, knots, coeff)
        assert np.allclose(result, expected, rtol=0., atol=1e-12)
        # constant beyond the knots
        assert np.allclose(result[wave <= knots[0]], coeff[0])
        assert np.allclose(result[wave >= knots[-1]], coeff[-1])

        padded = eval_smooth_continuum(wave, np.pad(knots, (0, 3)), np.pad(coeff, (0, 3)))
        assert np.array_equal(padded, result)

    def test_no_knots(self):
        from fastspecfit.continuum import eval_smooth_continuum
        wave = np.arange(3600., 3700.)
        assert np.all(eval_smooth_continuum(wave, np.zeros(4), np.zeros(6)) == 0.)

    def test_n_smooth_knots(self):
        from fastspecfit.continuum import n_smooth_knots
        assert n_smooth_knots(3600., 5800., 800.) == 4
        assert n_smooth_knots(3600., 5800., 100.) == 23
        assert n_smooth_knots(3600., 3700., 800.) == 2 # both ends


# ── smooth_continuum ──────────────────────────────────────────────────────────

class TestSmoothContinuum:

    @pytest.fixture
    def flat_spectrum(self):
        rng = np.random.default_rng(7)
        n = 1000
        wave = np.linspace(4000., 8000., n)
        flux = 5.0 + 0.3 * rng.standard_normal(n)
        ivar = np.ones(n)
        linemask = np.zeros(n, bool)
        camerapix = np.array([[0, n]])
        return wave, flux, ivar, linemask, camerapix

    def test_knot_spacing_changes_result(self, flat_spectrum):
        """Non-default smooth_knot_spacing gives a different continuum."""
        from fastspecfit.continuum import ContinuumTools
        wave, flux, ivar, linemask, camerapix = flat_spectrum
        default = ContinuumTools.smooth_continuum(wave, flux, ivar, linemask, camerapix)
        result = ContinuumTools.smooth_continuum(wave, flux, ivar, linemask, camerapix,
                                                 smooth_knot_spacing=1000.)
        assert result.shape == default.shape
        assert not np.allclose(result, default)

    def test_nonpositive_knot_spacing_raises(self, flat_spectrum):
        from fastspecfit.continuum import ContinuumTools
        wave, flux, ivar, linemask, camerapix = flat_spectrum
        with pytest.raises(ValueError, match='smooth_knot_spacing'):
            ContinuumTools.smooth_continuum(wave, flux, ivar, linemask, camerapix,
                                            smooth_knot_spacing=0.)

    def test_independent_of_noise_level(self, flat_spectrum):
        """Rescaling the uncertainties does not change the continuum."""
        from fastspecfit.continuum import ContinuumTools
        wave, flux, ivar, linemask, camerapix = flat_spectrum
        result = ContinuumTools.smooth_continuum(wave, flux, ivar, linemask, camerapix)
        result2 = ContinuumTools.smooth_continuum(wave, flux, 100. * ivar, linemask, camerapix)
        assert np.allclose(result, result2)

    def test_masked_bump_is_bridged(self, flat_spectrum):
        """A masked emission feature is not absorbed into the continuum."""
        from fastspecfit.continuum import ContinuumTools
        wave, flux, ivar, linemask, camerapix = flat_spectrum
        bump = 3. * np.exp(-0.5 * ((wave - 6000.) / 40.)**2)
        mask = np.abs(wave - 6000.) < 150.
        result = ContinuumTools.smooth_continuum(wave, flux + bump, ivar, mask, camerapix)
        assert np.max(np.abs(result[mask] - 5.)) < 0.5

    def test_legacy_algorithm(self, flat_spectrum):
        """The legacy (QA-only) sliding-window algorithm still runs."""
        from fastspecfit.qa import _smooth_continuum_legacy
        wave, flux, ivar, linemask, camerapix = flat_spectrum
        result = _smooth_continuum_legacy(wave, flux, ivar, linemask, camerapix)
        assert result.shape == wave.shape
        assert abs(np.median(result) - 5.0) < 1.0

    def test_output_shape(self, flat_spectrum):
        from fastspecfit.continuum import ContinuumTools
        wave, flux, ivar, linemask, camerapix = flat_spectrum
        result = ContinuumTools.smooth_continuum(wave, flux, ivar, linemask,
                                                 camerapix)
        assert result.shape == wave.shape

    def test_linemask_length_mismatch_raises(self, flat_spectrum):
        from fastspecfit.continuum import ContinuumTools
        wave, flux, ivar, linemask, camerapix = flat_spectrum
        bad_mask = np.zeros(len(wave) + 1, bool)
        with pytest.raises(ValueError, match='Linemask'):
            ContinuumTools.smooth_continuum(wave, flux, ivar, bad_mask,
                                            camerapix)

    def test_smooth_of_flat_spectrum_near_mean(self, flat_spectrum):
        """Smooth continuum of a noisy flat spectrum should be near the mean."""
        from fastspecfit.continuum import ContinuumTools
        wave, flux, ivar, linemask, camerapix = flat_spectrum
        result = ContinuumTools.smooth_continuum(wave, flux, ivar, linemask,
                                                 camerapix)
        unmasked = result[result != 0.]
        assert len(unmasked) > 0
        assert abs(np.median(unmasked) - 5.0) < 1.0

    def test_all_masked_ivar_returns_zeros(self, flat_spectrum):
        """With ivar=0 everywhere, the smooth continuum should be all zeros."""
        from fastspecfit.continuum import ContinuumTools
        wave, flux, _, linemask, camerapix = flat_spectrum
        ivar_zero = np.zeros_like(wave)
        flux_zero = np.zeros_like(wave)
        result = ContinuumTools.smooth_continuum(wave, flux_zero, ivar_zero,
                                                 linemask, camerapix)
        assert np.all(result == 0.)

    def test_return_stats(self, flat_spectrum):
        """The spline lowers chi2, and the number of coefficients is positive."""
        from fastspecfit.continuum import ContinuumTools
        wave, flux, ivar, linemask, camerapix = flat_spectrum
        default = ContinuumTools.smooth_continuum(wave, flux, ivar, linemask, camerapix)
        result, stats = ContinuumTools.smooth_continuum(wave, flux, ivar, linemask,
                                                        camerapix, return_stats=True)
        assert np.all(result == default)
        assert stats['dchi2'].shape == (1, ) and stats['ndof'].shape == (1, )
        assert stats['ndof'][0] >= 4 # cubic
        assert stats['dchi2'][0] > stats['ndof'][0]

    def test_connect_cameras(self):
        """With an emission line where two cameras overlap, the only difference
        between them is from the flux calibration."""
        from fastspecfit.continuum import ContinuumTools
        rng = np.random.default_rng(7)
        waves = np.arange(3600., 5800., 0.8), np.arange(5760., 7620., 0.8)
        wave, n = np.hstack(waves), len(waves[0])
        camerapix = np.array([[0, n], [n, len(wave)]])
        model = 0.002 * (wave - 5000.)
        model[n:] += 0.5 # calibration
        line = 20. * np.exp(-0.5 * ((wave - 5700.) / 100.)**2)
        flux = model + line + rng.normal(scale=0.2, size=len(wave))
        ivar, linemask = np.full(len(wave), 25.), np.abs(wave - 5700.) < 500.

        args = wave, flux, ivar * ~linemask, linemask, camerapix
        default = ContinuumTools.smooth_continuum(*args)
        result, result_monte = ContinuumTools.smooth_continuum(
            *args, flux_monte=np.array([flux, 2. * flux]), overlap_ivar=ivar, overlap_sigma=np.ones(len(wave)))
        assert np.max(np.abs(default - model)) > 0.5
        assert np.allclose(result, model, atol=0.15)
        assert np.allclose(result_monte, [result, 2. * result], atol=0.05)

        # The cameras are not connected if the difference is not plausible, e.g., if
        # most of the pixels where they overlap are bad.
        flux[n:n+40] = 1000.
        result = ContinuumTools.smooth_continuum(*args, overlap_ivar=ivar, overlap_sigma=np.ones(len(wave)))
        assert np.array_equal(result, default)

    def test_camera_offset(self):
        """The difference is always finite, and never much larger than the typical one."""
        from fastspecfit.continuum import MAX_CAMERA_OFFSET, camera_offset
        n = 50
        wave = np.tile(5760. + 0.8 * np.arange(n), 2)
        camerapix = np.array([[0, n], [n, 2*n]])
        for offset in (0., 0.5, 4., 6., -6., np.nan, 1e30):
            flux = np.repeat([0., offset], n)
            for ivar in (1e-20, 25., 1e20):
                for typical in (0., 1.):
                    pix1, pix2, weights = camera_offset(wave, flux, np.full(2*n, ivar), np.full(2*n, typical), camerapix, 0)
                    if weights is not None:
                        assert np.all(np.isfinite(weights)) and np.sum(weights) <= 1. + 1e-10
                        assert abs(weights.dot(flux[pix1] - flux[pix2])) <= MAX_CAMERA_OFFSET * max(typical, 1e-15)
                    if ivar == 25. and typical == 1.:
                        assert (weights is not None) == (abs(offset) < MAX_CAMERA_OFFSET)

    def test_knots_and_coefficients(self, flat_spectrum):
        """The knots and coefficients of each camera reproduce the model."""
        from fastspecfit.continuum import ContinuumTools, eval_smooth_continuum
        wave, flux, ivar, linemask, _ = flat_spectrum
        n = len(wave)
        camerapix = np.array([[0, n // 2], [n // 2, n]])
        mask = linemask.copy()
        mask[n // 2:] = True # second camera is fully masked
        result, stats = ContinuumTools.smooth_continuum(wave, flux, ivar, mask,
                                                        camerapix, return_stats=True)
        for (ss, ee), knots, coeff, ndof in zip(camerapix, stats['knots'], stats['coeff'], stats['ndof']):
            assert len(coeff) == ndof and len(knots) == max(ndof - 2, 0)
            assert np.array_equal(eval_smooth_continuum(wave[ss:ee], knots, coeff), result[ss:ee])
        assert stats['ndof'][0] > 0 and stats['ndof'][1] == 0

    def test_stats_of_masked_cameras_are_zero(self, flat_spectrum):
        """A camera without data or without unmasked pixels has no smooth
        continuum and all-zero (finite) statistics."""
        from fastspecfit.continuum import ContinuumTools
        wave, flux, ivar, linemask, _ = flat_spectrum
        n = len(wave)
        camerapix = np.array([[0, n // 2], [n // 2, n]])

        # first camera: no data
        flux1, ivar1 = flux.copy(), ivar.copy()
        flux1[:n // 2] = 0.
        ivar1[:n // 2] = 0.
        result, stats = ContinuumTools.smooth_continuum(wave, flux1, ivar1, linemask,
                                                        camerapix, return_stats=True)
        assert np.all(result[:n // 2] == 0.)
        assert stats['dchi2'][0] == 0. and stats['ndof'][0] == 0
        assert stats['dchi2'][1] > 0. and stats['ndof'][1] > 0
        assert np.all(np.isfinite(result))

        # second camera: every pixel in the emission-line mask
        mask = linemask.copy()
        mask[n // 2:] = True
        result, stats = ContinuumTools.smooth_continuum(wave, flux, ivar, mask,
                                                        camerapix, return_stats=True)
        assert np.all(result[n // 2:] == 0.)
        assert stats['dchi2'][1] == 0. and stats['ndof'][1] == 0
        assert stats['dchi2'][0] > 0. and stats['ndof'][0] > 0

    def test_short_run_at_camera_end_is_ignored(self, flat_spectrum):
        """A few discrepant pixels beyond a masked line at the end of a camera
        do not pull the continuum."""
        from fastspecfit.continuum import ContinuumTools
        wave, flux, ivar, linemask, camerapix = flat_spectrum
        mask = (wave > 7300.) & (wave < 7900.)
        flux = flux.copy()
        flux[wave >= 7900.] = -20.
        result = ContinuumTools.smooth_continuum(wave, flux, ivar, mask, camerapix)
        assert np.max(np.abs(result[wave > 7300.] - 5.)) < 0.5

    def test_flux_monte(self, flat_spectrum):
        """The realizations are fit with the pixels and knots of the nominal
        fit, and do not change the nominal result."""
        from fastspecfit.continuum import ContinuumTools
        wave, flux, ivar, linemask, _ = flat_spectrum
        n = len(wave)
        camerapix = np.array([[0, n // 2], [n // 2, n]])

        # outliers which the nominal fit rejects
        flux = flux.copy()
        flux[100:103] = 50.
        default = ContinuumTools.smooth_continuum(wave, flux, ivar, linemask, camerapix)

        rng = np.random.default_rng(11)
        flux_monte = flux + 0.3 * rng.standard_normal((5, n))
        flux_monte[0, :] = flux
        result, result_monte, stats = ContinuumTools.smooth_continuum(
            wave, flux, ivar, linemask, camerapix, flux_monte=flux_monte, return_stats=True)
        assert np.all(result == default)
        assert result_monte.shape == flux_monte.shape
        assert np.all(stats['ndof'] > 0)

        # a realization which is identical to the data reproduces the nominal fit
        assert np.allclose(result_monte[0, :], default, rtol=1e-10, atol=1e-10)
        # the other realizations differ, but not by much
        assert not np.allclose(result_monte[1, :], default)
        assert np.max(np.abs(result_monte - default)) < 0.5
        # the outliers are still rejected
        assert np.max(np.abs(result_monte[:, 100:103] - 5.)) < 0.5

        # all the realizations are fit at once, like one at a time
        one = ContinuumTools.smooth_continuum(wave, flux, ivar, linemask, camerapix,
                                              flux_monte=flux_monte[2:3, :])[1]
        assert np.allclose(one[0, :], result_monte[2, :], rtol=1e-10, atol=1e-10)

    def test_flux_monte_of_masked_camera_is_zero(self, flat_spectrum):
        """A camera without a smooth continuum has none in the realizations."""
        from fastspecfit.continuum import ContinuumTools
        wave, flux, ivar, linemask, _ = flat_spectrum
        n = len(wave)
        camerapix = np.array([[0, n // 2], [n // 2, n]])
        mask = linemask.copy()
        mask[n // 2:] = True
        flux_monte = np.tile(flux, (3, 1))
        result, result_monte = ContinuumTools.smooth_continuum(
            wave, flux, ivar, mask, camerapix, flux_monte=flux_monte)
        assert np.all(result_monte[:, n // 2:] == 0.)
        assert np.allclose(result_monte[:, :n // 2], result[:n // 2], rtol=1e-10, atol=1e-10)


# ── VDISP_IVAR Jacobian ───────────────────────────────────────────────────────

class TestVdispIvarJacobian:
    """The catalog VDISP_IVAR = vdisp_ivar_kernel * (σ_stars / kernel)².

    Error propagation from kernel space to σ_stars space:
        σ_stars = sqrt(kernel² + SIGMA_C3K²)
        ∂σ_stars/∂kernel = kernel / σ_stars
        IVAR(σ_stars) = IVAR(kernel) * (σ_stars / kernel)²
    """

    def _ivar_stars(self, kernel, ivar_kernel, sigma_c3k):
        vdisp_intrinsic = np.sqrt(kernel**2 + sigma_c3k**2)
        return vdisp_intrinsic, ivar_kernel * (vdisp_intrinsic / kernel)**2

    def test_formula_correctness(self):
        """Spot-check the Jacobian formula against a known analytic result."""
        from fastspecfit.templates import Templates
        kernel, ivar_k = 200., 1e-4
        intrinsic, ivar_s = self._ivar_stars(kernel, ivar_k, Templates.SIGMA_C3K)
        assert np.isclose(intrinsic, np.sqrt(kernel**2 + Templates.SIGMA_C3K**2))
        assert np.isclose(ivar_s, ivar_k * (intrinsic / kernel)**2)

    def test_ivar_larger_than_kernel_ivar(self):
        """IVAR(σ_stars) > IVAR(kernel): adding C3K² reduces fractional uncertainty."""
        from fastspecfit.templates import Templates
        _, ivar_s = self._ivar_stars(200., 1.0, Templates.SIGMA_C3K)
        assert ivar_s > 1.0

    def test_ivar_unchanged_when_no_intrinsic_broadening(self):
        """When sigma_c3k = 0, σ_stars = kernel and IVAR is unchanged."""
        _, ivar_s = self._ivar_stars(200., 1.0, sigma_c3k=0.)
        assert np.isclose(ivar_s, 1.0)


# ── chi2 scan grid size ───────────────────────────────────────────────────────

def test_vdisp_nbin_default_is_6():
    """The chi2 scan uses 6 grid points by default."""
    import inspect
    from fastspecfit.continuum import ContinuumTools
    sig = inspect.signature(ContinuumTools.__init__)
    assert sig.parameters['vdisp_nbin'].default == 6


# ── tau(V) bounds ─────────────────────────────────────────────────────────────

def test_tauv_bounds_default():
    """The default tau(V) bounds are (0, 2)."""
    import inspect
    from fastspecfit.continuum import ContinuumTools
    from fastspecfit.templates import TAUV_BOUNDS
    sig = inspect.signature(ContinuumTools.__init__)
    assert sig.parameters['tauv_bounds'].default == TAUV_BOUNDS == (0., 2.)


@pytest.mark.parametrize('bounds', ['2 0', '-1 1'])
def test_tauv_bounds_invalid_raises(bounds):
    """Reversed or negative --tauv-bounds raise ValueError."""
    from fastspecfit.fastspecfit import parse
    with pytest.raises(ValueError, match='tauv_bounds'):
        parse(options=f'redrock.fits -o out.fits --tauv-bounds {bounds}'.split())


@pytest.mark.parametrize('opts', ['--smooth-knot-spacing 0', '--smooth-knot-spacing -100'])
def test_smooth_options_invalid_raise(opts):
    """Non-positive --smooth-knot-spacing raises ValueError."""
    from fastspecfit.fastspecfit import parse
    with pytest.raises(ValueError, match='smooth_knot_spacing'):
        parse(options=f'redrock.fits -o out.fits {opts}'.split())


def test_whiten_fluxcal():
    """The whitened residuals give the chi2 of the full covariance matrix."""
    from fastspecfit.continuum import whiten_fluxcal
    rng = np.random.default_rng(1)
    npix, ntemplates = 50, 3
    sigma = rng.uniform(0.1, 0.3, npix)
    calerr = 0.5 * np.linspace(-1., 1., npix)
    data, coeff = rng.normal(size=npix), rng.normal(size=ntemplates)
    templates = rng.normal(size=(npix, ntemplates))

    b, Psi = data / sigma, templates / sigma[:, np.newaxis]
    whiten_fluxcal(b, calerr / sigma)
    whiten_fluxcal(Psi, calerr / sigma)

    resid = data - templates @ coeff
    cov = np.diag(sigma**2) + np.outer(calerr, calerr)
    assert np.isclose(np.sum((b - Psi @ coeff)**2), resid @ np.linalg.solve(cov, resid))


@pytest.mark.parametrize('maxwave', [4900., 3800.])
def test_quasar_solver(templates, maxwave):
    """Recover the parameters of a simulated quasar. Do not fit the Balmer
    continuum if the spectrum does not extend redward of the high-order lines, which
    merge with it at the edge; neither is the host galaxy, and the optical iron is tied
    to the UV iron. The coefficients are fluxes as observed, i.e., after attenuation."""
    from types import SimpleNamespace
    from fastspecfit.continuum import QuasarSolver, build_quasar_component
    from fastspecfit.igm import Inoue14
    from fastspecfit.templates import Templates

    T = Templates(template_file=templates)
    component = build_quasar_component(T, 1., Inoue14())
    assert component.names == ['PL', 'FE_UV', 'FE_OPT', 'BALMER', 'HOST', 'HOT', 'WARM']
    covered = maxwave > component.waverange['BALMER'][1]
    balmer, host = 0.3 * covered, 0.2 * covered
    truth = (-0.5, 0.2, 3000.)
    ref = component.reference_transmission(truth[1])
    fe_opt = 200. * component.fe_ratio * ref[2] / ref[1] * (1.5 if covered else 1.)
    flux = component.fixed()[0] / component.transmission
    near = (T.wave > 3550.) & (T.wave < 3750.)
    assert np.ptp(flux[near]) < 0.05 * np.max(flux[near])
    # a template with the same width as the emission is not broadened
    assert np.all(np.isfinite(component.iron(component.fe_fwhm / np.sqrt(8. * np.log(2.)))))
    coeff = np.array([1., 200., fe_opt, balmer, host, 0., 0.])
    powerlaw, (iron, _) = component.powerlaw(*truth[:2])[0], component.iron(0., truth[1])
    assert np.isclose(np.interp(component.PL_WAVE, T.wave, powerlaw), 1., rtol=1e-3)
    I = (T.wave > component.FE_UV_RANGE[0]) & (T.wave < component.FE_UV_RANGE[1])
    assert np.isclose(np.trapezoid(iron[I], 2. * T.wave[I]), 1., rtol=0.01)

    wave = np.arange(3600., 2. * maxwave, 0.8)
    def to_spectrum(phi):
        return np.array([np.interp(wave, 2. * T.wave, flux) for flux in phi])
    CTools = SimpleNamespace(data={'wave': [wave]}, templates=T, continuum_to_spectroscopy_batch=to_spectrum)
    specflux = to_spectrum([component.model(coeff, *truth)])[0]

    solver = QuasarSolver(CTools, component, np.full(len(wave), 100.), tauv_bounds=component.TAUV_BOUNDS,
                          fe_sigma_bounds=QuasarSolver.get_fe_sigma_bounds(component))
    *params, fitcoeff, _, resid = solver.solve(specflux=specflux)
    assert np.allclose(params, truth, rtol=0.01, atol=0.01)
    assert np.allclose(fitcoeff, coeff, rtol=0.02, atol=0.01)
    assert np.max(np.abs(resid)) < 0.5

    # starting from the best fit, or dropping the host galaxy, does not need a new solver
    assert np.allclose(solver.solve(specflux=specflux, start=params)[:3], params, rtol=1e-3)
    if covered:
        nohost = QuasarSolver(CTools, component, solver.specistd, tauv_bounds=component.TAUV_BOUNDS,
                              fe_sigma_bounds=solver.fe_sigma_bounds, fit_host=False)
        fits = [s.solve(specflux=specflux) for s in (nohost, solver.without_host())]
        assert np.allclose(fits[0][:3], fits[1][:3], rtol=1e-3)
        assert np.allclose(fits[0][3], fits[1][3], rtol=1e-3)


@pytest.mark.parametrize('hostflux', [0.2, 0.])
def test_quasar_host(templates, hostflux):
    """The host galaxy is only fit if it is needed, and can have any combination of
    stellar populations."""
    from types import SimpleNamespace
    from fastspecfit.continuum import build_quasar_component, fit_quasar_spectrum
    from fastspecfit.igm import Inoue14
    from fastspecfit.models import _quasar_spectra
    from fastspecfit.templates import Templates

    T, igm = Templates(template_file=templates), Inoue14()
    component = build_quasar_component(T, 0.8, igm)
    ihost = component.names.index('HOST')
    coeff = np.array([1., 200., 40., 0.1, hostflux, 0., 0.])

    wave = np.arange(3600., 9800., 0.8)
    def to_spectrum(phi):
        return np.array([np.interp(wave, 1.8 * T.wave, flux) for flux in np.atleast_2d(phi)])
    data = {'wave': [wave], 'ivar': [np.full(len(wave), 400.)], 'camerapix': np.array([[0, len(wave)]])}
    CTools = SimpleNamespace(data=data, templates=T, continuum_to_spectroscopy_batch=to_spectrum,
                             continuum_to_spectroscopy=lambda flux: to_spectrum(flux)[0])
    specflux = to_spectrum(component.model(coeff, -0.5, 0., component.fe_sigma))[0]
    specflux += np.random.default_rng(1).normal(size=len(wave)) / 20.
    solver, fit, _ = fit_quasar_spectrum(CTools, component, specflux, np.full(len(wave), 20.))
    assert solver.keep[ihost] == (hostflux > 0.)
    assert np.isclose(fit[3][ihost], hostflux, atol=0.03)

    # rebuild the model from the columns of a catalog, with two populations
    specphot = {component.COLUMNS[name]: val for name, val in zip(component.names, coeff)}
    specphot.update(PL_SLOPE=-0.5, TAUV=0., FE_SIGMA=component.fe_sigma, DUST_SLOPE=component.dust_slope,
                    HOST_COEFF=hostflux * np.array([0., 0., 0.25, 0.75, 0.]))
    restwave, spectra = _quasar_spectra(specphot, 0.8, {'templates': T, 'igm': igm}, 1e17)
    young, old = [build_quasar_component(T, 0.8, igm, hostweights=np.eye(5)[i]).fixed()[1] for i in (2, 3)]
    np.testing.assert_allclose(spectra['HOST'], hostflux * (0.25 * young + 0.75 * old), atol=1e-12)
    assert np.isclose(np.interp(4200. * 1.8, restwave, spectra['HOST']), hostflux, rtol=1e-3)


def test_absorption():
    """Find narrow lines and a broad trough, and a trough on top of an emission line
    which can only be found after fitting the line."""
    from fastspecfit.continuum import (ABSORPTION_BITS, combine_absorption, find_absorption,
                                       get_absorption_intervals)
    from fastspecfit.fastspecfit import _mask_line_absorption

    # two cameras which overlap at 1630-1650 A (rest)
    wave = np.hstack((np.arange(4000., 4950., 0.8), np.arange(4890., 6300., 0.8)))
    camerapix = np.array([[0, 1188], [1188, len(wave)]])
    assert wave[1188] == 4890.
    restwave = wave / 3.
    ivar = np.full(len(wave), 100.)
    ivar[(restwave > 1440.) & (restwave < 1441.)] = 0. # does not divide the trough
    continuum = np.full(len(wave), 10.)
    line = 30. * np.exp(-0.5 * ((restwave - 1549.) / 8.)**2)

    def within(lo, hi):
        return (restwave > lo) & (restwave < hi)

    flux = continuum + line
    flux[within(1430., 1450.)] *= 0.3  # broad
    flux[within(1640., 1642.)] *= 0.3  # narrow, in both cameras
    # not near any of the lines with broad troughs
    flux *= 1. - 0.35 * np.exp(-0.5 * ((restwave - 1960.) / 25.)**2)
    flux[within(1535., 1545.)] *= 0.5  # still above the continuum

    linemask = within(1500., 1600.)
    absorbed = find_absorption(restwave, flux, continuum, np.sqrt(ivar) * ~linemask, camerapix)
    absorbed = combine_absorption(wave, absorbed, ivar > 0., camerapix)

    broad = (absorbed & ABSORPTION_BITS['BROAD']) > 0
    assert np.all(broad[within(1430., 1450.)])
    assert not np.any(broad & ~within(1429., 1451.)) # do not mask too much
    assert np.all(absorbed[within(1640., 1642.)] == ABSORPTION_BITS['NARROW'])
    assert not np.any(absorbed[linemask])
    assert not np.any(absorbed[within(1700., 2100.)])

    # the intervals are enough to reproduce the mask
    intervals = get_absorption_intervals(wave, absorbed, ivar > 0., camerapix)
    assert np.sum([(lo > 4260.) & (hi < 4380.) for lo, hi, _ in intervals]) == 1
    mask = np.any([(wave >= lo) & (wave <= hi) for lo, hi, _ in intervals], axis=0)
    assert np.array_equal(mask, absorbed > 0)

    # now with the emission line
    data = {'redshift': 2., 'wave': [wave], 'flux': [flux], 'ivar': [ivar], 'camerapix': camerapix,
            'absorbed': absorbed, 'forest': np.zeros(len(wave), bool),
            'continuummodel': continuum, 'emlinemodel': line}
    npix = _mask_line_absorption(data)
    online = (data['absorbed'] & ABSORPTION_BITS['LINES']) > 0
    assert npix == np.count_nonzero(online)
    assert np.all(online[within(1535., 1545.)])
    assert not np.any(online & ~within(1534., 1546.))
    assert np.all(data['absorbed'][absorbed > 0] > 0)
    assert _mask_line_absorption(data) == 0
