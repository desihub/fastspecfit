"""
fastspecfit.continuum
=====================
Methods and tools for continuum-fitting.

"""
import time
from copy import copy
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np
from numba import jit

from fastspecfit.components import QuasarContinuum, StellarContinuum, attenuate, attenuate_nodust
from fastspecfit.logger import log
from fastspecfit.modes import MIN_SIGMA
from fastspecfit.photometry import Photometry
from fastspecfit.templates import VDISP_BOUNDS, TAUV_BOUNDS, DUST_SLOPE
from fastspecfit.util import (
    C_LIGHT, F32MAX, FLUXCAL_UNCERTAINTY, FLUXNORM, MASSNORM, NMONTE_DEFAULT,
    SMOOTH_KNOT_SPACING,
    quantile, median, percentile_sigma, monte_ivar, var2ivar, trapz_rebin, trapz_rebin_pre,
    _trapz_rebin_batch, sigmaclip, fsftime)
from fastspecfit.varpro import Parameter, VarProSolver, exponential_nodes, solve_nonnegative


# wavelengths [Angstrom] where the tilt of the flux calibration is +/-1 sigma
FLUXCAL_WAVE = (3600., 9800.)

# typical (fractional) difference between the flux calibrations of adjacent cameras
CAMERA_OFFSET = 0.05

# largest plausible difference, relative to the typical one
MAX_CAMERA_OFFSET = 5.


def n_smooth_knots(minwave, maxwave, smooth_knot_spacing=SMOOTH_KNOT_SPACING):
    """Number of (unpruned) knots of the smooth-continuum spline of one camera.

    Parameters
    ----------
    minwave, maxwave : float
        Wavelength range in Angstroms.
    smooth_knot_spacing : float, optional
        Approximate spacing of the knots in Angstroms. Defaults to
        :data:`~fastspecfit.util.SMOOTH_KNOT_SPACING`.

    Returns
    -------
    int
        Number of knots, including the first and last wavelength. The spline
        has two more coefficients than knots.

    """
    return max(int(np.round((maxwave - minwave) / smooth_knot_spacing)), 1) + 1


def camera_offset(wave, flux, ivar, sigma, camerapix, icam, nminpix=15, clip_sigma=4.,
                  max_offset=MAX_CAMERA_OFFSET, uniqueid=0):
    """Measure the difference in flux between two adjacent cameras where they overlap.

    Emission lines and absorption are the same in both cameras, so they do not
    affect this difference, i.e., it is only due to the flux calibration.

    Parameters
    ----------
    wave, flux, ivar : :class:`numpy.ndarray` [npix]
        Wavelengths, fluxes, and inverse variances of all the cameras. Do not mask
        any emission lines.
    sigma : :class:`numpy.ndarray` [npix]
        Typical size of a real difference, in the units of ``flux``. The measured one
        is reduced by an amount which depends on how much noisier it is than this.
    camerapix : array-like [ncamera, 2]
        First and last (exclusive) pixel of each camera.
    icam : int
        First of the two cameras.
    nminpix : int, optional
        Minimum number of good pixels which the cameras must have in common.
    clip_sigma : float, optional
        Threshold for rejecting outliers.
    max_offset : float, optional
        Largest plausible difference, in units of ``sigma``. A larger one means
        that most of the pixels are bad in one of the cameras.
    uniqueid : int or str, optional
        Object identifier for the log messages.

    Returns
    -------
    pix1, pix2 : :class:`numpy.ndarray` of int
        Pixels with the same wavelengths in the first and second camera.
    weights : :class:`numpy.ndarray` or None
        The difference in flux is ``weights.dot(flux[pix1] - flux[pix2])``. It is
        ``None`` if there are not enough pixels or if it is not plausible.

    """
    (s1, e1), (s2, e2) = camerapix[icam], camerapix[icam+1]
    pix1 = s1 + np.flatnonzero(wave[s1:e1] > wave[s2] - 0.1)
    pix2 = s2 + np.searchsorted(wave[s2:e2], wave[pix1] - 0.1)
    I = pix2 < e2
    pix1, pix2 = pix1[I], pix2[I]
    I = (np.abs(wave[pix1] - wave[pix2]) < 0.1) & (ivar[pix1] > 0.) & (ivar[pix2] > 0.)
    pix1, pix2 = pix1[I], pix2[I]
    if len(pix1) < nminpix:
        return pix1, pix2, None

    diff = flux[pix1] - flux[pix2]
    diffivar = 1. / (1. / ivar[pix1] + 1. / ivar[pix2])
    chi = (diff - np.median(diff)) * np.sqrt(diffivar)
    scatter = max(np.ptp(quantile(chi, (0.25, 0.75))) / 1.349, 1.) # robust sigma
    diffivar = diffivar * (np.abs(chi) < clip_sigma * scatter)

    typical = max(np.median(sigma[pix1]), 1e-15)
    weights = diffivar / (np.sum(diffivar) + 1. / typical**2)
    offset = weights.dot(diff)
    if not np.abs(offset) <= max_offset * typical: # also if it is not finite
        log.warning(f'Not connecting cameras {icam} and {icam+1}, which differ by {offset:.3g} where '
                    f'they overlap but should differ by less than {max_offset * typical:.3g} [{uniqueid}].')
        return pix1, pix2, None
    return pix1, pix2, weights


def eval_smooth_continuum(wave, knots, coeff):
    r"""Evaluate the smooth continuum of one camera from its knots and
    coefficients.

    The model is a cubic B-spline, which is evaluated here (using the Cox-de
    Boor recursion) rather than with an external library so that it can always
    be reconstructed from the ``SMOOTHKNOTS`` and ``SMOOTHCOEFF`` columns of a
    catalog.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Observed-frame wavelengths in Angstroms. The model is constant beyond
        the first and last knot.
    knots : :class:`numpy.ndarray`
        Increasing knot wavelengths in Angstroms, including both ends (which
        are not repeated). Can be padded with trailing zeros.
    coeff : :class:`numpy.ndarray`
        Spline coefficients, two more than the number of knots. Can be padded
        with trailing zeros.

    Returns
    -------
    :class:`numpy.ndarray`
        Smooth continuum in the units of ``coeff``; zero if there are no knots,
        i.e., if this camera does not have a smooth continuum.

    """
    k = 3 # cubic

    wave = np.asarray(wave, dtype='f8')
    knots = np.asarray(knots, dtype='f8')
    knots = knots[knots > 0.] # remove the padding
    if len(knots) == 0:
        return np.zeros_like(wave)
    coeff = np.asarray(coeff, dtype='f8')[:len(knots) + k - 1]

    # full knot vector, in which each end appears k+1 times
    t = np.hstack((np.repeat(knots[0], k), knots, np.repeat(knots[-1], k)))
    x = np.clip(wave, knots[0], knots[-1])

    # interval of each wavelength, t[i] <= x < t[i+1]
    i = np.clip(np.searchsorted(t, x, side='right') - 1, k, len(coeff) - 1)

    d = [coeff[i - k + j] for j in range(k + 1)]
    for r in range(1, k + 1):
        for j in range(k, r - 1, -1):
            lo, hi = t[i - k + j], t[i + 1 + j - r]
            alpha = (x - lo) / (hi - lo)
            d[j] = (1. - alpha) * d[j - 1] + alpha * d[j]

    return d[k]


def whiten_fluxcal(arr, calvec):
    """Include a correlated uncertainty in weighted residuals, in place.

    If ``v`` is the correlated 1-sigma error of each pixel divided by its
    independent uncertainty, the covariance matrix of the weighted residuals
    is ``I + v v^T``. We multiply by the inverse square root of this matrix, so
    that the sum of the squares is the correct chi2 (see the technical note).

    Parameters
    ----------
    arr : :class:`numpy.ndarray` [npix] or [npix, ntemplate]
        Array already divided by the per-pixel uncertainties, updated in place.
    calvec : :class:`numpy.ndarray` [npix]
        Correlated 1-sigma error divided by the per-pixel uncertainties.

    """
    s = calvec.dot(calvec)
    if s > 0.:
        gamma = (1. - 1. / np.sqrt(1. + s)) / s
        arr -= np.multiply.outer(gamma * calvec, calvec.dot(arr))


@jit(nopython=True, nogil=True, cache=True)
def local_continuum(wave, flux, cwave, width1, width2, ignore_core):
    """Fit a line to the sigma-clipped flux within ``width2`` of ``cwave``, excluding
    the pixels within ``width1`` if ``ignore_core``.

    Returns the flux at ``cwave`` and the slope.

    """
    lo2 = np.searchsorted(wave, cwave - width2, 'right')
    hi2 = np.searchsorted(wave, cwave + width2, 'left')
    if ignore_core:
        lo = np.searchsorted(wave, cwave - width1, 'right')
        hi = np.searchsorted(wave, cwave + width1, 'left')
        ylo, lomask = sigmaclip(flux[lo2:lo], 2., 2.)
        yhi, himask = sigmaclip(flux[hi:hi2], 2., 2.)
        x = np.concatenate((wave[lo2:lo][lomask], wave[hi:hi2][himask])) - cwave
        y = np.concatenate((ylo, yhi))
    else:
        y, mask = sigmaclip(flux[lo2:hi2], 2., 2.)
        x = wave[lo2:hi2][mask] - cwave

    xmean, ymean = np.mean(x), np.mean(y)
    slope = np.sum((x - xmean) * (y - ymean)) / np.sum((x - xmean)**2)
    return ymean - slope * xmean, slope


class ContinuumTools(object):
    """Tools for fitting and manipulating stellar continua.

    Parameters
    ----------
    data : dict
        Per-object spectral and photometric data dictionary.
    templates : :class:`fastspecfit.templates.Templates`
        Stellar population synthesis templates.
    phot : :class:`fastspecfit.photometry.Photometry`
        Photometric filter and band information.
    igm : :class:`fastspecfit.igm.Inoue14`
        IGM attenuation model.
    tauv_bounds : tuple, optional
        Lower and upper bounds on tau(V); equal bounds fix tau(V). Defaults
        to :data:`~fastspecfit.templates.TAUV_BOUNDS`.
    dust_slope_bounds : tuple, optional
        Lower and upper bounds on the slope of the dust attenuation curve; equal
        bounds fix it. Defaults to fixed at
        :data:`~fastspecfit.templates.DUST_SLOPE`.
    vdisp_bounds : tuple, optional
        Lower and upper bounds on the velocity dispersion kernel in km/s.
        Defaults to :data:`~fastspecfit.templates.VDISP_BOUNDS`.
    vdisp_nbin : int, optional
        Number of grid points for the velocity dispersion chi2 scan.
        Defaults to 6.
    fluxnorm : float, optional
        Flux normalization factor in erg/s/cm2/A. Defaults to 1e17.
    massnorm : float, optional
        Stellar mass normalization in solar masses. Defaults to 1e10.
    fastphot : bool, optional
        If ``True``, skip spectroscopic preprocessing. Defaults to ``False``.
    constrain_age : bool, optional
        If ``True``, exclude templates older than the age of the universe
        at the object's redshift. Defaults to ``False``.

    Attributes
    ----------
    ztemplatewave : :class:`numpy.ndarray`
        Redshifted template wavelength array in Angstroms.
    zfactors : :class:`numpy.ndarray`
        Combined flux scaling factors including IGM attenuation, luminosity
        distance, and flux normalization.
    agekeep : slice or :class:`numpy.ndarray`
        Index selection for templates younger than the age of the universe.
    nage : int
        Number of age templates in use.
    vdisp_grid : :class:`numpy.ndarray`
        Velocity dispersion grid used in the chi2 scan.
    phot_pre : tuple
        Preprocessing cache for photometry synthesis.
    wavelen : int
        Total spectroscopic pixel count (set only when ``fastphot=False``).
    spec_pre : tuple
        Preprocessing cache for spectroscopic resampling
        (set only when ``fastphot=False``).

    """
    def __init__(self, data, templates, phot, igm, tauv_bounds=TAUV_BOUNDS,
                 vdisp_bounds=VDISP_BOUNDS, vdisp_nbin=6,
                 fluxnorm=FLUXNORM, massnorm=MASSNORM, fastphot=False,
                 constrain_age=False, dust_slope_bounds=(DUST_SLOPE, DUST_SLOPE)):

        self.phot = phot
        self.igm = igm
        self.templates = templates
        self.data = data

        self.massnorm = massnorm  # stellar mass normalization factor [Msun]
        self.fluxnorm = fluxnorm  # flux normalization factor [erg/s/cm2/A]

        self.tauv_bounds = tauv_bounds
        # Equal tauv_bounds signals a fixed (not fitted) tau(V).
        self.fixed_tauv = (tauv_bounds[0] == tauv_bounds[1])
        self.dust_slope_bounds = dust_slope_bounds
        self.fixed_dust_slope = (dust_slope_bounds[0] == dust_slope_bounds[1])
        # used for the preliminary fits, and if there is no attenuation
        self.dust_slope = float(np.clip(DUST_SLOPE, *dust_slope_bounds))
        self.vdisp_bounds = vdisp_bounds
        self.vdisp_grid = np.linspace(vdisp_bounds[0], vdisp_bounds[1], vdisp_nbin)

        # Cache the redshift-dependent factors (incl. IGM attenuation),
        redshift = data['redshift']
        self.ztemplatewave = templates.wave * (1. + redshift)
        self.zfactors = self.get_zfactors(
            igm, self.ztemplatewave, redshift=redshift,
            dluminosity=data['dluminosity'])

        # Optionally ignore templates which are older than the age of the
        # universe at the redshift of the object.
        if constrain_age:
            self.agekeep = self._younger_than_universe(templates.info['age'].value, data['tuniv'])
            self.nage = len(self.agekeep)
        else:
            # use default slice instead of arange to avoid copying templates
            self.agekeep = slice(None, None)
            self.nage = templates.ntemplates

        # Get preprocessing data to accelerate continuum_to_photometry()
        # but ONLY when it is called with the default filters=None
        photsys = self.data['photsys']
        if photsys is None:
            filters = self.phot.filters
        else:
            filters = self.phot.filters[photsys]

        _maggies_pre = Photometry.get_ab_maggies_pre(filters, self.ztemplatewave)
        self.phot_pre = (
            filters,
            filters.effective_wavelengths.value,
            _maggies_pre,
        )
        # Per-filter resp-weighted trapezoidal vectors for continuum_to_photometry_batch.
        # For filter f: numer[t] = phi[t, lo:hi] @ r_tw_f,  where
        #   r_tw_f[j] = 0.5 * resp[j] * (dwave[j-1] + dwave[j])  (interior)
        # avoiding any numpy-version-specific trapz API.
        wave = self.ztemplatewave
        _rtw = []
        for lo, hi, resp, _ in _maggies_pre:
            dwave = np.diff(wave[lo:hi])
            r_tw = np.zeros(hi - lo)
            r_tw[:-1] += 0.5 * resp[:-1] * dwave
            r_tw[1:]  += 0.5 * resp[1:]  * dwave
            _rtw.append(r_tw)
        self.phot_batch_weights = tuple(_rtw)

        if not fastphot:
            self.wavelen = np.sum([len(w) for w in self.data['wave']])

            # get preprocessing data to accelerate resampling
            rspre = [ trapz_rebin_pre(w) for w in self.data['wave'] ]
            self.spec_pre = tuple(rspre)


    def get_zfactors(self, igm, ztemplatewave, redshift, dluminosity):
        """Cache the redshift-dependent flux scaling factors including IGM attenuation.

        Parameters
        ----------
        igm : :class:`fastspecfit.igm.Inoue14`
            IGM attenuation model.
        ztemplatewave : :class:`numpy.ndarray`
            Redshifted template wavelength array in Angstroms.
        redshift : float
            Object redshift.
        dluminosity : float
            Luminosity distance in Mpc.

        Returns
        -------
        :class:`numpy.ndarray`
            Combined flux scaling factors.

        """
        T = igm.full_IGM(redshift, ztemplatewave)
        T *= self.fluxnorm * self.massnorm * (10. / (1e6 * dluminosity))**2 / (1. + redshift)

        return T

    @staticmethod
    def _younger_than_universe(age, tuniv, agepad=0.5):
        """Return the indices of the templates younger than the age of the universe
        (plus an agepadding amount) at the given redshift. age in yr, agepad and
        tuniv in Gyr

        """
        return np.where(age <= 1e9 * (agepad + tuniv))[0]


    @staticmethod
    def smooth_continuum(wave, flux, ivar, linemask, camerapix,
                         uniqueid=0, smooth_knot_spacing=SMOOTH_KNOT_SPACING,
                         clip_sigma=3., maxiter=5, nminpix=15, nmaskpix=9,
                         flux_monte=None, debug_plots=False, return_stats=False,
                         overlap_ivar=None, overlap_sigma=None):
        """Build a smooth, nonparametric continuum spectrum.

        Fit an inverse-variance weighted cubic B-spline with (approximately)
        uniformly spaced knots to the unmasked pixels of each camera,
        iteratively rejecting outliers. The flexibility of the model is set
        by ``smooth_knot_spacing`` alone; it does not depend on the
        signal-to-noise ratio of the spectrum.

        A run of unmasked pixels at either end of a camera is not used if it
        is shorter than the masked region which separates it from the rest of
        the spectrum; the model is held constant beyond the first and last
        pixel which is used.

        However, if ``overlap_ivar`` is given, then wherever the end of one camera
        or the start of the next is not used, the model is instead a straight line
        across this gap, plus the difference between the cameras in the wavelengths
        which they have in common (see :func:`camera_offset`). So, the only jumps
        between cameras are from the flux calibration. This is done by fitting each
        spline a second time, to the unmasked pixels and the straight lines.

        The Monte Carlo realizations of the spectrum (``flux_monte``), if any,
        are fit using the pixels and knots of the final fit to ``flux``, i.e.,
        without rejecting outliers again. The fit is then linear in the flux,
        so all the realizations of a camera are fit at once.

        Parameters
        ----------
        wave : :class:`numpy.ndarray`
            Observed-frame wavelength array in Angstroms.
        flux : :class:`numpy.ndarray`
            Spectrum corresponding to ``wave``.
        ivar : :class:`numpy.ndarray`
            Inverse variance spectrum corresponding to ``flux``.
        linemask : :class:`numpy.ndarray` of bool
            Boolean mask where ``True`` marks pixels possibly affected by
            emission lines.
        camerapix : array-like
            Per-camera start/end pixel index pairs.
        uniqueid : int or str, optional
            Object identifier used in debug plot filenames.
        smooth_knot_spacing : float, optional
            Approximate spacing of the spline knots in Angstroms. Defaults to
            :data:`~fastspecfit.util.SMOOTH_KNOT_SPACING`.
        clip_sigma : float, optional
            Sigma threshold for iterative outlier rejection. Defaults to 3.
        maxiter : int, optional
            Maximum number of fitting iterations. Defaults to 5.
        nminpix : int, optional
            Minimum number of unmasked pixels required between adjacent
            knots (and per camera). Defaults to 15.
        nmaskpix : int, optional
            Number of pixels to mask at each camera edge. Defaults to 9.
        flux_monte : :class:`numpy.ndarray` or None, optional
            Monte Carlo realizations of ``flux``, ``[nmonte, npix]``.
        debug_plots : bool, optional
            If ``True``, write a QA plot to the current directory.
        return_stats : bool, optional
            If ``True``, also return per-camera statistics of the fit.
            Defaults to ``False``.
        overlap_ivar : :class:`numpy.ndarray` or None, optional
            Inverse variance spectrum which includes the pixels with emission
            lines or absorption. If given, connect adjacent cameras.
        overlap_sigma : :class:`numpy.ndarray` or None, optional
            Typical size of a calibration difference between cameras; needed
            with ``overlap_ivar``.

        Returns
        -------
        smoothcontinuum : :class:`numpy.ndarray`
            Smooth continuum spectrum that can be subtracted from ``flux``
            to produce a pure emission-line spectrum.
        smoothcontinuum_monte : :class:`numpy.ndarray`
            Only returned if ``flux_monte`` is given. Smooth continuum of each
            realization, ``[nmonte, npix]``.
        stats : :class:`dict`
            Only returned if ``return_stats=True``. One element per camera:
            ``dchi2``, the chi2 of the pixels used in the final spline fit
            without minus with the smooth continuum (non-negative), and
            ``ndof``, the number of spline coefficients. Both are zero for a
            camera without a smooth continuum (e.g., too few unmasked pixels).
            Also ``knots`` and ``coeff``, lists of the knots and coefficients
            of each camera (see :func:`eval_smooth_continuum`), which are empty
            for a camera without a smooth continuum.

        """
        from scipy.interpolate import make_lsq_spline

        npix = len(wave)
        if len(linemask) != npix:
            errmsg = 'Linemask must have the same number of pixels as the input spectrum.'
            log.critical(errmsg)
            raise ValueError(errmsg)

        if smooth_knot_spacing <= 0.:
            errmsg = f'smooth_knot_spacing must be positive; got {smooth_knot_spacing} [{uniqueid}].'
            log.critical(errmsg)
            raise ValueError(errmsg)

        degree = 3 # cubic
        nodata = (flux == 0.) & (ivar == 0.)


        def _trim_ends(good):
            # Drop a run of unmasked pixels at either end of the camera if it
            # is shorter than the masked region which separates it from the
            # rest of the spectrum (e.g., a broad emission line near the end
            # of the camera). Otherwise, those few (and usually noisy) pixels
            # alone set the value of the spline at its clamped end, and the
            # spline swings across the masked region to reach them.
            good = good.copy()
            for _ in range(2): # blue end, then red end
                while True:
                    I = np.flatnonzero(good)
                    gaps = np.flatnonzero(np.diff(I) > 1)
                    if len(gaps) == 0:
                        break
                    nrun = gaps[0] + 1                       # pixels in the end run
                    ngap = I[gaps[0] + 1] - I[gaps[0]] - 1   # masked pixels beyond it
                    if nrun >= ngap:
                        break
                    good[I[:nrun]] = False
                good = good[::-1]
            return good


        def _smooth_percamera(camwave, camflux, camivar, camlinemask, camnodata, camflux_monte=None, bridge=None):
            # The pixels in bridge, if any, are not data, so do not use them to
            # reject outliers or for the statistics.

            smoothflux = np.zeros_like(camflux)
            if camflux_monte is None:
                smoothflux_monte = None
            else:
                smoothflux_monte = np.zeros_like(camflux_monte)
            rejected = np.zeros(len(camflux), bool)
            knotwave, knotflux, splcoeff = np.array([]), np.array([]), np.array([])
            dchi2, ndof = 0., 0 # no smooth continuum

            # Mask nmaskpix (presumably noisy) pixels from the edge
            # of each per-camera spectrum.
            cammask = (camlinemask | (camivar <= 0.))
            cammask[:nmaskpix] = True
            cammask[-nmaskpix:] = True
            good = _trim_ends(np.logical_not(cammask))

            data = good
            if bridge is not None:
                data = good & ~bridge
                good = good | bridge

            # corner case for very wacky spectra
            if np.sum(data) < nminpix:
                return knotwave, knotflux, splcoeff, smoothflux, smoothflux_monte, rejected, dchi2, ndof

            # The knots depend on the mask but not on the flux, so they are
            # the same for every Monte Carlo realization.
            minwave, maxwave = camwave[good][[0, -1]]
            nknot = n_smooth_knots(minwave, maxwave, smooth_knot_spacing)
            allknots = np.linspace(minwave, maxwave, nknot)[1:-1]

            def _prune_knots(fitwave):
                # Drop knots until there are at least nminpix pixels between
                # adjacent knots; the spline then bridges any masked region
                # (e.g., a broad emission line) with a single polynomial piece.
                counts = np.histogram(fitwave, bins=np.hstack((minwave, allknots, maxwave)))[0]
                keep, npix = [], 0
                for iknot in range(len(allknots)):
                    npix += counts[iknot]
                    if npix >= nminpix:
                        keep.append(iknot)
                        npix = 0
                if (npix + counts[-1]) < nminpix and len(keep) > 0:
                    keep.pop()
                return allknots[keep]

            camistd = np.sqrt(camivar)
            fitmask = good.copy()
            spl = None
            for _ in range(maxiter):
                usedmask = fitmask # pixels of the most recent fit
                knots = _prune_knots(camwave[fitmask])
                allt = np.hstack((np.repeat(minwave, degree + 1), knots,
                                  np.repeat(maxwave, degree + 1)))
                try:
                    spl = make_lsq_spline(camwave[fitmask], camflux[fitmask], allt,
                                          k=degree, w=camistd[fitmask])
                except (ValueError, np.linalg.LinAlgError):
                    log.warning(f'Smooth-continuum spline fit failed [{uniqueid}].')
                    return knotwave, knotflux, splcoeff, smoothflux, smoothflux_monte, rejected, dchi2, ndof

                # Reject outliers using a robust estimate of the scatter,
                # which can exceed unity when the residuals are dominated by
                # template mismatch rather than noise.
                chi = np.zeros_like(camflux)
                chi[good] = (camflux[good] - spl(camwave[good])) * camistd[good]
                clo, chi_hi = quantile(chi[data], (0.25, 0.75))
                sig = (chi_hi - clo) / 1.349 # robust sigma
                if sig <= 0.:
                    break

                newfitmask = good & (np.abs(chi) < clip_sigma * sig)
                if np.sum(newfitmask) < nminpix or np.all(newfitmask == fitmask):
                    break
                fitmask = newfitmask

            # Evaluate on the original wavelength vector, with constant
            # extrapolation.
            smoothflux = eval_smooth_continuum(camwave, np.hstack((minwave, knots, maxwave)), spl.c)
            if not np.all(np.isfinite(smoothflux)):
                log.warning(f'Smooth-continuum spline is not finite [{uniqueid}].')
                return knotwave, knotflux, splcoeff, np.zeros_like(camflux), smoothflux_monte, rejected, dchi2, ndof

            # very important! (gaps in the data, even if they are bridged)
            camgaps = camnodata
            smoothflux[camgaps] = 0.

            # Fit all the realizations at once, using the pixels and knots of
            # the final fit (i.e., without rejecting outliers again).
            if camflux_monte is not None:
                try:
                    spl_monte = make_lsq_spline(camwave[usedmask], camflux_monte[:, usedmask].T,
                                                allt, k=degree, w=camistd[usedmask])
                except (ValueError, np.linalg.LinAlgError):
                    log.warning(f'Smooth-continuum spline fit of the realizations failed [{uniqueid}].')
                else:
                    # scipy is much faster for many realizations, which are not stored
                    smoothflux_monte = spl_monte(np.clip(camwave, minwave, maxwave)).T
                    smoothflux_monte[:, camgaps] = 0.
                    # no smooth continuum for a realization which is not finite
                    smoothflux_monte[~np.all(np.isfinite(smoothflux_monte), axis=1), :] = 0.

            knotwave = np.hstack((minwave, knots, maxwave))
            knotflux = spl(knotwave)
            splcoeff = spl.c

            # outliers rejected from the final fit (for the QA)
            rejected = data & ~usedmask
            usedmask = usedmask & data

            # Decrease in chi2 due to the smooth continuum over the pixels
            # of the final fit, and the number of spline coefficients. The
            # spline minimizes the chi2 of these pixels, so the decrease
            # cannot be negative (other than from round-off).
            chi_without = camflux[usedmask] * camistd[usedmask]
            chi_with = (camflux[usedmask] - spl(camwave[usedmask])) * camistd[usedmask]
            with np.errstate(over='ignore', invalid='ignore'):
                dchi2 = np.sum(chi_without**2) - np.sum(chi_with**2)
            # guard against round-off and against overflowing float32
            if not (0. < dchi2 < F32MAX):
                dchi2 = 0.
            ndof = len(knots) + degree + 1

            return knotwave, knotflux, splcoeff, smoothflux, smoothflux_monte, rejected, dchi2, ndof

        def _connect_cameras():
            """Fluxes, inverse variances, and realizations with a straight line in
            the gaps between cameras, and the pixels where these are."""
            newflux, newivar = flux.copy(), ivar.copy()
            newflux_monte = None if flux_monte is None else flux_monte.copy()
            bridge = np.zeros(npix, bool)

            fits = [_smooth_percamera(wave[ss:ee], flux[ss:ee], ivar[ss:ee], linemask[ss:ee],
                                      nodata[ss:ee], None if flux_monte is None else flux_monte[:, ss:ee])
                    for ss, ee in camerapix]

            for icam in range(len(camerapix) - 1):
                (knots1, _, coeff1, _, monte1, *_), (knots2, _, coeff2, _, monte2, *_) = fits[icam:icam+2]
                if len(knots1) == 0 or len(knots2) == 0:
                    continue # no smooth continuum
                # last pixel used in this camera and first one in the next
                lo, hi = knots1[-1], knots2[0]
                if lo >= hi:
                    continue
                pix1, pix2, weights = camera_offset(wave, flux, overlap_ivar, overlap_sigma, camerapix, icam,
                                                     uniqueid=uniqueid)
                if weights is None:
                    continue

                (s1, e1), (s2, e2) = camerapix[icam], camerapix[icam+1]
                gap1 = s1 + np.flatnonzero(wave[s1:e1] > lo)
                gap2 = s2 + np.flatnonzero(wave[s2:e2] < hi)

                def _bridge(outflux, influx, start, end):
                    # start and end are the values of the splines at each end
                    offset = influx[..., pix1] @ weights - influx[..., pix2] @ weights
                    for pix, shift in ((gap1, 0.), (gap2, offset)):
                        x = np.clip((wave[pix] - lo) / (hi - lo), 0., 1.)
                        outflux[..., pix] = (np.multiply.outer(start, 1. - x) + np.multiply.outer(end + offset, x) -
                                             np.multiply.outer(shift, np.ones(len(x))))

                _bridge(newflux, flux, coeff1[-1], coeff2[0])
                if flux_monte is not None:
                    ilo = np.searchsorted(wave[s1:e1], lo)
                    ihi = np.searchsorted(wave[s2:e2], hi)
                    _bridge(newflux_monte, flux_monte, monte1[:, ilo], monte2[:, ihi])

                for pix, (ss, ee) in ((gap1, (s1, e1)), (gap2, (s2, e2))):
                    bridge[pix] = True
                    newivar[pix] = np.median(ivar[ss:ee][ivar[ss:ee] > 0.]) # same weight as the data
            return newflux, newivar, newflux_monte, bridge


        bridge = None
        if overlap_ivar is not None and len(camerapix) > 1:
            fitflux, fitivar, fitflux_monte, bridge = _connect_cameras()
        if bridge is None or not np.any(bridge):
            fitflux, fitivar, fitflux_monte = flux, ivar, flux_monte
            bridge = np.zeros(npix, bool)

        ncam = len(camerapix)
        stats = {'dchi2': np.zeros(ncam), 'ndof': np.zeros(ncam, int), 'knots': [], 'coeff': []}

        smooth_wave, smooth_flux, smoothcontinuum, smoothcontinuum_monte, rejected = [], [], [], [], []
        for icam, (ss, ee) in enumerate(camerapix):
            (smooth_wave1, smooth_flux1, smooth_coeff1, smoothcontinuum1, smoothcontinuum_monte1, rejected1,
             stats['dchi2'][icam], stats['ndof'][icam]) = _smooth_percamera(
                 wave[ss:ee], fitflux[ss:ee], fitivar[ss:ee], linemask[ss:ee],
                 nodata[ss:ee], None if flux_monte is None else fitflux_monte[:, ss:ee], bridge=bridge[ss:ee])
            stats['knots'].append(smooth_wave1)
            stats['coeff'].append(smooth_coeff1)
            smooth_wave.append(smooth_wave1)
            smooth_flux.append(smooth_flux1)
            smoothcontinuum.append(smoothcontinuum1)
            smoothcontinuum_monte.append(smoothcontinuum_monte1)
            rejected.append(rejected1)
        smooth_wave = np.hstack(smooth_wave)
        smooth_flux = np.hstack(smooth_flux)
        smoothcontinuum = np.hstack(smoothcontinuum)
        rejected = np.hstack(rejected)
        if flux_monte is not None:
            smoothcontinuum_monte = np.hstack(smoothcontinuum_monte)

        # Optional QA.
        if debug_plots:
            import numpy.ma as ma
            import matplotlib.pyplot as plt
            import seaborn as sns

            pngfile = f'qa-smooth-continuum-{uniqueid}.png'
            sns.set(context='talk', style='ticks', font_scale=0.7)

            resid = flux - smoothcontinuum
            noise = np.ptp(quantile(resid[~linemask], (0.25, 0.75))) / 1.349 # robust sigma

            labeled = set()
            def _label(label):
                # label each component once
                if label in labeled:
                    return None
                labeled.add(label)
                return label

            fig, ax = plt.subplots(2, 1, figsize=(7, 7), sharex=True)

            # Plot camera-by-camera, since the wavelengths of adjacent
            # cameras overlap.
            for ss, ee in camerapix:
                camwave = wave[ss:ee] / 1e4
                msk = ma.array(linemask[ss:ee], mask=linemask[ss:ee])
                for clumps, color, alpha, label in [
                        (ma.clump_unmasked(msk), 'grey', 0.5, 'Unmasked Flux'),
                        (ma.clump_masked(msk), 'blue', 0.3, 'Masked Flux')]:
                    for clump in clumps:
                        ax[0].plot(camwave[clump], flux[ss:ee][clump], color=color,
                                   alpha=alpha, lw=0.5, label=_label(label))
                        ax[1].plot(camwave[clump], resid[ss:ee][clump], color=color,
                                   alpha=alpha, lw=0.5)
            if np.any(rejected):
                ax[0].scatter(wave[rejected] / 1e4, flux[rejected], color='k', marker='x',
                              s=10, lw=0.5, zorder=2, label='Rejected Pixels')
                ax[1].scatter(wave[rejected] / 1e4, resid[rejected], color='k', marker='x',
                              s=10, lw=0.5, zorder=2)
            ax[0].scatter(smooth_wave / 1e4, smooth_flux, edgecolor='k', color='orange',
                          marker='s', alpha=0.8, s=20, zorder=3,
                          label='Knots')
            for ss, ee in camerapix:
                ax[0].plot(wave[ss:ee] / 1e4, smoothcontinuum[ss:ee], color='red',
                           zorder=4, ls='-', lw=2, alpha=0.6, label=_label('Smooth Model'))

            ax[0].set_ylim(np.min((-5. * noise, quantile(flux, 0.05))),
                           np.max((5. * noise, 1.5 * quantile(flux, 0.975))))
            ax[0].set_ylabel('Continuum-subtracted Flux\n' + \
                             r'$(10^{-17}~{\rm erg}~{\rm s}^{-1}~{\rm cm}^{-2}~\AA^{-1})$')
            leg = ax[0].legend(fontsize=7, loc='upper left', ncol=3, columnspacing=1.,
                               handletextpad=0.4, borderpad=0.3, labelspacing=0.3)
            for line in leg.get_lines():
                line.set_linewidth(2)

            ax[1].axhline(y=0, color='k', ls='--', lw=2)
            ax[1].set_ylim(np.min((-5. * noise, quantile(resid, 0.05))),
                           np.max((5. * noise, 1.5 * quantile(resid, 0.975))))
            ax[1].set_xlabel(r'Observed-frame Wavelength ($\mu$m)')
            ax[1].set_ylabel('Residual Flux\n' + r'$(10^{-17}~{\rm erg}~{\rm s}^{-1}~{\rm cm}^{-2}~\AA^{-1})$')
            #ax[1].legend(fontsize=10)

            ax[0].set_title(f'Smooth Continuum: {uniqueid}')
            fig.tight_layout()
            fig.savefig(pngfile)#, bbox_inches='tight')
            plt.close()
            log.info(f'Wrote {pngfile}')

        out = (smoothcontinuum, )
        if flux_monte is not None:
            out += (smoothcontinuum_monte, )
        if return_stats:
            out += (stats, )

        return out[0] if len(out) == 1 else out


    @staticmethod
    def lums_keys():
        """Return rest-frame luminosity output keys and reference wavelengths.

        Returns
        -------
        keys : tuple of str
            Output column names for rest-frame luminosities.
        waves : tuple of float
            Corresponding rest-frame reference wavelengths in Angstroms.

        """
        keys = ('LOGL_1450', 'LOGLNU_1500', 'LOGL_1700',
                'LOGLNU_2800', 'LOGL_3000', 'LOGL_5100')
        waves = (1450., 1500., 1700., 2800., 3000., 5100.)
        return keys, waves


    @staticmethod
    def cfluxes_keys():
        """Return observed-frame continuum flux output keys and reference wavelengths.

        Returns
        -------
        keys : tuple of str
            Output column names for continuum fluxes.
        waves : tuple of float
            Corresponding rest-frame reference wavelengths in Angstroms.

        """
        keys = ('FLYA_1215_CONT', 'FOII_3727_CONT', 'FHBETA_CONT',
                'FOIII_5007_CONT', 'FHALPHA_CONT')
        waves = (1215.67, 3728.48, 4862.71, 5008.24, 6564.6)
        return keys, waves


    def continuum_fluxes(self, continuum, uniqueid=0, width1=50., width2=100.,
                         debug_plots=False):
        """Compute rest-frame luminosities and observed-frame continuum fluxes.

        Parameters
        ----------
        continuum : :class:`numpy.ndarray`
            Best-fit stellar continuum model at the native template wavelengths.
        uniqueid : int or str, optional
            Object identifier used in debug plot filenames.
        width1 : float, optional
            Inner half-width in Angstroms for continuum measurement. Defaults to 50.
        width2 : float, optional
            Outer half-width in Angstroms for continuum measurement. Defaults to 100.
        debug_plots : bool, optional
            If ``True``, write a QA plot to the current directory.

        Returns
        -------
        lums : :class:`numpy.ndarray`
            Rest-frame luminosities at the wavelengths defined by :func:`lums_keys`.
        cfluxes : :class:`numpy.ndarray`
            Observed-frame continuum fluxes at the wavelengths defined by
            :func:`cfluxes_keys`.

        """
        llabels, lcwaves = self.lums_keys()
        flabels, fcwaves = self.cfluxes_keys()

        lums = np.zeros(len(lcwaves))
        cfluxes = np.zeros(len(fcwaves))

        redshift = self.data['redshift']
        if redshift <= 0.0:
            log.warning(f'Input redshift not defined, zero, or negative [{self.data["uniqueid"]}].')
            return lums, cfluxes

        templatewave = self.templates.wave

        # compute the model continuum flux at 1500 and 2800 A (to facilitate UV
        # luminosity-based SFRs) and at the positions of strong nebular emission
        # lines [OII], Hbeta, [OIII], and Halpha
        dlum = self.data['dluminosity']
        dfactor = (1. + redshift) * 4. * np.pi * (3.08567758e24 * dlum)**2 / self.fluxnorm

        for ilum, (cwave, label) in enumerate(zip(lcwaves, llabels)):
            cflux = local_continuum(templatewave, continuum, cwave, width1, width2, False)[0] * dfactor # [monochromatic luminosity in erg/s/A]

            if 'LOGL_' in label:
                norm = 1e10
                cflux *= cwave / 3.846e33 / norm # [luminosity in 10**10 L_sun]
            else:
                # Convert the UV fluxes to rest-frame luminosity in erg/s/Hz. This
                # luminosity can be converted into a SFR using, e.g., Kennicutt+98,
                # SFR=1.4e-28 * L_UV
                norm = 1e28
                cflux *= cwave**2 / (C_LIGHT * 1e13) / norm # [monochromatic luminosity in 10**(-28) erg/s/Hz]

            if cflux > 0.:
                lums[ilum] = np.log10(cflux) # * u.erg/(u.second*u.Hz)

        for icflux, (cwave, label) in enumerate(zip(fcwaves, flabels)):
            if 'FLYA' in label or 'FHBETA' in label or 'FHALPHA' in label:
                ignore_core = True
            else:
                ignore_core = False
            cfluxes[icflux], _ = local_continuum(templatewave, continuum, cwave, width1, width2, ignore_core)

        # simple QA
        if debug_plots:
            import matplotlib.pyplot as plt
            import seaborn as sns

            pngfile = f'qa-continuum-fluxes-{uniqueid}.png'
            sns.set(context='talk', style='ticks', font_scale=0.6)

            templatewave = self.templates.wave

            labels = np.hstack((llabels, flabels))
            cwaves = np.hstack((lcwaves, fcwaves))
            ncwaves = len(cwaves)

            ncols = 3
            nrows = int(np.ceil(ncwaves / ncols))

            fig, ax = plt.subplots(nrows, ncols, figsize=(3*ncols, 2*nrows))
            for iwave, (cwave, label, xx) in enumerate(zip(cwaves, labels, ax.flat)):
                lo = np.searchsorted(templatewave, cwave - width1, 'right')
                hi = np.searchsorted(templatewave, cwave + width1, 'left')
                lo2 = np.searchsorted(templatewave, cwave - width2, 'right')
                hi2 = np.searchsorted(templatewave, cwave + width2, 'left')
                lo3 = np.searchsorted(templatewave, cwave - 300., 'right')
                hi3 = np.searchsorted(templatewave, cwave + 300., 'left')

                if 'FLYA' in label or 'FHBETA' in label or 'FHALPHA' in label:
                    ignore_core = True
                else:
                    ignore_core = False
                cflux, slope = local_continuum(templatewave, continuum, cwave, width1, width2, ignore_core)

                xx.plot(templatewave[lo3:hi3] / 1e4, continuum[lo3:hi3])
                xx.plot(templatewave[lo2:hi2] / 1e4, cflux + slope * (templatewave[lo2:hi2] - cwave),
                        color='k', lw=2, ls='-')
                xx.axvline(x=(cwave - width1)  / 1e4, lw=1, ls='--', color='k')
                xx.axvline(x=(cwave + width1) / 1e4, lw=1, ls='--', color='k')
                xx.axvline(x=(cwave - width2)  / 1e4, lw=1, ls='-', color='k')
                xx.axvline(x=(cwave + width2) / 1e4, lw=1, ls='-', color='k')
                xx.axhline(y=cflux, lw=2, ls='-', color='k')
                xx.axvline(x=cwave, lw=2, ls='-', color='k')
                xx.scatter([cwave / 1e4] * 2, [cflux] * 2, zorder=10, marker='s',
                           color='red', edgecolor='k', s=70)
                xx.set_xlim(templatewave[lo3] / 1e4, templatewave[hi3] / 1e4)
                xx.set_ylim(min(continuum[lo2:hi2]) * 0.9, max(continuum[lo2:hi2]) * 1.1)
                xx.text(0.05, 0.9, label, ha='left', va='center',
                        transform=xx.transAxes, fontsize=8)

            for rem in range(iwave+1, ncols*nrows):
                ax.flat[rem].axis('off')

            ulpos = ax[0, 0].get_position()
            urpos = ax[0, -1].get_position()
            llpos = ax[-1, 0].get_position()
            lrpos = ax[-1, -1].get_position()
            dxlabel = 0.07
            bottom = 0.11
            top = 0.9
            dytitle = 0.06

            xpos = (lrpos.x1 - llpos.x0) / 2. + llpos.x0
            ypos = llpos.y0 - dxlabel
            fig.text(xpos, ypos, r'Observed-frame Wavelength ($\mu$m)',
                     ha='center', va='center')

            xpos = ulpos.x0 - 0.09
            ypos = (ulpos.y1 - llpos.y0) / 2. + llpos.y0
            fig.text(xpos, ypos, r'$F_{\lambda}\ (10^{-17}~{\rm erg}~{\rm s}^{-1}~{\rm cm}^{-2}~\AA^{-1})$',
                     ha='center', va='center', rotation=90)

            xpos = (urpos.x1 - ulpos.x0) / 2. + ulpos.x0
            ypos = ulpos.y1 + dytitle
            fig.text(xpos, ypos, f'Continuum Fluxes: {uniqueid}', ha='center', va='center')

            fig.subplots_adjust(left=0.1, right=0.97, bottom=bottom, top=top, wspace=0.23, hspace=0.3)
            fig.savefig(pngfile)#, bbox_inches='tight')
            plt.close()

        return lums, cfluxes


    # kept here because they are part of the documented Python API
    attenuate = staticmethod(attenuate)
    attenuate_nodust = staticmethod(attenuate_nodust)


    def stellar_component(self, templateflux, dust_emission=True):
        """Stellar continuum of this object, for a given set of templates.

        Parameters
        ----------
        templateflux : :class:`numpy.ndarray` [ntemplates, npix]
            Rest-frame templates, already convolved to the velocity dispersion.
        dust_emission : :class:`bool`
            Include the dust emission, which conserves energy.

        Returns
        -------
        :class:`fastspecfit.components.StellarContinuum`

        """
        templates = self.templates
        return StellarContinuum(
            templateflux, templates.wave, templates.dust_klambda, self.zfactors,
            dustflux=templates.dustflux if dust_emission else None)


    def build_stellar_continuum(self, templateflux, templatecoeff,
                                tauv, vdisp=None,
                                dust_emission=True, dust_slope=DUST_SLOPE):

        """Build a stellar continuum model.

        Parameters
        ----------
        templateflux : :class:`numpy.ndarray` [ntemplates, npix]
            Rest-frame, native-resolution template spectra corresponding to
            `templatewave`.
        templatecoeff : :class:`numpy.ndarray` [ntemplates]
            Column vector of positive coefficients corresponding to each
            template.
        tauv : :class:`float`
            V-band optical depth, tau(V).
        vdisp : :class:`float`
            Velocity dispersion in km/s. If `None`, do not convolve to the
            specified velocity dispersion (usually because `templateflux` has
            already been smoothed to some nominal value).
        dust_emission : :class:`bool`
            Model impact of infrared dust emission spectrum. Energy-balance is used
            to compute the normalization of this spectrum.
        dust_slope : :class:`float`
            Power-law slope of the dust attenuation curve.

        Returns
        -------
        contmodel : :class:`numpy.ndarray` [npix]
            Full-wavelength, native-resolution, observed-frame model spectrum.

        """
        # Sum the templates before the convolution, which is slow.
        if vdisp is not None:
            templateflux = self.templates.convolve_vdisp(templatecoeff.dot(templateflux), vdisp)[np.newaxis, :]
            templatecoeff = np.ones(1)

        return self.stellar_component(templateflux, dust_emission).model(templatecoeff, tauv, dust_slope)


    def continuum_to_spectroscopy(self, contmodel, interp=False):
        """
        Synthesize spectroscopy from a continuum model.

        Parameters
        ----------
        contmodel : :class:`numpy.ndarray` [npix]
            Full-wavelength, native-resolution, observed-frame model spectrum.
        interp : :class:`bool`
            For cosmetic (plotting) purposes, interpolate over masked pixels.

        Returns
        -------
        modelflux : :class:`numpy.ndarray` [nwave]
            Observed-frame model spectrum at the instrumental resolution and
            wavelength sampling given by `specres` and `specwave`.

        """
        camerapix = self.data['camerapix']
        specwave = self.data['wave']
        specres = self.data['res']
        specmask = self.data['mask']

        modelflux = np.empty(self.wavelen)

        for icam, (s, e) in enumerate(camerapix):
            resampflux = trapz_rebin(
                self.ztemplatewave, contmodel,
                specwave[icam], pre=self.spec_pre[icam])
            specres[icam].dot(resampflux, out=modelflux[s:e])

            # optionally interpolate the model over masked pixels, for cosmetic
            # purposes
            if interp and np.any(specmask[icam]):
                mask = specmask[icam]
                modelflux[s:e][mask] = np.interp(specwave[icam][mask], specwave[icam][~mask], modelflux[s:e][~mask])

        return modelflux


    def continuum_to_photometry(self, contmodel, filters=None,
                                phottable=False, get_abmag=False):
        """
        Synthesize photometry from a continuum model.

        Parameters
        ----------
        contmodel : :class:`numpy.ndarray` [npix]
            Full-wavelength, native-resolution, observed-frame model spectrum.
        filters : :class:`list` or :class:`speclite.filters.FilterSequence` [nfilt]
            Optionally override the filter curves stored in the `filters`
            attribute of the global Photometry object.
        phottable : :class:`bool`
            Return an :class:`astropy.table.Table` with additional bandpass information.
            Otherwise, return synthesized photometry in f_lambda (10^17 erg/s/cm2/A) units,
            which are used in fitting  Only true for QA.
        get_abmag : :class:`bool`
            Add AB magnitudes to the synthesized photometry table (only
            applies if `phottable=True`. Only used for QA.

        Returns
        -------
        modelphot : :class:`numpy.ndarray` or :class:`astropy.table.Table` [nfilt]
            Synthesized model photometry as an array or a table, depending on
            `phottable`.

        """
        if filters is None:
            filters, effwave, maggies_pre = self.phot_pre
        else:
            effwave = filters.effective_wavelengths.value
            maggies_pre = None

        modelmaggies = Photometry.get_ab_maggies_unchecked(
            filters, contmodel, self.ztemplatewave, pre=maggies_pre)

        if not phottable:
            modelphot = Photometry.get_photflam(modelmaggies, effwave)
        else:
            modelmaggies /= self.fluxnorm
            modelphot = Photometry.parse_photometry(self.phot.bands, modelmaggies, effwave,
                                                    nanomaggies=False, get_abmag=get_abmag)
        return modelphot


    def continuum_to_spectroscopy_batch(self, phi):
        """Apply :meth:`continuum_to_spectroscopy` to all rows of ``phi``.

        Parameters
        ----------
        phi : :class:`numpy.ndarray`, shape (ntemplates, npix)

        Returns
        -------
        out : :class:`numpy.ndarray`, shape (ntemplates, nspec)

        """
        ntemplates = phi.shape[0]
        out = np.empty((ntemplates, self.wavelen))
        for icam, (s, e) in enumerate(self.data['camerapix']):
            ncam = e - s
            resamp  = np.empty((ntemplates, ncam))
            out_cam = np.empty((ntemplates, ncam))
            edges, ibw = self.spec_pre[icam]
            _trapz_rebin_batch(self.ztemplatewave, phi, edges, ibw, resamp)
            self.data['res'][icam].matmat(resamp, out_cam)
            out[:, s:e] = out_cam
        return out


    def continuum_to_photometry_batch(self, phi):
        """Apply :meth:`continuum_to_photometry` to all rows of ``phi``.

        Parameters
        ----------
        phi : :class:`numpy.ndarray`, shape (ntemplates, npix)

        Returns
        -------
        out : :class:`numpy.ndarray`, shape (ntemplates, nphot)

        """
        filters, effwave, maggies_pre = self.phot_pre
        ntemplates = phi.shape[0]
        maggies = np.empty((ntemplates, len(maggies_pre)))
        for ifilt, ((lo, hi, _, idenom), r_tw) in enumerate(
                zip(maggies_pre, self.phot_batch_weights)):
            maggies[:, ifilt] = phi[:, lo:hi] @ r_tw * idenom
        return Photometry.get_photflam(maggies, effwave)


    def fit_stellar_continuum(self, templateflux, tauv_bounds=None, dust_emission=True,
                              objflam=None, objflamistd=None, specflux=None,
                              specistd=None, synthphot=False, synthspec=False,
                              calvec=None):
        """Fit a stellar continuum at fixed velocity dispersion.

        We solve for the V-band optical depth, tau(V), and the non-negative
        template coefficients. The slope of the dust attenuation curve is fixed
        at the nominal value, ``dust_slope``. To fit many realizations of the same object, use
        :class:`ContinuumSolver` directly. To solve for the velocity dispersion,
        see :class:`fastspecfit.vdisp.VdispSolver`.

        Parameters
        ----------
        templateflux : :class:`numpy.ndarray` [ntemplate, npix]
            Grid of input (model) spectra, already convolved to the desired
            velocity dispersion.
        tauv_bounds : :class:`tuple`
            Two-element list of minimum and maximum allowable values of the
            V-band optical depth, tau(V); equal values fix tau(V).
        dust_emission : :class:`bool`
            Model impact of infrared dust emission spectrum. Energy-balance is used
            to compute the normalization of this spectrum.
        objflam: :class: `numpy.ndarray`
            Measured object photometry (used if fitting photometry).
        objflamistd: :class: `numpy.ndarray`
            Sqrt of inverse variance of objflam (used if fitting photometry).
        specflux : :class:`numpy.ndarray` [nwave]
            Observed-frame spectrum in 10**-17 erg/s/cm2/A corresponding to
            `specwave` (used if fitting spectroscopy).
        specistd : :class:`numpy.ndarray` [nwave]
            Sqrt of inverse variance of the observed-frame spectrum
            (used if fitting spectroscopy).
        synthphot: :class:`bool`
            True iff fitting objective includes object photometry.
        synthspec: :class:`bool`
            True iff fitting objective includes observed spectrum.
        calvec : :class:`numpy.ndarray` [nwave] or None
            Correlated uncertainty of the spectrum relative to its per-pixel
            uncertainties; see :func:`whiten_fluxcal`.

        Returns
        -------
        tauv : :class:`float`
            Maximum-likelihood V-band optical depth.
        vdisp : :class:`float`
            Nominal velocity dispersion kernel in km/s.
        templatecoeff : :class:`numpy.ndarray` [ntemplate]
            Column vector of maximum-likelihood template coefficients.
        resid: :class:`numpy.ndarray`
            Vector of residuals at final parameter values.

        """
        solver = ContinuumSolver(
            self, self.stellar_component(templateflux, dust_emission),
            objflamistd=objflamistd if synthphot else None,
            specistd=specistd if synthspec else None,
            calvec=calvec, tauv_bounds=tauv_bounds,
            dust_slope_bounds=(self.dust_slope, self.dust_slope))
        tauv, _, coeff, contmodel, resid = solver.solve(objflam=objflam, specflux=specflux)
        self.optimizer_saved_contmodel = contmodel

        return tauv, self.templates.vdisp_nominal_kernel, coeff, resid


    def stellar_continuum_chi2(self, resid, ncoeff, vdisp_fitted,
                               split=0, ndof_spec=0, ndof_phot=0,
                               tauv_fitted=True, dust_slope_fitted=False):
        """Compute the spectroscopic and/or photometric chi2.

        Parameters
        ----------
        resid : :class:`numpy.ndarray`
            Residual vector from least-squares fitting.
        ncoeff : int
            Number of template coefficients fitted.
        vdisp_fitted : bool
            ``True`` if the velocity dispersion was a free parameter.
        split : int, optional
            Index separating spectroscopic and photometric residuals.
            Defaults to 0.
        ndof_spec : int, optional
            Number of spectroscopic data points. Defaults to 0.
        ndof_phot : int, optional
            Number of photometric data points. Defaults to 0.
        tauv_fitted : bool, optional
            ``True`` if tau(V) was a free parameter. Defaults to ``True``.
        dust_slope_fitted : bool, optional
            ``True`` if the slope of the dust attenuation curve was a free
            parameter. Defaults to ``False``.

        Returns
        -------
        :class:`dict`
            Fit statistics, keyed by the names of the output columns:
            ``CHI2_CONT`` (spectroscopy plus photometry), ``CHI2_PHOT``
            (photometry), ``NDATA_CONT`` and ``NDATA_PHOT`` (number of data
            points), and ``NFREE_CONT`` (number of free parameters).

        """
        resid_spec, resid_phot = resid[:split], resid[split:]
        chi2_spec = resid_spec.dot(resid_spec) if ndof_spec > 0 else 0.
        chi2_phot = resid_phot.dot(resid_phot) if ndof_phot > 0 else 0.

        return {
            'CHI2_CONT': chi2_spec + chi2_phot,
            'CHI2_PHOT': chi2_phot,
            'NDATA_CONT': ndof_spec + ndof_phot,
            'NDATA_PHOT': ndof_phot,
            'NFREE_CONT': ncoeff + int(tauv_fitted) + int(dust_slope_fitted) + int(vdisp_fitted),
        }


    def dust_slope_ivar(self, tauv, tauv_monte, dust_slope_monte):
        """Inverse variance of the slope of the dust attenuation curve.

        Realizations without any attenuation do not constrain the slope.

        Parameters
        ----------
        tauv : float
            Best-fitting tau(V).
        tauv_monte, dust_slope_monte : array-like
            tau(V) and slope of each Monte Carlo realization.

        Returns
        -------
        float
            Zero if the slope is fixed or if there is no attenuation.

        """
        if self.fixed_dust_slope or tauv == 0.:
            return 0.
        slopes = np.where(np.asarray(tauv_monte) > 0., dust_slope_monte, np.nan)
        return monte_ivar(slopes, min_sigma=MIN_SIGMA['stellar']['DUST_SLOPE'], use_std=True)


    @staticmethod
    def realizations(specflux, specivar, objflam, objflamivar, nmonte, rng):
        """Monte Carlo realizations of the spectrum and photometry.

        Parameters
        ----------
        specflux, specivar : :class:`numpy.ndarray` [nspec]
            Spectrum and inverse variance. The inverse variance should not be zero
            in the emission-line mask, because the same realizations are used to
            fit the emission lines.
        objflam, objflamivar : :class:`numpy.ndarray` [nband]
            Photometry and inverse variance.
        nmonte : int
            Number of realizations.
        rng : :class:`numpy.random.Generator`
            Random number generator.

        Returns
        -------
        specflux_monte, objflam_monte : :class:`numpy.ndarray` or None
            Realizations of the spectrum and photometry, or ``None`` if there are
            no realizations or no data. Data with zero inverse variance do not vary.

        """
        if nmonte == 0 or not (np.any(specivar > 0.) or np.any(objflamivar > 0.)):
            return None, None

        def draw(flux, ivar):
            istd = np.sqrt(ivar)
            std = np.zeros_like(istd)
            I = istd > 0.
            std[I] = 1. / istd[I]
            return rng.normal(flux[np.newaxis, :], std[np.newaxis, :], size=(nmonte, len(flux)))

        specflux_monte = draw(specflux, specivar)
        if np.any(objflamivar > 0.):
            objflam_monte = draw(objflam, objflamivar)
        else:
            objflam_monte = np.tile(objflam, (nmonte, 1))
        return specflux_monte, objflam_monte


    def aperture_correction(self, contmodel):
        """Ratio of the observed photometry to a model fit to the spectrum.

        Parameters
        ----------
        contmodel : :class:`numpy.ndarray` [npix]
            Full-wavelength model.

        Returns
        -------
        median_apercorr : float
            Median aperture correction, or 1 if it cannot be measured.
        apercorrs : :class:`numpy.ndarray`
            Aperture correction in each of the ``synth_bands``.

        """
        data, phot = self.data, self.phot

        apercorrs = np.ones(len(phot.synth_bands))
        median_apercorr = 1.

        if not np.any(data['bands_to_fit']):
            log.info('Skipping aperture correction since no bands were fit.')
        elif np.any(contmodel != 0.):
            sedflam = self.continuum_to_photometry(
                contmodel, filters=phot.synth_filters[data['photsys']])

            I = np.isin(data['photometry']['band'], phot.synth_bands)
            objflam_aper = self.fluxnorm * data['photometry'][I]['flam'].value

            I = ((objflam_aper > 0.) & (sedflam > 0.))
            if np.any(I):
                apercorrs[I] = objflam_aper[I] / sedflam[I]

            I = (apercorrs > 0.)
            if np.any(I):
                median_apercorr = median(apercorrs[I])

                if median_apercorr <= 0.:
                    log.warning(f'Aperture correction not well-defined [{data["uniqueid"]}]; adopting 1.0.')
                    median_apercorr = 1.
                else:
                    log.info(f'Median aperture correction {median_apercorr:.3f} ' + \
                             f'[{np.min(apercorrs):.3f}-{np.max(apercorrs):.3f}].')

        return median_apercorr, apercorrs


    def fluxcal_error(self, contmodel, fluxcal_uncertainty):
        """Correlated (one-sigma) uncertainty of the flux calibration.

        This is a tilt which is linear in log-wavelength; see
        :func:`continuum_fastspec`. It is scaled to a model, not the data, which
        would bias the fit.

        Parameters
        ----------
        contmodel : :class:`numpy.ndarray` [npix]
            Full-wavelength model.
        fluxcal_uncertainty : float
            Fractional uncertainty at either end of the spectrum.

        Returns
        -------
        :class:`numpy.ndarray` [nspec]
            Flux uncertainty, which is zero for pixels without data.

        """
        specwave = np.hstack(self.data['wave'])
        minwave, maxwave = FLUXCAL_WAVE
        tilt = 2. * np.log(specwave / np.sqrt(minwave * maxwave)) / np.log(maxwave / minwave)
        calerr = fluxcal_uncertainty * tilt * self.continuum_to_spectroscopy(contmodel)
        calerr[np.hstack(self.data['ivar']) == 0.] = 0.
        return calerr


    def no_smooth_continuum(self):
        """Output of :meth:`residual_continuum` without a smooth continuum."""
        ncam = len(self.data['camerapix'])
        stats = {'dchi2': np.zeros(ncam), 'ndof': np.zeros(ncam, int), 'rms': np.zeros(ncam),
                 'knots': [np.array([])] * ncam, 'coeff': [np.array([])] * ncam}
        return np.zeros(sum(map(len, self.data['wave']))), None, stats


    def residual_continuum(self, continuummodel, apercorr, specflux_monte=None,
                           continuummodel_monte=None, smooth_knot_spacing=SMOOTH_KNOT_SPACING,
                           absorbed=None, connect_cameras=False, debug_plots=False):
        """Fit the smooth continuum to the residuals of the continuum model.

        Parameters
        ----------
        continuummodel : :class:`numpy.ndarray` [nspec]
            Continuum model without emission lines, multiplied by the aperture
            correction.
        apercorr : float
            Aperture correction.
        specflux_monte, continuummodel_monte : :class:`numpy.ndarray` [nmonte, nspec] or None, optional
            Realizations of the spectrum and their continuum models. They are also
            fitted, so that the uncertainty of the smooth continuum is propagated
            into the emission-line fitting.
        smooth_knot_spacing : float, optional
            Approximate knot spacing in Angstroms.
        absorbed : :class:`numpy.ndarray` [nspec] of bool or None, optional
            Additional pixels to mask; see :func:`find_absorption`.
        connect_cameras : bool, optional
            If ``True``, only allow jumps between cameras which are from the flux
            calibration; see :meth:`smooth_continuum`.
        debug_plots : bool, optional
            If ``True``, write a QA plot to the current directory.

        Returns
        -------
        smoothcontinuum : :class:`numpy.ndarray` [nspec]
            Smooth continuum, multiplied by the aperture correction.
        smoothcontinuum_monte : :class:`numpy.ndarray` [nmonte, nspec] or None
            Smooth continuum of each realization.
        smoothstats : dict
            Properties of the smooth continuum in each camera; all zero for a
            camera without one.

        """
        data = self.data
        specwave = np.hstack(data['wave'])
        specflux = np.hstack(data['flux'])
        specivar_nolinemask = np.hstack(data['ivar'])
        linemask = np.hstack(data['linemask'])
        specivar = specivar_nolinemask * np.logical_not(linemask)
        gaps = ((specflux == 0.) & (specivar == 0.))
        if absorbed is not None:
            linemask = linemask | absorbed
            specivar = specivar * np.logical_not(absorbed)

        _, _, smoothstats = self.no_smooth_continuum()

        # Need to be careful we don't pass a large negative residual where
        # there are gaps in the data.
        residuals = specflux * apercorr - continuummodel
        residuals[gaps] = 0.

        if specflux_monte is not None:
            residuals_monte = specflux_monte * apercorr - continuummodel_monte
            residuals_monte[:, gaps] = 0.
        else:
            residuals_monte = None

        overlap = {}
        if connect_cameras:
            overlap = {'overlap_ivar': specivar_nolinemask / apercorr**2,
                       'overlap_sigma': CAMERA_OFFSET * np.abs(continuummodel)}

        out = self.smooth_continuum(
            specwave, residuals, specivar / apercorr**2,
            linemask, uniqueid=data['uniqueid'],
            camerapix=data['camerapix'], smooth_knot_spacing=smooth_knot_spacing,
            flux_monte=residuals_monte, debug_plots=debug_plots, return_stats=True, **overlap)

        if residuals_monte is not None:
            smoothcontinuum, smoothcontinuum_monte, stats = out
        else:
            smoothcontinuum, stats = out
            smoothcontinuum_monte = None
        smoothstats['dchi2'][:] = stats['dchi2']
        smoothstats['ndof'][:] = stats['ndof']
        smoothstats['knots'] = stats['knots']
        smoothstats['coeff'] = stats['coeff']

        # RMS of the smooth continuum relative to the median continuum model,
        # over all the pixels with data (including the pixels in the
        # emission-line mask). Only measured if this camera has a smooth
        # continuum and a positive continuum model.
        for icam, (ss, ee) in enumerate(data['camerapix']):
            if smoothstats['ndof'][icam] == 0:
                continue
            I = specivar_nolinemask[ss:ee] > 0.
            if np.count_nonzero(I) > 3:
                norm = median(continuummodel[ss:ee][I])
                if np.isfinite(norm) and norm > 0.:
                    with np.errstate(over='ignore', invalid='ignore'):
                        rms = np.sqrt(np.mean(smoothcontinuum[ss:ee][I]**2)) / norm
                    # a tiny continuum must not overflow float32 [%]
                    if 100. * rms < F32MAX:
                        smoothstats['rms'][icam] = rms

        return smoothcontinuum, smoothcontinuum_monte, smoothstats


class ContinuumSolver(object):
    """Fit one object at fixed velocity dispersion.

    The setup does not depend on the observed fluxes, so it is shared by all the
    Monte Carlo realizations; see :mod:`fastspecfit.varpro`.

    Parameters
    ----------
    CTools : :class:`ContinuumTools`
        Initialized continuum-fitting tools for this object.
    component : :class:`fastspecfit.components.StellarContinuum`
        Continuum model.
    objflamistd : :class:`numpy.ndarray` [nphot] or None, optional
        Square root of the inverse variance of the photometry; ``None`` if
        only fitting spectroscopy.
    specistd : :class:`numpy.ndarray` [nspec] or None, optional
        Square root of the inverse variance of the spectrum; ``None`` if only
        fitting photometry.
    calvec : :class:`numpy.ndarray` [nspec] or None, optional
        Correlated uncertainty of the spectrum relative to its per-pixel
        uncertainties; see :func:`whiten_fluxcal`.
    tauv_bounds, dust_slope_bounds : tuple or None, optional
        Bounds on tau(V) and the slope of the dust attenuation curve; equal
        bounds fix them. Default to the bounds of ``CTools``.

    """
    NSLOPE = 9 # number of nodes for the slope of the attenuation curve

    def __init__(self, CTools, component, objflamistd=None, specistd=None,
                 calvec=None, tauv_bounds=None, dust_slope_bounds=None):
        if objflamistd is None and specistd is None:
            errmsg = 'Must fit photometry, spectroscopy, or both.'
            log.critical(errmsg)
            raise ValueError(errmsg)

        self.CTools = CTools
        self.component = component
        self.objflamistd = objflamistd
        self.specistd = specistd
        self.calvec = calvec

        # There is almost no stellar light below the Lyman limit.
        lo, hi = CTools.tauv_bounds if tauv_bounds is None else tauv_bounds
        slopes = CTools.dust_slope_bounds if dust_slope_bounds is None else dust_slope_bounds
        nnode = exponential_nodes(0.5 * (hi - lo) * CTools.templates.klambda(912., slopes[0]))
        self.fixed_slope = slopes[0] if slopes[0] == slopes[1] else None
        params = [Parameter((lo, hi), nnode)]
        if self.fixed_slope is None:
            params.append(Parameter(slopes, self.NSLOPE))
        self.solver = VarProSolver(lambda *values: self._design(*values)[1], params)


    def _design(self, tauv, dust_slope=None):
        """Full-wavelength templates, and at each data point in units of sigma,
        with the spectroscopy before the photometry."""
        if dust_slope is None:
            dust_slope = self.fixed_slope
        phi = self.component.columns(tauv, dust_slope)
        return phi, self._project(phi)


    def _project(self, phi):
        """Full-wavelength spectra at each data point in units of sigma, with
        the spectroscopy before the photometry."""
        CTools = self.CTools
        design = []
        if self.specistd is not None:
            spec = CTools.continuum_to_spectroscopy_batch(phi).T * self.specistd[:, np.newaxis]
            if self.calvec is not None:
                whiten_fluxcal(spec, self.calvec)
            design.append(spec.T)
        if self.objflamistd is not None:
            design.append(CTools.continuum_to_photometry_batch(phi) * self.objflamistd)
        return np.hstack(design)


    def _weighted_data(self, objflam=None, specflux=None):
        """Data in units of sigma, in the same order as :meth:`_project`."""
        data = []
        for name, flux, istd in (('spectroscopic', specflux, self.specistd),
                                 ('photometric', objflam, self.objflamistd)):
            if istd is None:
                continue
            data.append(flux * istd)
            nbad = np.count_nonzero(~np.isfinite(data[-1]))
            if nbad > 0:
                errmsg = f'{nbad} non-finite {name} value(s) [{self.CTools.data["uniqueid"]}].'
                log.critical(errmsg)
                raise ValueError(errmsg)
        if self.specistd is not None and self.calvec is not None:
            whiten_fluxcal(data[0], self.calvec)
        return np.hstack(data)


    def solve(self, objflam=None, specflux=None):
        """Fit one set of fluxes.

        Parameters
        ----------
        objflam : :class:`numpy.ndarray` [nphot] or None
            Observed photometry; not used if only fitting spectroscopy.
        specflux : :class:`numpy.ndarray` [nspec] or None
            Observed-frame spectrum; not used if only fitting photometry.

        Returns
        -------
        tauv : float
            Best-fitting V-band optical depth.
        dust_slope : float
            Best-fitting slope of the dust attenuation curve, or the nominal one
            if there is no attenuation.
        coeff : :class:`numpy.ndarray` [ntemplate]
            Best-fitting, non-negative template coefficients.
        contmodel : :class:`numpy.ndarray` [npix]
            Full-wavelength, native-resolution, observed-frame model spectrum.
        resid : :class:`numpy.ndarray` [nspec + nphot]
            Residuals (model - data) in units of the uncertainties.

        """
        data = self._weighted_data(objflam, specflux)

        # Solve for the coefficients again using the exact model.
        (tauv, *slope), _, _ = self.solver.solve(data)
        dust_slope = slope[0] if slope else self.fixed_slope
        if slope and tauv == 0.:
            dust_slope = self.CTools.dust_slope
        phi, design = self._design(tauv, dust_slope)
        coeff = solve_nonnegative(design, data)

        return tauv, dust_slope, coeff, coeff @ phi, coeff @ design - data


class QuasarSolver(ContinuumSolver):
    """Fit the continuum of one quasar.

    The nonlinear parameters are the slope of the power law, the V-band optical
    depth, and the width of the iron lines; see :class:`ContinuumSolver`. Only the
    slope is free unless the bounds on the other ones are given.

    W1 and W2 cannot constrain both the hot and the warm dust, so their ratio has a
    Gaussian prior, which is centered on the typical value and only matters if
    there is no significant W3 or W4. The components without any data are not
    fit, and have coefficients of zero. Neither is the Balmer continuum unless the
    spectrum extends redward of the high-order Balmer lines, because otherwise it is
    degenerate with the power law, and biases its slope. For the same reason, the
    host galaxy needs enough data redward of 4000 A. If only the UV or the optical
    iron is well covered, then the other one is tied to it with the typical ratio
    (see ``tied``), which is the one before attenuation by dust.

    Parameters
    ----------
    CTools : :class:`ContinuumTools`
        Initialized continuum-fitting tools for this object.
    component : :class:`fastspecfit.components.QuasarContinuum`
        Continuum model.
    specistd : :class:`numpy.ndarray` [nspec]
        Square root of the inverse variance of the spectrum.
    objflamistd : :class:`numpy.ndarray` [nphot] or None, optional
        Square root of the inverse variance of the photometry; ``None`` if
        only fitting spectroscopy.
    calvec : :class:`numpy.ndarray` [nspec] or None, optional
        See :class:`ContinuumSolver`.
    hotdust : float, optional
        Approximate coefficient of the hot dust, which sets the width of the prior
        on the ratio. Required if fitting photometry.
    slope_bounds, tauv_bounds, fe_sigma_bounds : tuple or None, optional
        Bounds on the slope, tau(V), and the iron width in km/s; equal bounds fix
        them. tau(V) and the iron width default to ``None``, i.e., fixed at the
        default values of ``component``; use ``component.TAUV_BOUNDS`` and
        :meth:`get_fe_sigma_bounds` to fit them.
    fit_host : bool, optional
        Fit the host galaxy, if there is enough data.

    """
    SLOPE_BOUNDS = (-3., 1.)
    FE_SIGMA_BOUNDS = (500., 6000.) # but not below the width of the template
    NFE_SIGMA = 9                   # number of nodes for the iron width
    DUST_RATIO_SCATTER = 1.         # relative to the typical ratio
    MINPIX = 50                     # smallest number of pixels to fit a component
    MINPIX_WIDE = 500               # the same for the host galaxy and the iron
    HOST_MINWAVE = 4000.            # where there must be data to fit the host galaxy
    # strong emission, where there must be data to fit the UV and optical iron separately
    FE_WINDOWS = {'FE_UV': ((2200., 3600.), ), 'FE_OPT': ((4434., 4684.), (5100., 5400.))}

    def __init__(self, CTools, component, specistd, objflamistd=None, calvec=None,
                 hotdust=0., slope_bounds=SLOPE_BOUNDS, tauv_bounds=None,
                 fe_sigma_bounds=None, fit_host=True):
        self.CTools = CTools
        self.component = component
        self.objflamistd = objflamistd
        self.specistd = specistd
        self.calvec = calvec

        if tauv_bounds is None:
            tauv_bounds = (component.TAUV, component.TAUV)
        if fe_sigma_bounds is None:
            fe_sigma_bounds = (component.fe_sigma, component.fe_sigma)
        self.fe_sigma_bounds = fe_sigma_bounds
        self.fixed_tauv = tauv_bounds[0] == tauv_bounds[1]
        self.fixed_fe_sigma = fe_sigma_bounds[0] == fe_sigma_bounds[1]

        # Only fit the components with enough data.
        zp1 = 1. + component.redshift
        specwave = np.hstack(CTools.data['wave'])[specistd > 0.] / zp1
        self.fit_dust = objflamistd is not None and hotdust > 0. and np.any(objflamistd > 0.)
        self.keep = np.zeros(component.ncoeff, bool)
        def count(*windows):
            return sum(np.count_nonzero((specwave > lo) & (specwave < hi)) for lo, hi in windows)
        for i, name in enumerate(component.names):
            if name in ('HOT', 'WARM'):
                self.keep[i] = self.fit_dust
            else:
                lo, hi = component.waverange[name]
                self.keep[i] = count((lo, hi)) >= self.MINPIX
                if name == 'BALMER':
                    hi *= 1. + component.BALMER_FWHM / C_LIGHT # include the broadening
                    self.keep[i] &= count((hi, np.inf)) >= self.MINPIX
                elif name == 'HOST':
                    self.keep[i] = fit_host and count((self.HOST_MINWAVE, np.inf)) >= self.MINPIX_WIDE

        # Indices of a tied component and the one it is tied to, and the ratio of
        # their coefficients. Tie the optical iron if neither is well covered.
        self.tied = None
        uv, opt = component.names.index('FE_UV'), component.names.index('FE_OPT')
        covered = {name: count(*windows) >= self.MINPIX_WIDE for name, windows in self.FE_WINDOWS.items()}
        if self.keep[uv] and not covered['FE_OPT']:
            self.tied = (opt, uv, component.fe_ratio)
        elif self.keep[opt] and not covered['FE_UV']:
            self.tied = (uv, opt, 1. / component.fe_ratio)
        if self.tied is not None:
            self.keep[self.tied[0]] = False

        self.penalty = np.zeros((component.ncoeff, 1))
        if self.fit_dust:
            ratio = component.WARM_HOT_RATIO
            sigma = self.DUST_RATIO_SCATTER * ratio * hotdust
            self.penalty[component.names.index('HOT')] = -ratio / sigma
            self.penalty[component.names.index('WARM')] = 1. / sigma

        # Each component depends on a subset of the parameters, so only compute it
        # once for each of their values.
        self._cache = {}

        wave = [specwave] if len(specwave) > 0 else []
        if self.fit_dust:
            wave.append(CTools.phot_pre[1][objflamistd > 0.] / zp1)
        wave = np.append(np.hstack(wave), component.PL_WAVE)
        rate = 0.5 * np.ptp(slope_bounds) * np.max(np.abs(np.log(wave / component.PL_WAVE)))
        # the attenuation is relative to the one where the coefficients are defined
        klambda = CTools.templates.klambda(wave, component.dust_slope)
        tauv_rate = 0.5 * np.ptp(tauv_bounds) * np.max(np.abs(klambda - klambda[-1]))
        params = [Parameter(slope_bounds, exponential_nodes(rate, tol=1e-5)),
                  Parameter(tauv_bounds, exponential_nodes(tauv_rate, tol=1e-5)),
                  Parameter(fe_sigma_bounds, self.NFE_SIGMA, log=True)]
        self.solver = VarProSolver(self._design, params)
        self._cache = {}


    @classmethod
    def get_fe_sigma_bounds(cls, component):
        """Bounds on the iron width, which cannot be narrower than the template."""
        lo, hi = cls.FE_SIGMA_BOUNDS
        return max(lo, component.fe_fwhm / np.sqrt(8. * np.log(2.))), hi


    def _design(self, slope, tauv, fe_sigma):
        """Components at each data point in units of sigma, followed by the prior
        on the ratio of the hot and warm dust."""
        design = []
        for func, args in ((self.component.powerlaw, (slope, tauv)),
                           (self.component.iron, (fe_sigma, tauv)),
                           (self.component.fixed, (tauv,))):
            key = (func.__name__,) + args
            if key not in self._cache:
                self._cache[key] = self._project(func(*args))
            design.append(self._cache[key])
        design = np.hstack((np.vstack(design), self.penalty))
        if self.tied is not None:
            i, j, _ = self.tied
            design[j] += self._tied_ratio(tauv) * design[i]
        return design[self.keep]


    def _tied_ratio(self, tauv):
        """Ratio of the coefficients of the tied components, as observed."""
        i, j, ratio = self.tied
        ref = self.component.reference_transmission(tauv)
        return ratio * ref[i] / ref[j]


    def without_host(self):
        """Return the solver without the host galaxy."""
        host = self.component.names.index('HOST')
        solver = copy(self)
        solver.solver = self.solver.drop(np.count_nonzero(self.keep[:host]))
        solver.keep = self.keep.copy()
        solver.keep[host] = False
        return solver


    def solve(self, objflam=None, specflux=None, prior=0., start=None):
        """Fit one set of fluxes.

        Parameters
        ----------
        objflam, specflux
            See :meth:`ContinuumSolver.solve`.
        prior : float, optional
            Center of the prior on the ratio of the hot and warm dust, relative to
            the typical ratio, in units of its width. The Monte Carlo realizations
            should use random values from a unit Gaussian; otherwise, their scatter
            does not include the uncertainty of the prior.
        start : tuple of float or None, optional
            Slope, tau(V), and iron width from which to start, e.g., the best fit for
            the Monte Carlo realizations, which is much faster. Defaults to searching
            the full range of the parameters.

        Returns
        -------
        slope : float
            Best-fitting slope of the power law.
        tauv : float
            Best-fitting V-band optical depth.
        fe_sigma : float
            Best-fitting width of the iron lines in km/s.
        coeff : :class:`numpy.ndarray` [ncoeff]
            Best-fitting, non-negative coefficients.
        contmodel : :class:`numpy.ndarray` [npix]
            Full-wavelength, observed-frame model spectrum.
        resid : :class:`numpy.ndarray` [nspec + nphot]
            Residuals (model - data) in units of the uncertainties.

        """
        data = np.append(self._weighted_data(objflam, specflux), prior)

        # Solve for the coefficients again using the exact model.
        params, _, chi2 = self.solver.solve(data, starts=None if start is None else [start])
        if start is None and not self.fixed_fe_sigma:
            # The slope is well constrained and nearly independent of the iron
            # width, which can have more than one minimum, so try several widths.
            slope, tauv, _ = params
            starts = [(slope, tauv, fe_sigma) for fe_sigma in np.geomspace(*self.fe_sigma_bounds, 7)[1:-1]]
            trial, _, trial_chi2 = self.solver.solve(data, starts=starts)
            if trial_chi2 < chi2:
                params = trial
        self._cache = {}
        design = self._design(*params)
        coeff = np.zeros(self.component.ncoeff)
        coeff[self.keep] = solve_nonnegative(design, data)
        if self.tied is not None:
            i, j, _ = self.tied
            coeff[i] = self._tied_ratio(params[1]) * coeff[j]

        return (*params, coeff, self.component.model(coeff, *params),
                (coeff[self.keep] @ design - data)[:-1])


@lru_cache(maxsize=2)
def get_host_templates(templates):
    """Spectra of the stellar populations of the host galaxy of a quasar.

    Parameters
    ----------
    templates : :class:`fastspecfit.templates.Templates`
        Templates.

    Returns
    -------
    flux : :class:`numpy.ndarray` [ntemplates, npix]
        Spectra without emission lines, with a velocity dispersion of
        ``QuasarContinuum.HOST_VDISP``.
    weights : :class:`numpy.ndarray` [ntemplates]
        Default fraction of the light at 4200 A from each template, i.e., only old stars.

    """
    flux = templates.convolve_vdisp(templates.flux_nolines, templates.vdisp_kernel(QuasarContinuum.HOST_VDISP))
    weights = np.zeros(templates.ntemplates)
    weights[np.argmin(np.abs(templates.info['age'] - 1e9 * QuasarContinuum.HOST_AGE))] = 1.
    return flux, weights


def build_quasar_component(templates, redshift, igm, dust_slope=QuasarContinuum.DUST_SLOPE,
                           hostweights=None):
    """Continuum model of a quasar at a given redshift.

    Parameters
    ----------
    templates : :class:`fastspecfit.templates.Templates`
        Templates, which must include the iron emission.
    redshift : float
        Redshift.
    igm : :class:`fastspecfit.igm.Inoue14`
        IGM attenuation model.
    dust_slope : float, optional
        Power-law slope of the dust attenuation curve.
    hostweights : :class:`numpy.ndarray` [ntemplates] or None, optional
        Fraction of the light of the host galaxy at 4200 A from each of the stellar
        templates. Defaults to only old stars.

    Returns
    -------
    :class:`fastspecfit.components.QuasarContinuum`

    """
    hostflux, default_weights = get_host_templates(templates)
    if hostweights is None:
        hostweights = default_weights
    name = templates.fe_name
    return QuasarContinuum(
        templates.wave, redshift, igm.full_IGM(redshift, templates.wave * (1. + redshift)),
        templates.fewave, templates.fe[name], fe_fwhm=templates.fe_fwhm[name],
        hostflux=hostflux,
        hostweights=hostweights, dust_slope=dust_slope)


# Do not fit the emission lines blueward of this rest-frame wavelength. The pixels
# just blueward of Lyman-alpha are needed to constrain it, and any strong absorption
# there is masked.
FOREST_MAXWAVE = 1205. # [Angstrom]

# How the absorption in the spectrum of a quasar was found (bit values).
ABSORPTION_BITS = {'NARROW': 1, 'BROAD': 2, 'LINES': 4}


def find_absorption(restwave, specflux, model, specistd, camerapix, minsnr=5., mindepth=0.25):
    """Find absorption lines in the spectrum of a quasar.

    Broad troughs are found by comparing with the continuum model, but only at the
    wavelengths where they can occur, i.e., within 25,000 km/s blueward of a few
    strong lines. Otherwise we would reject the blue part of the spectrum of red
    quasars. Narrow lines can be at any wavelength (blueward of 2900 A, to avoid
    the host galaxy), so they are compared with the median spectrum nearby.

    Parameters
    ----------
    restwave, specflux, model, specistd : :class:`numpy.ndarray` [nspec]
        Rest-frame wavelengths, observed spectrum, model, and square root of the
        inverse variance, which is zero for masked pixels.
    camerapix : array-like [ncamera, 2]
        First and last (exclusive) pixel of each camera.
    minsnr : float, optional
        Minimum significance of the absorption.
    mindepth : float, optional
        Minimum depth relative to the continuum.

    Returns
    -------
    :class:`numpy.ndarray` [nspec] of int
        ``NARROW`` and ``BROAD`` bits of :data:`ABSORPTION_BITS`; zero for the
        pixels without absorption.

    """
    from scipy.ndimage import median_filter

    lines = np.array([1238.82, 1393.76, 1548.20, 1854.72, 2796.35]) # NV, SiIV, CIV, AlIII, MgII
    maxvel, maxwave = 25000., 2900.
    widths = {'narrow': (5, 11), 'broad': (15, 45)} # [pixels]
    nmedian, nskip = 201, 5 # width of the running median, which is subsampled for speed
    nedge = 2 # number of pixels to average on either side when trimming the ends

    trough = np.any((restwave < lines[:, np.newaxis]) &
                    (restwave > lines[:, np.newaxis] * (1. - maxvel / C_LIGHT)), axis=0)
    blue = restwave < maxwave

    absorbed = np.zeros(len(specflux), np.uint8)
    for s, e in camerapix:
        if not np.any(blue[s:e]):
            continue
        ivar = specistd[s:e]**2 * blue[s:e]
        flux, broad = specflux[s:e], model[s:e]

        # running median of the good pixels, relative to the model
        good = np.where((ivar > 0.) & (broad > 0.))[0]
        if len(good) < nmedian:
            continue
        ratio = median_filter((flux[good] / broad[good])[::nskip], nmedian // nskip, mode='nearest')
        narrow = broad * np.interp(np.arange(e - s), good[::nskip], ratio)

        for kind, continuum in (('narrow', narrow), ('broad', broad)):
            weight = ivar * trough[s:e] if kind == 'broad' else ivar
            sums = np.cumsum(np.pad([(flux - continuum) * weight, continuum * weight, weight],
                                    ((0, 0), (1, 0))), axis=1)
            for width in widths[kind]:
                diff, norm, total = sums[:, width:] - sums[:, :-width]
                bad = (diff < -minsnr * np.sqrt(total)) & (diff < -mindepth * norm)
                # mask all the pixels in each of these windows
                count = np.zeros(e - s + 1, int)
                count[:-width] += bad
                count[width:] -= bad
                bad = np.cumsum(count)[:-1] > 0
                # but a window can extend beyond the absorption, so trim the ends
                # to where the average of a few pixels is at least half as deep
                lo = np.maximum(np.arange(e - s) - nedge, 0)
                hi = np.minimum(np.arange(e - s) + nedge + 1, e - s)
                low = sums[0, hi] - sums[0, lo] < -0.5 * mindepth * (sums[1, hi] - sums[1, lo])
                for start, stop in np.flatnonzero(np.diff(np.pad(bad, 1).astype(int))).reshape(-1, 2):
                    inside = start + np.flatnonzero(low[start:stop])
                    if len(inside) > 0:
                        bad[start:inside[0]] = bad[inside[-1]+1:stop] = False
                bad &= weight > 0.
                absorbed[s:e][bad] |= ABSORPTION_BITS[kind.upper()]
    return absorbed


def get_absorption_intervals(wave, absorbed, good, camerapix):
    """Convert a mask of the absorption into a list of wavelength intervals.

    Parameters
    ----------
    wave : :class:`numpy.ndarray` [nspec]
        Wavelengths.
    absorbed : :class:`numpy.ndarray` [nspec] of int
        Bits of :data:`ABSORPTION_BITS`, or zero for no absorption.
    good : :class:`numpy.ndarray` [nspec] of bool
        Pixels with data. The others do not divide an interval.
    camerapix : array-like [ncamera, 2]
        First and last (exclusive) pixel of each camera.

    Returns
    -------
    :class:`list` of :class:`tuple`
        First and last (inclusive) wavelengths and the bits of each interval, in
        order of wavelength. Overlapping intervals, i.e., in different cameras, are
        combined.

    """
    intervals = []
    for s, e in camerapix:
        pix = s + np.flatnonzero(good[s:e] | (absorbed[s:e] > 0))
        edges = np.flatnonzero(np.diff(np.pad(absorbed[pix] > 0, 1).astype(int)))
        for lo, hi in edges.reshape(-1, 2):
            pix1 = pix[lo:hi]
            intervals.append((wave[pix1[0]], wave[pix1[-1]], np.bitwise_or.reduce(absorbed[pix1])))

    combined = []
    for lo, hi, bits in sorted(intervals):
        if combined and lo <= combined[-1][1]:
            combined[-1] = (combined[-1][0], max(hi, combined[-1][1]), combined[-1][2] | bits)
        else:
            combined.append((lo, hi, bits))
    return combined


def combine_absorption(wave, absorbed, good, camerapix):
    """Mask the same wavelengths in every camera, so that the mask is exactly the
    intervals from :func:`get_absorption_intervals`, which are written out."""
    absorbed = absorbed.copy()
    for lo, hi, bits in get_absorption_intervals(wave, absorbed, good, camerapix):
        absorbed[(wave >= lo) & (wave <= hi)] |= bits
    return absorbed


def fit_quasar_spectrum(CTools, component, specflux, specistd, maxiter=5, deltachi2min=25.,
                        host_deltachi2min=9., tauv_bounds=None, absorbed=None):
    """Preliminary fit of the spectrum of a quasar, without the photometry.

    This rejects absorption lines and measures the width of the iron lines, neither
    of which has to be repeated when also fitting the photometry. The iron width is
    only measured if there is enough rest-frame coverage, and if the fit is
    significantly better than with the default width, or with the largest one, for which
    the iron has almost no features. The best value can be at the lower bound (the width
    of the template), but not at the upper one. The host galaxy is also dropped unless
    it significantly improves the fit.

    Parameters
    ----------
    CTools : :class:`ContinuumTools`
        Initialized continuum-fitting tools for this object.
    component : :class:`fastspecfit.components.QuasarContinuum`
        Continuum model.
    specflux, specistd : :class:`numpy.ndarray` [nspec]
        Spectrum and square root of its inverse variance.
    maxiter : int, optional
        Maximum number of times to reject absorption lines.
    deltachi2min : float, optional
        Minimum improvement in chi2 needed to measure the iron width.
    host_deltachi2min : float, optional
        Minimum improvement in chi2 needed to fit the host galaxy.
    tauv_bounds : tuple or None, optional
        See :class:`QuasarSolver`.
    absorbed : :class:`numpy.ndarray` [nspec] of int or None, optional
        Absorption which is already known, e.g., from fitting the emission lines.

    Returns
    -------
    solver : :class:`QuasarSolver`
        Solver for this spectrum. The iron width is free if it was measured, so
        that it can be used for the Monte Carlo realizations.
    fit : tuple
        Output of :meth:`QuasarSolver.solve`.
    absorbed : :class:`numpy.ndarray` [nspec] of int
        Rejected pixels, including the input ones; see :data:`ABSORPTION_BITS`.

    """
    # rest-frame wavelengths with strong iron emission, and minimum number of pixels
    fe_windows, fe_minpix = ((2200., 3100.), (4434., 4684.), (5100., 5400.)), 500

    wave = np.hstack(CTools.data['wave'])
    restwave = wave / (1. + component.redshift)
    good = np.hstack(CTools.data['ivar']) > 0.
    camerapix = CTools.data['camerapix']
    if absorbed is None:
        absorbed = np.zeros(len(specflux), np.uint8)
    for niter in range(maxiter + 1):
        solver = QuasarSolver(CTools, component, specistd * (absorbed == 0), tauv_bounds=tauv_bounds)
        fit = solver.solve(specflux=specflux)
        if niter == maxiter:
            break # always fit without all the rejected pixels
        model = CTools.continuum_to_spectroscopy(fit[4])
        new = find_absorption(restwave, specflux, model, solver.specistd, camerapix)
        if not np.any(new):
            break
        new = combine_absorption(wave, absorbed | new, good, camerapix)
        # do not reject most of the spectrum if the model is wrong
        if np.count_nonzero(specistd[new > 0]) > 0.5 * np.count_nonzero(specistd):
            break
        absorbed = new

    npix = sum(np.count_nonzero((restwave > lo) & (restwave < hi) & (solver.specistd > 0.))
               for lo, hi in fe_windows)
    if npix >= fe_minpix:
        lo, hi = QuasarSolver.get_fe_sigma_bounds(component)
        free = QuasarSolver(CTools, component, solver.specistd, tauv_bounds=tauv_bounds,
                            fe_sigma_bounds=(lo, hi))
        freefit = free.solve(specflux=specflux)
        if freefit[2] < 0.98 * hi:
            chi2 = freefit[-1].dot(freefit[-1])
            measured = fit[-1].dot(fit[-1]) - chi2 > deltachi2min
            if not measured:
                broad = QuasarSolver(CTools, component, solver.specistd, tauv_bounds=tauv_bounds,
                                     fe_sigma_bounds=(hi, hi)).solve(specflux=specflux)
                measured = broad[-1].dot(broad[-1]) - chi2 > deltachi2min
            if measured:
                solver, fit = free, freefit

    if solver.keep[component.names.index('HOST')]:
        nohost = solver.without_host()
        nohostfit = nohost.solve(specflux=specflux)
        deltachi2 = nohostfit[-1].dot(nohostfit[-1]) - fit[-1].dot(fit[-1])
        if deltachi2 < host_deltachi2min:
            solver, fit = nohost, nohostfit

    return solver, fit, absorbed


def build_stellar_continuum(coeff, tauv, redshift, templates, cosmo, igm,
                            vdisp=None, fluxnorm=FLUXNORM, massnorm=MASSNORM,
                            dust_emission=True, nebular=True, dust_slope=DUST_SLOPE):

    r"""Build a stellar continuum model from template coefficients.

    This is a standalone version of :meth:`ContinuumTools.build_stellar_continuum`
    intended for use outside of the main fitting pipeline (e.g., in notebooks).
    It constructs the redshift, IGM, and luminosity-distance scaling factors
    internally from the supplied cosmology and IGM objects.

    Parameters
    ----------
    coeff : :class:`numpy.ndarray` [ntemplates]
        Non-negative template coefficients in units of
        :data:`~fastspecfit.util.MASSNORM` solar masses.
    tauv : float
        V-band optical depth, tau(V).
    redshift : float
        Object redshift.
    templates : :class:`fastspecfit.templates.Templates`
        Stellar population synthesis templates.
    cosmo : :class:`fastspecfit.cosmo.TabulatedDESI`
        Tabulated DESI fiducial cosmology, used to compute the luminosity
        distance.
    igm : :class:`fastspecfit.igm.Inoue14`
        IGM attenuation model.
    vdisp : float or None, optional
        Velocity dispersion in km/s.  If ``None``, the raw (unbroadened)
        ``templates.flux`` is used without any convolution.  To match the
        default production behavior, pass ``vdisp=templates.vdisp_nominal_kernel``.
    fluxnorm : float, optional
        Flux normalization factor in erg/s/cm²/Å.
        Defaults to :data:`~fastspecfit.util.FLUXNORM` (10\ :sup:`17`).
    massnorm : float, optional
        Stellar mass normalization in solar masses.
        Defaults to :data:`~fastspecfit.util.MASSNORM` (10\ :sup:`10`).
    dust_emission : bool, optional
        If ``True``, add the energy-balance infrared dust emission spectrum.
        Defaults to ``True``.
    nebular : bool, optional
        If ``True``, include the nebular emission lines of the templates, as
        when fitting photometry but not spectra. Defaults to ``True``.
    dust_slope : float, optional
        Power-law slope of the dust attenuation curve. Defaults to
        :data:`~fastspecfit.templates.DUST_SLOPE`.

    Returns
    -------
    ztemplatewave : :class:`numpy.ndarray` [npix]
        Observed-frame (redshifted) wavelength array in Angstroms.
    contmodel : :class:`numpy.ndarray` [npix]
        Observed-frame continuum model in units of
        10\ :sup:`-17` erg/s/cm²/Å per :data:`~fastspecfit.util.MASSNORM`
        solar masses.

    """
    # redshift-dependent factors
    ztemplatewave = templates.wave * (1. + redshift)
    dlum = cosmo.luminosity_distance(redshift)
    zfactors = igm.full_IGM(redshift, ztemplatewave)
    zfactors *= fluxnorm * massnorm * (10. / (1e6 * dlum))**2 / (1. + redshift)

    templateflux = templates.flux if nebular else templates.flux_nolines

    # Sum the templates before the convolution, which is slow.
    if vdisp is not None:
        templateflux = templates.convolve_vdisp(coeff.dot(templateflux), vdisp)[np.newaxis, :]
        coeff = np.ones(1)

    stellar = StellarContinuum(templateflux, templates.wave, templates.dust_klambda, zfactors,
                               dustflux=templates.dustflux if dust_emission else None)
    contmodel = stellar.model(coeff, tauv, dust_slope)

    return ztemplatewave, contmodel


def can_compute_vdisp(redshift, specwave, min_restrange=(3800., 4900.), fit_restrange=(3800., 6000.)):
    """Determine whether the spectrum has sufficient coverage to fit velocity dispersion.

    Parameters
    ----------
    redshift : float
        Object redshift.
    specwave : :class:`numpy.ndarray`
        Observed-frame wavelength array in Angstroms.
    min_restrange : tuple, optional
        Minimum required rest-frame wavelength range (lo, hi) in Angstroms.
        The low end guards against missing blue-camera data (Ca H&K would be
        absent); the high end sets the effective redshift gate. Defaults to
        (3800., 4900.), which requires coverage through Hβ (4861 Å) and
        corresponds to z ≲ 1.0 for DESI.
    fit_restrange : tuple, optional
        Rest-frame wavelength range used when fitting velocity dispersion,
        covering Ca H&K, G band, Hβ, Mg b, and the Fe complex.
        Defaults to (3800., 6000.).

    Returns
    -------
    compute_vdisp : bool
        ``True`` if the spectrum covers the minimum required rest-frame range.
    pixel_range : tuple of int
        Start and end pixel indices of the fitting wavelength range.

    """
    restwave = specwave / (1. + redshift)
    minwave = np.min(restwave)
    maxwave = np.max(restwave)

    compute_vdisp = (minwave < min_restrange[0]) and (maxwave > min_restrange[1])

    if compute_vdisp:
        s = np.searchsorted(restwave, fit_restrange[0], 'left')
        e = np.searchsorted(restwave, fit_restrange[1], 'left')
        log.debug(f'Solving for vdisp: min(restwave)={minwave:.0f}<{min_restrange[0]:.0f} A, ' + \
                  f'max(restwave)={maxwave:.0f}>{min_restrange[1]:.0f} A')
    else:
        s, e = 0, 0

    return compute_vdisp, (s, e)


@dataclass(eq=False)
class ContinuumFit:
    """Results of fitting the continuum of one object.

    An inverse variance of zero means that the parameter was not measured. The
    ``*_monte`` attributes have one element or row for each Monte Carlo
    realization, or are ``None`` if there are none.

    Parameters
    ----------
    coeff : :class:`numpy.ndarray` [nage]
        Template coefficients; all zero if there is no fit.
    tauv, tauv_ivar : float
        V-band optical depth, tau(V).
    dust_slope, dust_slope_ivar : float
        Slope of the dust attenuation curve.
    vdisp, vdisp_ivar : float
        Velocity dispersion kernel in km/s.
    dn4000_model, dn4000_model_ivar : float
        Dn(4000) of the stellar model.
    sedmodel : :class:`numpy.ndarray` [npix]
        Full-wavelength model, with emission lines and dust emission.
    sedmodel_nolines : :class:`numpy.ndarray` [npix]
        Full-wavelength model, without emission lines or dust emission.
    fitstats : dict
        Fit statistics from :meth:`ContinuumTools.stellar_continuum_chi2`;
        empty if there is no fit.
    apercorr : float
        Median aperture correction. This and the following attributes are only
        used when fitting spectra.
    apercorrs : :class:`numpy.ndarray`
        Aperture correction in each bandpass.
    dn4000, dn4000_ivar : float
        Dn(4000) of the observed spectrum.
    continuummodel : :class:`numpy.ndarray` [nspec]
        Stellar model at the resolution and wavelengths of the spectrum,
        multiplied by the aperture correction.
    smoothcontinuum : :class:`numpy.ndarray` [nspec]
        Smooth continuum, multiplied by the aperture correction.
    smoothstats : dict
        Properties of the smooth continuum in each camera.
    specflux_monte : :class:`numpy.ndarray` [nmonte, nspec]
        Realizations of the observed spectrum.
    lumsmodel : :class:`numpy.ndarray` [npix] or None
        Full-wavelength model used for the luminosities (but not the continuum
        fluxes). Defaults to ``None``, i.e., ``sedmodel_nolines``.
    columns : dict
        Values of additional ``SPECPHOT`` columns.
    phot_fitted : :class:`numpy.ndarray` [nband] of bool or None
        Bandpasses which were fit. Defaults to ``None``, i.e., all of those with
        data.

    """
    coeff: np.ndarray
    tauv: float
    vdisp: float
    dn4000_model: float
    sedmodel: np.ndarray
    sedmodel_nolines: np.ndarray
    fitstats: dict = field(default_factory=dict)

    dust_slope: float = 0.
    dust_slope_ivar: float = 0.
    tauv_ivar: float = 0.
    vdisp_ivar: float = 0.
    dn4000_model_ivar: float = 0.
    coeff_monte: tuple | None = None
    tauv_monte: tuple | None = None
    sedmodel_monte: tuple | None = None
    sedmodel_nolines_monte: tuple | None = None

    apercorr: float = 1.
    apercorrs: np.ndarray | None = None
    dn4000: float = 0.
    dn4000_ivar: float = 0.
    continuummodel: np.ndarray | None = None
    smoothcontinuum: np.ndarray | None = None
    smoothstats: dict = field(default_factory=dict)
    specflux_monte: np.ndarray | None = None
    continuummodel_monte: np.ndarray | None = None
    smoothcontinuum_monte: np.ndarray | None = None

    lumsmodel: np.ndarray | None = None
    lumsmodel_monte: tuple | None = None
    columns: dict = field(default_factory=dict)
    phot_fitted: np.ndarray | None = None


def continuum_fastphot(redshift, objflam, objflamivar, CTools, uniqueid=0,
                       nmonte=NMONTE_DEFAULT, rng=None, debug_plots=False):
    """Fit the stellar continuum to broadband photometry only.

    Parameters
    ----------
    redshift : float
        Object redshift.
    objflam : :class:`numpy.ndarray`
        Observed photometry in units of 10**-17 erg/s/cm2/A.
    objflamivar : :class:`numpy.ndarray`
        Inverse variance of ``objflam``.
    CTools : :class:`ContinuumTools`
        Initialized continuum-fitting tools for this object.
    uniqueid : int or str, optional
        Object identifier used in log messages and debug plot filenames.
    nmonte : int, optional
        Number of Monte Carlo realizations for uncertainty estimation.
    rng : :class:`numpy.random.Generator`, optional
        Random number generator for Monte Carlo draws.
    debug_plots : bool, optional
        If ``True``, write QA plots to the current directory.

    Returns
    -------
    :class:`ContinuumFit`
        Fitted parameters, model spectra, and uncertainties.

    """
    data = CTools.data
    templates = CTools.templates
    agekeep = CTools.agekeep
    nage = CTools.nage

    vdisp = templates.vdisp_nominal_kernel

    ndof_phot = np.sum(objflamivar > 0.)

    if ndof_phot == 0:
        log.info('All photometry is masked.')
        coeff = np.zeros(nage) # nage not nsed
        fitstats = {}
        sedmodel = np.zeros(len(templates.wave))
        sedmodel_nolines = np.zeros(len(templates.wave))
        dn4000_model = 0.

        coeff_monte = None
        tauv_monte = None
        sedmodel_monte = None
        sedmodel_nolines_monte = None

        tauv = 0.
        tauv_ivar = 0.
        dust_slope = 0.
        dust_slope_ivar = 0.
        dn4000_model_ivar = 0.
    else:
        objflamistd = np.sqrt(objflamivar)

        t0 = time.time()
        _warned_zero_coeff_fp = [False]

        solver = ContinuumSolver(CTools, CTools.stellar_component(templates.flux_nomvdisp[agekeep, :]),
                                 objflamistd=objflamistd)

        def do_fit(objflam):
            tauv, dust_slope, coeff, sedmodel, resid = solver.solve(objflam=objflam)

            if np.all(coeff == 0.):
                if not _warned_zero_coeff_fp[0]:
                    log.warning(f'Continuum coefficients are all zero [{uniqueid}].')
                    _warned_zero_coeff_fp[0] = True
                sedmodel = np.zeros(templates.npix)
                sedmodel_nolines = np.zeros(templates.npix)
                dn4000_model = 0.
            else:
                # Get the best-fitting model without line-emission.
                sedmodel_nolines = CTools.build_stellar_continuum(
                    templates.flux_nolines_nomvdisp[agekeep, :], coeff,
                    tauv=tauv, vdisp=None, dust_emission=False, dust_slope=dust_slope)

                # Measure Dn(4000) from the line-free model.
                dn4000_model, _ = Photometry.get_dn4000(
                    templates.wave, sedmodel_nolines, rest=True)

            return (tauv, dust_slope, coeff, sedmodel, sedmodel_nolines, dn4000_model, resid)

        (tauv, dust_slope, coeff, sedmodel, sedmodel_nolines, dn4000_model, resid) = do_fit(objflam)

        if np.all(coeff == 0.):
            fitstats = {}
        else:
            fitstats = CTools.stellar_continuum_chi2(
                resid, ncoeff=len(coeff), vdisp_fitted=False,
                ndof_phot=ndof_phot, tauv_fitted=not CTools.fixed_tauv,
                dust_slope_fitted=not CTools.fixed_dust_slope)

        log.info(fsftime('fit_fastphot', time.time()-t0,
                         context=f'nage={nage}, chi2_phot={fitstats.get("CHI2_PHOT", 0.):.1f}, ndof={ndof_phot:.0f}'))

        # Monte Carlo to get tauv_ivar and coeff_monte.
        if nmonte > 0:
            objflamstd = np.zeros_like(objflamistd)
            I = objflamistd > 0.
            objflamstd[I] = 1. / objflamistd[I]
            objflam_monte = rng.normal(objflam[np.newaxis, :],
                                       objflamstd[np.newaxis, :],
                                       size=(nmonte, len(objflam)))

            res = [do_fit(*args) for args in zip(objflam_monte)]
            (tauv_monte, dust_slope_monte, coeff_monte, sedmodel_monte, sedmodel_nolines_monte,
             dn4000_model_monte, _) = tuple(zip(*res))

            # Use the variance (not percentiles) for tauv because many
            # realizations can be near, but not exactly at, the lower bound. A
            # fixed tauv is not measured, so it has no uncertainty.
            min_sigma = MIN_SIGMA['stellar']
            tauv_ivar = 0. if CTools.fixed_tauv else monte_ivar(
                tauv_monte, min_sigma=min_sigma['TAUV'], use_std=True)
            dust_slope_ivar = CTools.dust_slope_ivar(tauv, tauv_monte, dust_slope_monte)
            dn4000_model_ivar = monte_ivar(
                dn4000_model_monte, min_sigma=min_sigma['DN4000_MODEL'])

            msg = []
            for label, units, val, val_ivar in zip(
                    ['Model Dn(4000)', 'tau(V)'], ['', ' mag'],
                    [dn4000_model, tauv], [dn4000_model_ivar, tauv_ivar]):
                var_msg = f'+/-{1./np.sqrt(val_ivar):.3f}' if val_ivar > 0. else ''
                msg.append(f'{label}={val:.3f}{var_msg}{units}')
            msg.append(f'vdisp={vdisp:.0f} km/s')
            log.info(' '.join(msg))
        else:
            coeff_monte = None
            tauv_monte = None
            sedmodel_monte = None
            sedmodel_nolines_monte = None
            tauv_ivar = 0.
            dust_slope_ivar = 0.
            dn4000_model_ivar = 0.

    return ContinuumFit(
        coeff=coeff, tauv=tauv, vdisp=vdisp, dn4000_model=dn4000_model,
        sedmodel=sedmodel, sedmodel_nolines=sedmodel_nolines, fitstats=fitstats,
        dust_slope=dust_slope, dust_slope_ivar=dust_slope_ivar,
        tauv_ivar=tauv_ivar, dn4000_model_ivar=dn4000_model_ivar,
        coeff_monte=coeff_monte, tauv_monte=tauv_monte, sedmodel_monte=sedmodel_monte,
        sedmodel_nolines_monte=sedmodel_nolines_monte)


def vdisp_by_chi2scan(CTools, templates, uniqueid, specflux, solver,
                      deltachi2min=25., fit_for_min=False, debug_plots=False):
    """Determine the stellar velocity dispersion via a chi2 grid scan.

    Parameters
    ----------
    CTools : :class:`ContinuumTools`
        Initialized continuum-fitting tools for this object.
    templates : :class:`fastspecfit.templates.Templates`
        Stellar population synthesis templates.
    uniqueid : int or str
        Object identifier used in log messages and debug plot filenames.
    specflux : :class:`numpy.ndarray`
        Observed-frame spectrum in 10**-17 erg/s/cm2/A.
    solver : :class:`fastspecfit.vdisp.VdispSolver`
        Solver for this object.
    deltachi2min : float, optional
        Minimum peak-to-peak delta-chi2 required to accept a fit.
        Defaults to 25.
    fit_for_min : bool, optional
        If ``True``, fit a parabola to refine the chi2 minimum.
        Defaults to ``False``.
    debug_plots : bool, optional
        If ``True``, write a QA plot and an ECSV table (VDISP, TAUV, CHI2
        columns, float32) of the full chi2 grid to the current directory.

    Returns
    -------
    vdisp : float
        Best-fit velocity dispersion in km/s, or the nominal value if the
        fit failed.
    vdisp_ivar : float
        Inverse variance of ``vdisp``; zero if the fit failed.

    """
    from fastspecfit.util import find_minima, minfit

    ngrid = len(CTools.vdisp_grid)
    tauvgrid, chi2grid = solver.scan(specflux, CTools.vdisp_grid)

    if debug_plots:
        from astropy.table import Table
        gridfile = f'qa-vdisp-chi2scan-{uniqueid}.ecsv'
        gridtable = Table()
        gridtable['VDISP'] = CTools.vdisp_grid.astype(np.float32)
        gridtable['TAUV'] = tauvgrid.astype(np.float32)
        gridtable['CHI2'] = chi2grid.astype(np.float32)
        gridtable.write(gridfile, overwrite=True)
        log.info(f'Wrote {gridfile}')

    # Require the peak-to-peak delta-chi2 to be at least deltachi2min and the
    # minimum to not be on either endpoint.
    imin = find_minima(chi2grid)[0]
    deltachi2 = np.ptp(chi2grid)
    if deltachi2 < deltachi2min or imin == 0 or imin == ngrid-1:
        vdisp_init = CTools.vdisp_grid[imin]
        vdisp = templates.vdisp_nominal_kernel
        vdisp_ivar = 0.
        if deltachi2 < deltachi2min:
            log.info('Initial velocity dispersion fit failed: delta-chi2=' + \
                     f'{deltachi2:.0f}<{deltachi2min:.0f}')
        else:
            log.info('Initial velocity dispersion fit failed: vdisp_init=' + \
                     f'{vdisp_init:.0f} km/s a boundary value.')
    else:
        vdisp = CTools.vdisp_grid[imin]
        vdisp_ivar = 1. # =! 0.
        log.info('Initial velocity dispersion fit succeeded: delta-chi2=' + \
                 f'{deltachi2:.0f}>{deltachi2min:.0f}, vdisp_init={vdisp:.0f} km/s')

    # Optionally fit for the minimum (best) value (only useful with a dense
    # velocity dispersion grid and so deprecated by default).
    if fit_for_min:
        vdisp, vdisp_sigma, chi2min, warn, (a, b, c) = minfit(
            CTools.vdisp_grid[imin-1:imin+2], chi2grid[imin-1:imin+2],
            return_coeff=True)

        # Did fitting fail?
        if vdisp < 0.:
            vdisp = templates.vdisp_nominal_kernel
            vdisp_ivar = 0.
            chi2min = 0.
        else:
            vdisp_ivar = var2ivar(vdisp_sigma, sigma=True)

        if debug_plots:
            import matplotlib.pyplot as plt
            import seaborn as sns
            sns.set(context='talk', style='ticks', font_scale=0.8)

            pngfile = f'qa-vdisp-chi2scan-{uniqueid}.png'

            fig, ax = plt.subplots(figsize=(8, 6))
            ax.scatter(CTools.vdisp_grid, chi2grid-chi2min, marker='s', s=50, color='gray', edgecolor='k')
            if not np.all(np.array([a, b, c]) == 0.):
                yquad = np.polyval([a, b, c], CTools.vdisp_grid[imin-3:imin+4])-chi2min
                ax.plot(CTools.vdisp_grid[imin-3:imin+4], yquad, lw=2, ls='--')
                #ax.set_ylim(-0.1*np.max(yquad), np.min((3.*np.max(yquad), np.max(chi2grid-chi2min))))
            ax.set_xlabel(r'$\sigma_{star}$ (km/s)')
            if vdisp_ivar > 0:
                txt = r'$\sigma_{star}$='+f'{vdisp:.0f}'+r'$\pm$'+f'{vdisp_sigma:.0f} km/s'
                ax.set_ylabel(r'$\Delta\chi^2$')
            else:
                txt = r'$\sigma_{star}$='+f'{vdisp:.0f} km/s'
                ax.set_ylabel(r'$\chi^2$')
            ax.text(0.9, 0.9, txt, ha='right', va='center', transform=ax.transAxes)
            ax.set_title(r'Velocity Dispersion $\chi^2$ Scan: '+f'{uniqueid}')
            fig.tight_layout()
            fig.savefig(pngfile)#, bbox_inches='tight')
            plt.close()
            log.info(f'Wrote {pngfile}')

    return vdisp, vdisp_ivar


def _continuum_nominal_vdisp(CTools, templates, specflux, specwave,
                             specistd, agekeep, compute_chi2=False):
    """Fit a spectrum at the nominal velocity dispersion.

    Used in two contexts: (1) as a quick preliminary fit whose template
    coefficients are passed to :func:`_vdisp_from_mstar` to derive a
    better fallback velocity dispersion via the σ–M* relation; and (2) to
    supply the continuum model used for the aperture-correction estimate.
    The templates used here are pre-broadened to
    ``templates.vdisp_nominal_kernel`` (i.e., ``templates.flux_nolines_nomvdisp``).

    """
    tauv, vdisp, coeff, resid = CTools.fit_stellar_continuum(
        templates.flux_nolines_nomvdisp[agekeep, :], specflux=specflux, specistd=specistd,
        dust_emission=False, synthspec=True)
    contmodel = CTools.optimizer_saved_contmodel.copy() # copy needed??

    if compute_chi2:
        chi2 = resid.dot(resid)
    else:
        chi2 = 1e6

    return tauv, vdisp, coeff, contmodel, chi2


def continuum_fastspec(redshift, objflam, objflamivar, CTools, nmonte=NMONTE_DEFAULT,
                       rng=None, uniqueid=0, no_smooth_continuum=False,
                       debug_plots=False, smooth_knot_spacing=SMOOTH_KNOT_SPACING,
                       fluxcal_uncertainty=FLUXCAL_UNCERTAINTY):
    """Jointly fit the stellar continuum to spectroscopy and broadband photometry.

    Parameters
    ----------
    redshift : float
        Object redshift.
    objflam : :class:`numpy.ndarray`
        Observed photometry in units of 10**-17 erg/s/cm2/A.
    objflamivar : :class:`numpy.ndarray`
        Inverse variance of ``objflam``.
    CTools : :class:`ContinuumTools`
        Initialized continuum-fitting tools for this object.
    nmonte : int, optional
        Number of Monte Carlo realizations for uncertainty estimation.
    rng : :class:`numpy.random.Generator`, optional
        Random number generator for Monte Carlo draws.
    uniqueid : int or str, optional
        Object identifier used in log messages and debug plot filenames.
    no_smooth_continuum : bool, optional
        If ``True``, skip the nonparametric smooth continuum step.
        Defaults to ``False``.
    debug_plots : bool, optional
        If ``True``, write QA plots to the current directory.
    smooth_knot_spacing : float, optional
        Approximate knot spacing of the smooth-continuum spline in Angstroms.
        Defaults to :data:`~fastspecfit.util.SMOOTH_KNOT_SPACING`.
    fluxcal_uncertainty : float, optional
        Fractional uncertainty of the flux calibration at 3600 and 9800
        Angstroms, modeled as a tilt which is linear in log-wavelength and
        zero in between, near the r-band. Used in the joint fit but not to
        measure the velocity dispersion. An error in the overall normalization
        is absorbed by the aperture correction. Defaults to
        :data:`~fastspecfit.util.FLUXCAL_UNCERTAINTY`.

    Returns
    -------
    :class:`ContinuumFit`
        Fitted parameters, model spectra, and uncertainties.

    """
    from fastspecfit.vdisp import VdispSolver

    data = CTools.data
    templates = CTools.templates
    agekeep = CTools.agekeep
    nage = CTools.nage

    # Combine all three cameras; we will unpack them to build the
    # best-fitting model (per-camera) below.
    specwave = np.hstack(data['wave'])
    specflux = np.hstack(data['flux'])
    specivar_nolinemask = np.hstack(data['ivar'])
    slinemask = np.hstack(data['linemask'])
    specivar = specivar_nolinemask * np.logical_not(slinemask) # mask emission lines
    npix = len(specwave)

    if np.all(specivar == 0.) or np.any(specivar < 0.):
        errmsg = 'All pixels are masked or some inverse variances are negative!'
        log.critical(errmsg)
        raise ValueError(errmsg)

    ncam = len(data['cameras'])
    snrmsg = f"Median spectral S/N_{data['cameras'][0]}={data['snr'][0]:.2f}"
    for icam in range(1, ncam):
        snrmsg += f" S/N_{data['cameras'][icam]}={data['snr'][icam]:.2f}"
    log.info(snrmsg)

    specistd = np.sqrt(specivar)
    objflamistd = np.sqrt(objflamivar)
    ndof_cont = np.sum(specivar > 0.)
    ndof_phot = np.sum(objflamivar > 0.)

    specflux_monte, objflam_monte = CTools.realizations(
        specflux, specivar_nolinemask, objflam, objflamivar, nmonte, rng)

    # Attempt to solve for the velocity dispersion based on the rest-wavelength coverage.
    compute_vdisp, (vdisp_s, vdisp_e) = can_compute_vdisp(redshift, specwave)
    if compute_vdisp and np.all(specivar[vdisp_s:vdisp_e] == 0.):
        compute_vdisp = False

    # Equal vdisp_bounds signals a fixed convolution kernel (e.g. 0 for
    # native template resolution, with no extra broadening); skip the chi2
    # scan/optimizer and the sigma-M* fallback entirely (see issue #266).
    fixed_vdisp = (templates.vdisp_bounds[0] == templates.vdisp_bounds[1])
    if fixed_vdisp:
        compute_vdisp = False

    def _vdisp_from_mstar(coeff):
        """Return a fallback vdisp kernel (km/s) derived from the σ–M* relation.

        Uses the preliminary template coefficients to estimate log M*, then
        applies log σ = a + b*(log M* − 11) to get σ_stars.  Converts to the
        convolution kernel σ_kernel = sqrt(σ_stars² − σ_C3K²) and clamps to
        vdisp_bounds.  Returns (vdisp_kernel, logmstar) on success, or
        (vdisp_nominal_kernel, None) when M* cannot be estimated.
        """
        tinfo = templates.info[agekeep]
        masstot = coeff.dot(tinfo['mstar'])
        if masstot > 0. and np.sum(coeff) > 0.:
            logmstar = np.log10(CTools.massnorm * masstot)
            a, b = templates.vdisp_sigma_relation
            vdisp_stars = 10.**(a + b * (logmstar - 11.))
            vdisp_kernel = templates.vdisp_kernel(vdisp_stars)
            vdisp_kernel = float(np.clip(vdisp_kernel, *templates.vdisp_bounds))
            return vdisp_kernel, logmstar
        return templates.vdisp_nominal_kernel, None

    def _apply_mstar_vdisp_fallback(coeff, reason):
        """Set vdisp, input_templateflux, and input_templateflux_nolines for a fallback case."""
        vdisp_kernel, logmstar = _vdisp_from_mstar(coeff)
        if logmstar is not None:
            itf = templates.convolve_vdisp(templates.flux[agekeep, :], vdisp_kernel)
            itf_nl = templates.convolve_vdisp(templates.flux_nolines[agekeep, :], vdisp_kernel)
            log.debug(f'{reason}; adopting σ–M* vdisp={vdisp_kernel:.0f} km/s '
                      f'(log M*≈{logmstar:.2f})')
        else:
            itf = templates.flux_nomvdisp[agekeep, :]
            itf_nl = templates.flux_nolines_nomvdisp[agekeep, :]
            log.debug(f'{reason}; adopting nominal vdisp={vdisp_kernel:.0f} km/s')
        return vdisp_kernel, itf, itf_nl

    if not compute_vdisp:
        # Fit to the cached templates at the nominal velocity dispersion to
        # get preliminary coefficients, then derive a better fallback vdisp
        # from the σ–M* relation.
        tauv, _, coeff, contmodel, _ = _continuum_nominal_vdisp(
            CTools, templates, specflux, specwave,
            specistd, agekeep, compute_chi2=False)

        vdisp_ivar = 0.

        if fixed_vdisp:
            vdisp = templates.vdisp_bounds[0]
            input_templateflux = templates.convolve_vdisp(templates.flux[agekeep, :], vdisp)
            input_templateflux_nolines = templates.convolve_vdisp(templates.flux_nolines[agekeep, :], vdisp)
            log.debug(f'Fixed vdisp_bounds={templates.vdisp_bounds}; using constant kernel={vdisp:.0f} km/s')
        else:
            vdisp, input_templateflux, input_templateflux_nolines = \
                _apply_mstar_vdisp_fallback(coeff, 'Insufficient wavelength coverage to compute vdisp')
    else:
        t0 = time.time()

        # Fit for the velocity dispersion over a restricted wavelength range.
        fitmask = np.zeros(len(specflux), bool)
        fitmask[vdisp_s:vdisp_e] = True

        solver = VdispSolver(CTools, templates.flux_nolines[agekeep, :], specistd*fitmask)

        # First, perform a basic chi2 scan over a limited set of vdisp values.
        vdisp, vdisp_ivar = vdisp_by_chi2scan(
            CTools, templates, uniqueid, specflux, solver,
            deltachi2min=25., fit_for_min=False, debug_plots=debug_plots)

        # If the scan is unsuccessful, derive a fallback from the σ–M* relation.
        if vdisp_ivar == 0.:
            tauv, _, coeff, contmodel, _ = _continuum_nominal_vdisp(
                CTools, templates, specflux, specwave,
                specistd, agekeep, compute_chi2=False)

            vdisp, input_templateflux, input_templateflux_nolines = \
                _apply_mstar_vdisp_fallback(coeff, 'vdisp chi2 scan failed')
        else:
            # ...otherwise fit for the maximum likelihood value.

            def get_age(coeff):
                """Light-weighted age [Gyr]."""
                agelum = templates.agelum[agekeep]
                return coeff.dot(agelum * templates.info['age'][agekeep]) / coeff.dot(agelum) / 1e9

            tauv, vdisp, _ = solver.solve(specflux)
            coeff, contmodel, _ = solver.model(specflux, tauv, vdisp)

            # Get the templates, coefficients, and model at the derived vdisp.
            input_templateflux = templates.convolve_vdisp(
                templates.flux[agekeep, :], vdisp)
            input_templateflux_nolines = templates.convolve_vdisp(
                templates.flux_nolines[agekeep, :], vdisp)

            # Monte Carlo to get vdisp_ivar (and the diagnostic plot, if
            # requested).
            if specflux_monte is not None:
                (tauv_monte, vdisp_monte, coeff_monte) = tuple(zip(*map(solver.solve, specflux_monte)))

                vdisp_sigma = percentile_sigma(vdisp_monte)
                vdisp_ivar = var2ivar(vdisp_sigma, sigma=True)

                if debug_plots and vdisp_ivar > 0.:
                    from fastspecfit.qa import _corner_plot

                    age = get_age(coeff)
                    age_monte = [get_age(coeff1) for coeff1 in coeff_monte]
                    tauv_sigma = np.nanstd(tauv_monte)
                    age_sigma = np.nanstd(age_monte)

                    truths = [vdisp, tauv, age]
                    sigmas = [vdisp_sigma, tauv_sigma, age_sigma]
                    sig = [max(5.*vdisp_sigma, 3.), max(5.*tauv_sigma, 0.005), max(5.*age_sigma, 0.005)]
                    _corner_plot(
                        plotdata=np.vstack((vdisp_monte, tauv_monte, age_monte)).T,
                        bins=max(nmonte // 3, 10),
                        ranges=[(v-s, v+s) for v, s in zip(truths, sig)],
                        labels=[r'$\sigma_{star}$ (km/s)', r'$\tau_{V}$', 'Age (Gyr)'],
                        titles=[r'$\sigma_{star}$='+f'{vdisp:.0f}'+r'$\pm$'+f'{vdisp_sigma:.0f} km/s',
                                r'$\tau_{V}$='+f'{tauv:.2f}'+r'$\pm$'+f'{tauv_sigma:.2f}',
                                f'Age={age:.2f}'+r'$\pm$'+f'{age_sigma:.2f} Gyr'],
                        truths=truths, sigmas=sigmas,
                        suptitle=f'Velocity Dispersion: {uniqueid}',
                        pngfile=f'qa-vdisp-{uniqueid}.png',
                        subplots_adjust=dict(left=0.13, right=0.9, bottom=0.13,
                                             top=0.91, wspace=0.14, hspace=0.14),
                    )

        log.debug(fsftime('vdisp_fit', time.time()-t0))

    # Next, estimate the aperture correction.
    median_apercorr, apercorrs = CTools.aperture_correction(contmodel)

    # Correlated flux-calibration uncertainty. The aperture correction cancels in
    # calvec.
    calvec = None
    if fluxcal_uncertainty > 0.:
        calerr = CTools.fluxcal_error(contmodel, fluxcal_uncertainty)
        calvec = calerr * specistd
        if specflux_monte is not None:
            specflux_monte += rng.normal(size=nmonte)[:, np.newaxis] * calerr

    # Now do the full spectrophotometric fit with the velocity dispersion
    # fixed and (optionally) the slope of the attenuation curve free.
    t0 = time.time()

    _warned_zero_coeff = [False]

    solver = ContinuumSolver(CTools, CTools.stellar_component(input_templateflux),
                             objflamistd=objflamistd, specistd=specistd/median_apercorr,
                             calvec=calvec)

    def do_fit_full(objflam, specflux):
        tauv, dust_slope, coeff, sedmodel, resid = solver.solve(
            objflam=objflam, specflux=specflux*median_apercorr)

        if np.all(coeff == 0.):
            if not _warned_zero_coeff[0]:
                log.warning(f'Continuum coefficients are all zero [{data["uniqueid"]}].')
                _warned_zero_coeff[0] = True
            sedmodel = np.zeros(templates.npix)
            sedmodel_nolines = np.zeros(templates.npix)
            desimodel_nolines = np.zeros(len(specflux))
            dn4000_model = 0.
        else:
            # Get the best-fitting model without line-emission. Set
            # dust_emission=False for sedmodel_nolines since we only use it to get
            # Dn(4000) and the UV/optical continuum fluxes.
            sedmodel_nolines = CTools.build_stellar_continuum(
                input_templateflux_nolines, coeff, tauv=tauv,
                vdisp=None, dust_emission=False, dust_slope=dust_slope)
            desimodel_nolines = CTools.continuum_to_spectroscopy(sedmodel_nolines)

            # Get DN(4000).
            dn4000_model, _ = Photometry.get_dn4000(
                templates.wave, sedmodel_nolines, rest=True)

        return (tauv, dust_slope, coeff, sedmodel, sedmodel_nolines,
                desimodel_nolines, dn4000_model, resid)

    (tauv, dust_slope, coeff, sedmodel, sedmodel_nolines, desimodel_nolines, dn4000_model, resid) = \
        do_fit_full(objflam, specflux)

    if np.all(coeff == 0.):
        fitstats = {}
    else:
        fitstats = CTools.stellar_continuum_chi2(
            resid, ncoeff=nage, vdisp_fitted=False, split=len(specflux),
            ndof_spec=ndof_cont, ndof_phot=ndof_phot,
            tauv_fitted=not CTools.fixed_tauv,
            dust_slope_fitted=not CTools.fixed_dust_slope)

        if calvec is not None:
            # best-fitting tilt given the model; resid is (model - data)
            caltilt = -fluxcal_uncertainty * calvec.dot(resid[:npix]) / np.sqrt(1. + calvec.dot(calvec))
            log.info(f'Flux-calibration tilt {100.*caltilt:.2f}% (prior {100.*fluxcal_uncertainty:.2f}%) [{data["uniqueid"]}].')

    log.debug(fsftime('fit_fastspec', time.time()-t0,
                      context=f'nage={nage}, chi2_cont={fitstats.get("CHI2_CONT", 0.):.1f}, ndof_cont={ndof_cont:.0f}, '
                              f'chi2_phot={fitstats.get("CHI2_PHOT", 0.):.1f}, ndof_phot={ndof_phot:.0f}'))

    if specflux_monte is not None:
        res = [do_fit_full(*args) for args in zip(objflam_monte, specflux_monte)]

        (tauv_monte, dust_slope_monte, coeff_monte, sedmodel_monte, sedmodel_nolines_monte,
         desimodel_nolines_monte, dn4000_model_monte, _) = tuple(zip(*res))

        continuummodel_monte = np.vstack(desimodel_nolines_monte)

        # use the variance for tauv; see continuum_fastphot
        min_sigma = MIN_SIGMA['stellar']
        tauv_ivar = 0. if CTools.fixed_tauv else monte_ivar(
            tauv_monte, min_sigma=min_sigma['TAUV'], use_std=True)
        dust_slope_ivar = CTools.dust_slope_ivar(tauv, tauv_monte, dust_slope_monte)
        dn4000_model_ivar = monte_ivar(
            dn4000_model_monte, min_sigma=min_sigma['DN4000_MODEL'])
    else:
        coeff_monte = None
        tauv_monte = None
        sedmodel_monte = None
        sedmodel_nolines_monte = None
        desimodel_nolines_monte = None
        continuummodel_monte = None

        tauv_ivar = 0.
        dust_slope_ivar = 0.
        dn4000_model_ivar = 0.

    dn4000, dn4000_ivar = Photometry.get_dn4000(
        specwave, specflux, flam_ivar=specivar_nolinemask,
        redshift=redshift, rest=False, uniqueid=data['uniqueid'])

    # Get the smooth continuum.
    t0 = time.time()

    if np.all(coeff == 0.) or no_smooth_continuum:
        smoothcontinuum, smoothcontinuum_monte, smoothstats = CTools.no_smooth_continuum()
    else:
        smoothcontinuum, smoothcontinuum_monte, smoothstats = CTools.residual_continuum(
            desimodel_nolines, median_apercorr, specflux_monte=specflux_monte,
            continuummodel_monte=continuummodel_monte,
            smooth_knot_spacing=smooth_knot_spacing, connect_cameras=True, debug_plots=debug_plots)

        # mirror the nominal fit: no smooth continuum without a stellar continuum
        if smoothcontinuum_monte is not None:
            for imonte in range(nmonte):
                if not np.any(coeff_monte[imonte] != 0.):
                    smoothcontinuum_monte[imonte, :] = 0.

    log.debug(fsftime('smooth_continuum', time.time()-t0))

    return ContinuumFit(
        coeff=coeff, tauv=tauv, vdisp=vdisp, dn4000_model=dn4000_model,
        sedmodel=sedmodel, sedmodel_nolines=sedmodel_nolines, fitstats=fitstats,
        dust_slope=dust_slope, dust_slope_ivar=dust_slope_ivar,
        tauv_ivar=tauv_ivar, vdisp_ivar=vdisp_ivar, dn4000_model_ivar=dn4000_model_ivar,
        coeff_monte=coeff_monte, tauv_monte=tauv_monte, sedmodel_monte=sedmodel_monte,
        sedmodel_nolines_monte=sedmodel_nolines_monte,
        apercorr=median_apercorr, apercorrs=apercorrs, dn4000=dn4000, dn4000_ivar=dn4000_ivar,
        continuummodel=desimodel_nolines, smoothcontinuum=smoothcontinuum,
        smoothstats=smoothstats, specflux_monte=specflux_monte,
        continuummodel_monte=continuummodel_monte, smoothcontinuum_monte=smoothcontinuum_monte)


def continuum_fastqso(redshift, objflam, objflamivar, CTools, nmonte=NMONTE_DEFAULT,
                      rng=None, no_smooth_continuum=False, debug_plots=False,
                      smooth_knot_spacing=SMOOTH_KNOT_SPACING,
                      fluxcal_uncertainty=0.):
    """Fit the continuum of a quasar to spectroscopy and broadband photometry.

    The optical photometry is only used for the aperture correction, because
    quasars vary and their emission lines, which are not modeled here, affect the
    colors. The infrared photometry constrains the dust emission.

    Parameters
    ----------
    redshift, objflam, objflamivar, CTools, nmonte, rng, no_smooth_continuum, debug_plots, smooth_knot_spacing
        See :func:`continuum_fastspec`.
    fluxcal_uncertainty : float, optional
        See :func:`continuum_fastspec`. Defaults to zero, because the tilt is
        degenerate with the slope of the power law and tau(V).

    Returns
    -------
    :class:`ContinuumFit`
        Fitted parameters, model spectra, and uncertainties. The coefficients are
        the ones of :class:`fastspecfit.components.QuasarContinuum`.

    Notes
    -----
    This sets two items of ``CTools.data``, which are also used to fit the emission
    lines: ``forest``, the pixels blueward of ``FOREST_MAXWAVE``; and ``absorbed``, the
    pixels with absorption (see :data:`ABSORPTION_BITS`). If ``absorbed`` is already
    defined, then those pixels are masked from the start.

    """
    data = CTools.data
    zp1 = 1. + redshift

    specwave = np.hstack(data['wave'])
    specflux = np.hstack(data['flux'])
    specivar_nolinemask = np.hstack(data['ivar'])
    if np.any(specivar_nolinemask < 0.):
        errmsg = 'Some inverse variances are negative!'
        log.critical(errmsg)
        raise ValueError(errmsg)
    # Do not fit the Lyman-alpha forest, where the model is the power law multiplied
    # by the mean transmission of the intergalactic medium.
    forest = specwave <= 1216. * zp1
    data['forest'] = specwave < FOREST_MAXWAVE * zp1
    data.setdefault('absorbed', np.zeros(len(specwave), np.uint8))
    specivar = specivar_nolinemask * np.logical_not(np.hstack(data['linemask']) | forest)
    specistd = np.sqrt(specivar)

    log.info('Median spectral ' + ' '.join(
        [f'S/N_{cam}={snr:.2f}' for cam, snr in zip(data['cameras'], data['snr'])]))

    specflux_monte, objflam_monte = CTools.realizations(
        specflux, specivar_nolinemask, objflam, objflamivar, nmonte, rng)

    # The slope of the attenuation curve is always fixed.
    component = build_quasar_component(CTools.templates, redshift, CTools.igm, CTools.dust_slope)
    ncoeff, names = component.ncoeff, component.names

    npix, nwave = len(specwave), len(component.wave)
    phot_fitted = (objflamivar > 0.) & (CTools.phot_pre[1] > component.MIN_PHOTWAVE)

    if np.count_nonzero(specivar) < QuasarSolver.MINPIX:
        log.warning(f'Too few pixels to fit the continuum [{data["uniqueid"]}].')
        smoothcontinuum, _, smoothstats = CTools.no_smooth_continuum()
        apercorr, apercorrs = CTools.aperture_correction(np.zeros(nwave))
        return ContinuumFit(
            coeff=np.zeros(ncoeff), tauv=0., vdisp=0., dn4000_model=0.,
            sedmodel=np.zeros(nwave), sedmodel_nolines=np.zeros(nwave),
            apercorr=apercorr, apercorrs=apercorrs, continuummodel=np.zeros(npix),
            smoothcontinuum=smoothcontinuum, smoothstats=smoothstats,
            specflux_monte=specflux_monte, phot_fitted=phot_fitted,
            continuummodel_monte=None if specflux_monte is None else np.zeros((nmonte, npix)))

    # Fit the spectrum to reject absorption lines, get the width of the iron lines,
    # and estimate the aperture correction.
    t0 = time.time()
    tauv_bounds = CTools.tauv_bounds
    if redshift > component.TAUV_MAXREDSHIFT:
        tauv_bounds = (tauv_bounds[0], tauv_bounds[0])
    specsolver, specfit, absorbed = fit_quasar_spectrum(
        CTools, component, specflux, specistd, tauv_bounds=tauv_bounds, absorbed=data['absorbed'])
    data['absorbed'] = absorbed
    nabsorbed = np.count_nonzero((absorbed > 0) & (specivar_nolinemask > 0.))
    fe_sigma, contmodel = specfit[2], specfit[4]
    specistd = specsolver.specistd

    log.info(f'Rejected {nabsorbed:,d} pixels with absorption [{data["uniqueid"]}].')
    log.debug(fsftime('fit_quasar_spectrum', time.time()-t0))

    fe_sigma_ivar = 0.
    if not specsolver.fixed_fe_sigma and specflux_monte is not None:
        fe_sigma_ivar = monte_ivar([specsolver.solve(specflux=flux, start=specfit[:3])[2] for flux in specflux_monte],
                                   min_sigma=MIN_SIGMA['quasar']['FE_SIGMA'], use_std=True)

    median_apercorr, apercorrs = CTools.aperture_correction(contmodel)

    calvec = None
    if fluxcal_uncertainty > 0.:
        calerr = CTools.fluxcal_error(contmodel, fluxcal_uncertainty)
        calvec = calerr * specistd
        if specflux_monte is not None:
            specflux_monte += rng.normal(size=nmonte)[:, np.newaxis] * calerr

    # Scale the typical dust emission to the infrared flux which is not from the
    # other components (or at least some of it), to set the width of the prior.
    objflamistd = np.sqrt(objflamivar) * phot_fitted
    hot, warm = component.fixed()[-2:]
    dustphot = CTools.continuum_to_photometry(hot + component.WARM_HOT_RATIO * warm) * objflamistd
    hotdust = 0.
    if np.any(dustphot > 0.):
        def scale(flam):
            return dustphot.dot(flam * objflamistd) / dustphot.dot(dustphot)
        total = scale(objflam)
        excess = total - median_apercorr * scale(CTools.continuum_to_photometry(contmodel))
        hotdust = max(excess, 0.1 * total, 0.)

    # Now fit the spectrum and infrared photometry with the width of the iron lines
    # fixed.
    t0 = time.time()
    solver = QuasarSolver(CTools, component, specistd / median_apercorr, objflamistd=objflamistd,
                          calvec=calvec, hotdust=hotdust, tauv_bounds=tauv_bounds,
                          fe_sigma_bounds=(fe_sigma, fe_sigma),
                          fit_host=specsolver.keep[names.index('HOST')])

    def do_fit(objflam, specflux, prior=0., start=None):
        slope, tauv, _, coeff, sedmodel, resid = solver.solve(
            objflam=objflam, specflux=specflux * median_apercorr, prior=prior, start=start)
        powerlaw = coeff[0] * component.powerlaw(slope, tauv)[0]
        return slope, tauv, coeff, sedmodel, powerlaw, CTools.continuum_to_spectroscopy(sedmodel), resid

    slope, tauv, coeff, sedmodel, powerlaw, desimodel, resid = do_fit(objflam, specflux)

    fitstats = {}
    if np.any(coeff > 0.):
        nfree = (np.count_nonzero(solver.keep) + 1 + int(not solver.fixed_tauv) +
                 int(not specsolver.fixed_fe_sigma))
        fitstats = CTools.stellar_continuum_chi2(
            resid, ncoeff=nfree, vdisp_fitted=False, split=npix, tauv_fitted=False,
            ndof_spec=np.count_nonzero(specistd), ndof_phot=np.count_nonzero(phot_fitted))

    # A flux of zero can be a measurement, but not without any data.
    fitted = dict(zip(names, solver.keep))
    columns = {'PL_SLOPE': slope, 'TAUV': tauv, 'FE_SIGMA': fe_sigma, 'FE_SIGMA_IVAR': fe_sigma_ivar,
               'DUST_SLOPE': component.dust_slope, 'NPIX_ABSORBED': nabsorbed}
    columns.update({component.COLUMNS[name]: val for name, val in zip(names, coeff)})
    hostflux = coeff[names.index('HOST')]
    columns['HOST_COEFF'] = hostflux * component.hostweights
    columns['HOST_FLUX_5100'] = hostflux * component.host_ratio

    if specflux_monte is not None:
        prior_monte = rng.normal(size=nmonte)
        best = (slope, tauv, fe_sigma)
        (slope_monte, tauv_monte, coeff_monte, sedmodel_monte, powerlaw_monte, desimodel_monte, _) = \
            tuple(zip(*[do_fit(*args, start=best) for args in zip(objflam_monte, specflux_monte, prior_monte)]))
        continuummodel_monte = np.vstack(desimodel_monte)

        min_sigma = MIN_SIGMA['quasar']
        columns['PL_SLOPE_IVAR'] = monte_ivar(slope_monte, min_sigma=min_sigma['PL_SLOPE'], use_std=True)
        if not solver.fixed_tauv:
            columns['TAUV_IVAR'] = monte_ivar(tauv_monte, min_sigma=min_sigma['TAUV'], use_std=True)
        dustscale = component.PL_WAVE * zp1
        relflux = {'PL': 1., 'BALMER': 1., 'HOST': 1., 'FE_UV': 400. * zp1, 'FE_OPT': 250. * zp1,
                   'HOT': dustscale, 'WARM': dustscale}
        for name, val_monte in zip(names, np.array(coeff_monte).T):
            col = component.COLUMNS[name]
            if fitted[name]:
                columns[f'{col}_IVAR'] = monte_ivar(
                    val_monte, min_sigma=min_sigma[col] * coeff[0] * relflux[name], use_std=True)
        if fitted['HOST']:
            columns['HOST_FLUX_5100_IVAR'] = columns['HOST_FLUX_4200_IVAR'] / component.host_ratio**2
    else:
        coeff_monte, tauv_monte, sedmodel_monte = None, None, None
        powerlaw_monte, continuummodel_monte = None, None

    log.info(f'Power-law slope={slope:.2f}, tau(V)={tauv:.2f}, iron sigma={fe_sigma:.0f} km/s, ' +
             ', '.join(f'{component.COLUMNS[name]}={val:.4g}' for name, val in zip(names, coeff)))
    log.debug(fsftime('fit_fastqso', time.time()-t0))

    t0 = time.time()
    if not np.any(coeff > 0.) or no_smooth_continuum:
        smoothcontinuum, smoothcontinuum_monte, smoothstats = CTools.no_smooth_continuum()
    else:
        smoothcontinuum, smoothcontinuum_monte, smoothstats = CTools.residual_continuum(
            desimodel, median_apercorr, specflux_monte=specflux_monte,
            continuummodel_monte=continuummodel_monte, absorbed=(absorbed > 0) | forest, connect_cameras=True,
            smooth_knot_spacing=smooth_knot_spacing, debug_plots=debug_plots)
    log.debug(fsftime('smooth_continuum', time.time()-t0))

    return ContinuumFit(
        coeff=coeff, tauv=tauv, vdisp=0., dn4000_model=0.,
        sedmodel=sedmodel, sedmodel_nolines=sedmodel, fitstats=fitstats,
        coeff_monte=coeff_monte, tauv_monte=tauv_monte, sedmodel_monte=sedmodel_monte,
        sedmodel_nolines_monte=sedmodel_monte, apercorr=median_apercorr, apercorrs=apercorrs,
        continuummodel=desimodel, smoothcontinuum=smoothcontinuum, smoothstats=smoothstats,
        specflux_monte=specflux_monte, continuummodel_monte=continuummodel_monte,
        smoothcontinuum_monte=smoothcontinuum_monte, lumsmodel=powerlaw,
        lumsmodel_monte=powerlaw_monte, columns=columns, phot_fitted=phot_fitted)


def _write_stellar_fit(specphot, fit, CTools):
    """Write the coefficients, velocity dispersion, and Dn(4000)."""
    templates = CTools.templates
    vdisp = fit.vdisp

    specphot['COEFF'][CTools.agekeep] = fit.coeff
    vdisp_intrinsic = np.sqrt(vdisp**2 + templates.SIGMA_C3K**2)
    specphot['VDISP'] = vdisp_intrinsic
    # Always write the best-fitting value; an inverse variance of zero means that
    # it was not measured.
    specphot['DN4000_MODEL'] = fit.dn4000_model
    if fit.dn4000_model != 0. and fit.dn4000_model_ivar < F32MAX:
        specphot['DN4000_MODEL_IVAR'] = fit.dn4000_model_ivar

    # not in the output of the photometry-only modes
    if fit.continuummodel is not None:
        specphot['DN4000_OBS'] = fit.dn4000
        specphot['DN4000_IVAR'] = fit.dn4000_ivar
        # Avoid a divide-by-zero (e.g. a fixed vdisp=0 kernel; see issue
        # #266) when there is no uncertainty to propagate in the first place.
        if fit.vdisp_ivar > 0.:
            specphot['VDISP_IVAR'] = fit.vdisp_ivar * (vdisp_intrinsic / vdisp)**2
        else:
            specphot['VDISP_IVAR'] = 0.


def _write_stellar_properties(specphot, fit, CTools, debug_plots=False):
    """Write the physical properties of the stellar populations."""
    data, templates = CTools.data, CTools.templates
    coeff, tauv, vdisp = fit.coeff, fit.tauv, fit.vdisp
    nmonte = 0 if fit.coeff_monte is None else len(fit.coeff_monte)

    # get the SPS properties
    tinfo = templates.info[CTools.agekeep]
    mstars = tinfo['mstar'].value # [current mass in stars, Msun]
    mstars_zzsun = mstars * 10.**tinfo['zzsun'].value
    agelum = templates.agelum[CTools.agekeep] # [flux density near 5500 A]
    agelum_age = agelum * tinfo['age'].value
    if 'dt' in tinfo.colnames:
        sfr_dt = 100e6  # [yr]
        tage, dt = tinfo['age'].value, tinfo['dt'].value
        sfrs = np.clip((np.minimum(tage + dt / 2., sfr_dt) - (tage - dt / 2.)) / dt, 0., 1.) / sfr_dt # averaged over 100 Myr
    else:
        # old templates (<v2.1.0) lack dt; fall back to sp.sfr-based estimate (~30 Myr)
        sfrs = tinfo['sfr'].value

    def _get_sps_properties(coeff):
        masstot = coeff.dot(mstars)
        coefftot = np.sum(coeff)
        if masstot > 0. and coefftot > 0.:
            logmstar = np.log10(CTools.massnorm * masstot)
            zzsun = np.log10(coeff.dot(mstars_zzsun) / masstot) # mass-weighted
            age = coeff.dot(agelum_age) / coeff.dot(agelum) / 1e9 # light-weighted at 5500 A [Gyr]
            sfr = CTools.massnorm * coeff.dot(sfrs) # [Msun/yr]
        else:
            logmstar, zzsun, age, sfr = 0., 0., 0., 0.
        return age, zzsun, logmstar, sfr

    age, zzsun, logmstar, sfr = _get_sps_properties(coeff)
    specphot['TAUV'] = tauv
    if fit.tauv_ivar < F32MAX:
        specphot['TAUV_IVAR'] = fit.tauv_ivar
    specphot['DUST_SLOPE'] = fit.dust_slope
    if fit.dust_slope_ivar < F32MAX:
        specphot['DUST_SLOPE_IVAR'] = fit.dust_slope_ivar
    specphot['AGE'] = age
    specphot['ZZSUN'] = zzsun
    specphot['LOGMSTAR'] = logmstar
    specphot['SFR'] = sfr

    if fit.coeff_monte is not None:
        res = [_get_sps_properties(c) for c in fit.coeff_monte]
        age_monte, zzsun_monte, logmstar_monte, sfr_monte = tuple(zip(*res))

        min_sigma = MIN_SIGMA['stellar']
        for col, val_monte, min_sigma1 in (
                ('AGE', age_monte, min_sigma['AGE']),
                ('ZZSUN', zzsun_monte, 0.),
                ('LOGMSTAR', logmstar_monte, 0.),
                ('SFR', sfr_monte, min_sigma['SFR'] * 10.**logmstar)):
            # Like tauv, the age and SFR can pile up near a lower limit.
            val_ivar = monte_ivar(val_monte, min_sigma=min_sigma1,
                                  use_std=col in ('AGE', 'SFR'))
            if val_ivar < F32MAX:
                specphot[f'{col}_IVAR'] = val_ivar

        # optional debugging plot
        if debug_plots:
            from fastspecfit.qa import _corner_plot

            zzsun_sigma = percentile_sigma(zzsun_monte)
            tauv_sigma = np.nanstd(fit.tauv_monte)
            sfr_sigma = np.nanstd(sfr_monte)
            logmstar_sigma = percentile_sigma(logmstar_monte)
            age_sigma = np.nanstd(age_monte)

            truths = [zzsun, tauv, sfr, logmstar, age]
            sigmas = [zzsun_sigma, tauv_sigma, sfr_sigma, logmstar_sigma, age_sigma]
            sig = [max(5.*zzsun_sigma, 0.1), max(5.*tauv_sigma, 0.005), max(5.*sfr_sigma, 3),
                   max(5.*logmstar_sigma, 0.1), max(5.*age_sigma, 0.005)]
            _corner_plot(
                plotdata=np.vstack((zzsun_monte, fit.tauv_monte, sfr_monte,
                                    logmstar_monte, age_monte)).T,
                bins=max(nmonte // 3, 10),
                ranges=[(v-s, v+s) for v, s in zip(truths, sig)],
                labels=[r'$Z/Z_{\odot}$', r'$\tau_{V}$',
                        r'SFR ($M_{\odot}/\mathrm{yr}$)',
                        '\n'+r'$\log_{10}(M/M_{\odot})$', 'Age (Gyr)'],
                titles=[r'$Z/Z_{\odot}$='+f'{zzsun:.1f}'+r'$\pm$'+f'{zzsun_sigma:.1f}',
                        r'$\tau_{V}$='+f'{tauv:.2f}'+r'$\pm$'+f'{tauv_sigma:.2f}',
                        r'SFR='+f'{sfr:.1f}'+r'$\pm$'+f'{sfr_sigma:.1f}'+r' $M_{\odot}/\mathrm{yr}$',
                        r'$\log_{10}(M/M_{\odot})$='+f'{logmstar:.2f}'+r'$\pm$'+f'{logmstar_sigma:.2f}',
                        f'Age={age:.2f}'+r'$\pm$'+f'{age_sigma:.2f} Gyr'],
                truths=truths, sigmas=sigmas,
                suptitle=f'SPS Properties: {data["uniqueid"]}',
                pngfile=f'qa-sps-properties-{data["uniqueid"]}.png',
                subplots_adjust=dict(left=0.1, right=0.92, bottom=0.1,
                                     top=0.95, wspace=0.14, hspace=0.14),
            )


    msg = []
    for label, units, val, col in zip(['vdisp', 'log(M/Msun)', 'tau(V)', 'Age', 'SFR', 'Z/Zsun'],
                                      [' km/s', '', '', ' Gyr', ' Msun/yr', ''],
                                      [vdisp, logmstar, tauv, age, sfr, zzsun],
                                      ['VDISP', 'LOGMSTAR', 'TAUV', 'AGE', 'SFR', 'ZZSUN']):
        ivarcol = f'{col}_IVAR'
        if ivarcol in specphot.value.dtype.names:
            val_ivar = specphot[ivarcol]
            var_msg = f'+/-{1./np.sqrt(val_ivar):.2f}' if val_ivar > 0. else ''
        else:
            var_msg = ''
        msg.append(f'{label}={val:.2f}{var_msg}{units}')
    if not CTools.fixed_dust_slope:
        sigma = f'+/-{1./np.sqrt(fit.dust_slope_ivar):.2f}' if fit.dust_slope_ivar > 0. else ''
        msg.append(f'dust slope={fit.dust_slope:.2f}{sigma}')
    log.info(' '.join(msg))


def continuum_specfit(data, fastfit, specphot, templates, igm, phot,
                      nmonte=NMONTE_DEFAULT, seed=1, constrain_age=False,
                      no_smooth_continuum=False, fitstack=False,
                      fastphot=False, debug_plots=False, vdisp_nbin=6,
                      tauv_bounds=TAUV_BOUNDS, smooth_knot_spacing=SMOOTH_KNOT_SPACING,
                      fluxcal_uncertainty=FLUXCAL_UNCERTAINTY,
                      dust_slope_bounds=(DUST_SLOPE, DUST_SLOPE), components=('stellar',)):
    """Fit the continuum of a single object.

    Parameters
    ----------
    data : :class:`dict`
        Dictionary of input spectroscopy (plus ancillary data) populated by
        :func:`fastspecfit.io.DESISpectra.read`.
    vdisp_nbin : int, optional
        Number of grid points for the velocity dispersion chi2 scan.
        Defaults to 6.
    tauv_bounds : tuple, optional
        Lower and upper bounds on tau(V); equal bounds fix tau(V). Defaults
        to :data:`~fastspecfit.templates.TAUV_BOUNDS`.
    smooth_knot_spacing : float, optional
        Approximate knot spacing of the smooth-continuum spline in Angstroms.
        Defaults to :data:`~fastspecfit.util.SMOOTH_KNOT_SPACING`.
    fluxcal_uncertainty : float, optional
        Fractional uncertainty of the flux calibration at either end of the
        spectrum, modeled as a linear tilt (see :func:`continuum_fastspec`).
        Defaults to :data:`~fastspecfit.util.FLUXCAL_UNCERTAINTY`.
    dust_slope_bounds : tuple, optional
        Lower and upper bounds on the slope of the dust attenuation curve; equal
        bounds fix it. Defaults to fixed at
        :data:`~fastspecfit.templates.DUST_SLOPE`.
    components : tuple of str, optional
        Continuum components to fit; see :class:`fastspecfit.modes.FitMode`.
        Defaults to ``('stellar',)``.

    Returns
    -------
    :class:`astropy.table.Table`
        Table with all the continuum-fitting results with columns documented
        in :func:`init_output`.

    Notes
    -----
      - Consider using cross-correlation to update the redrock redshift.
      - We solve for velocity dispersion if ...

    """
    tall = time.time()

    redshift = data['redshift']
    if redshift <= 0.:
        log.warning(f'Input redshift not defined, zero, or negative [{data["uniqueid"]}].')

    if fitstack:
        FLUXNORM = 1.
    else:
        from fastspecfit.util import FLUXNORM

    objflam = data['photometry']['flam'].value * FLUXNORM
    objflamivar = (data['photometry']['flam_ivar'].value / FLUXNORM**2) * data['bands_to_fit']

    bad = ~np.isfinite(objflam)
    if np.any(bad):
        log.warning(f'Masking {np.sum(bad):,d} photometric band(s) with non-finite flux [{data["uniqueid"]}].')
        objflam[bad] = 0.
        objflamivar[bad] = 0.

    if np.any(data['bands_to_fit']):
        # Require at least one *optical* photometric band; do not just fit the
        # IR because we will not be able to compute the aperture correction.
        lambda_eff = data['photometry']['lambda_eff'].value
        opt = ((lambda_eff > 3e3) & (lambda_eff < 1e4))
        if np.all(objflamivar[opt] == 0.):
            log.warning(f'All optical bands are masked; masking all photometry [{data["uniqueid"]}].')
            objflamivar[:] = 0.

    # Instantiate the continuum tools class.
    CTools = ContinuumTools(data, templates, phot, igm, fastphot=fastphot,
                            vdisp_bounds=templates.vdisp_bounds,
                            vdisp_nbin=vdisp_nbin, tauv_bounds=tauv_bounds,
                            fluxnorm=FLUXNORM, constrain_age=constrain_age,
                            dust_slope_bounds=dust_slope_bounds)

    # Instantiate the random-number generator.
    if nmonte > 0:
        rng = np.random.default_rng(seed=seed)
    else:
        rng = None

    if fastphot:
        # Photometry-only fitting.
        fit = continuum_fastphot(redshift, objflam, objflamivar, CTools,
                                 uniqueid=data['uniqueid'], debug_plots=debug_plots,
                                 nmonte=nmonte, rng=rng)
    elif 'quasar' in components:
        fit = continuum_fastqso(redshift, objflam, objflamivar, CTools,
                                nmonte=nmonte, rng=rng, debug_plots=debug_plots,
                                no_smooth_continuum=no_smooth_continuum,
                                smooth_knot_spacing=smooth_knot_spacing,
                                fluxcal_uncertainty=fluxcal_uncertainty)
    else:
        fit = continuum_fastspec(redshift, objflam, objflamivar, CTools,
                                 nmonte=nmonte, rng=rng, uniqueid=data['uniqueid'],
                                 debug_plots=debug_plots, no_smooth_continuum=no_smooth_continuum,
                                 smooth_knot_spacing=smooth_knot_spacing,
                                 fluxcal_uncertainty=fluxcal_uncertainty)

    if not fastphot:
        data['apercorr'] = fit.apercorr # needed for the line-fitting

        # populate the output table
        for icam, cam in enumerate(np.atleast_1d(data['cameras'])):
            fastfit[f'SNR_{cam.upper()}'] = data['snr'][icam]

        # Cameras without data are not in data['cameras'], so their columns
        # stay at zero.
        msg = ['Smooth continuum (delta-chi2, ndof, rms):']
        for icam, cam in enumerate(np.atleast_1d(data['cameras'])):
            dchi2, ndof, rms = fit.smoothstats['dchi2'][icam], fit.smoothstats['ndof'][icam], fit.smoothstats['rms'][icam]
            fastfit[f'DELTA_SMOOTHCHI2_{cam.upper()}'] = dchi2
            fastfit[f'DELTA_SMOOTHNDOF_{cam.upper()}'] = ndof
            fastfit[f'SMOOTHRMS_{cam.upper()}'] = 100. * rms # [%]
            # zero-padded; divide out the aperture correction, as for the
            # smooth continuum itself (below)
            knots, splcoeff = fit.smoothstats['knots'][icam], fit.smoothstats['coeff'][icam]
            fastfit[f'SMOOTHKNOTS_{cam.upper()}'][:len(knots)] = knots
            fastfit[f'SMOOTHCOEFF_{cam.upper()}'][:len(splcoeff)] = splcoeff / fit.apercorr
            msg.append(f'{cam}=({dchi2:.1f}, {ndof}, {100.*rms:.3f}%)')
        log.info(' '.join(msg))

    specphot['SEED'] = seed
    if 'stellar' in components:
        _write_stellar_fit(specphot, fit, CTools)
    for col, val in fit.columns.items():
        if not col.endswith('_IVAR') or val < F32MAX:
            specphot[col] = val
    # zero if there is no fit; photometry-only modes do not have *CHI2_CONT
    for col, val in fit.fitstats.items():
        if col in specphot.value.dtype.names:
            specphot[col] = val
    # Record which bands were fit; the number of bits set equals NDATA_PHOT.
    if fit.fitstats:
        phot_fitted = objflamivar > 0. if fit.phot_fitted is None else fit.phot_fitted
        specphot['PHOT_FITBITS'] = np.sum(1 << np.where(phot_fitted)[0])

    if not fastphot:
        # add the initial line-masking parameters to the output table
        fastfit['INIT_SIGMA_UV'] = data['linesigma_broad']
        fastfit['INIT_SIGMA_NARROW'] = data['linesigma_narrow']
        fastfit['INIT_SIGMA_BALMER'] = data['linesigma_balmer_broad']
        fastfit['INIT_VSHIFT_UV'] = data['linevshift_broad']
        fastfit['INIT_VSHIFT_NARROW'] = data['linevshift_narrow']
        fastfit['INIT_VSHIFT_BALMER'] = data['linevshift_balmer_broad']

        fastfit['APERCORR'] = fit.apercorr
        for iband, band in enumerate(phot.synth_bands):
            fastfit[f'APERCORR_{band.upper()}'] = fit.apercorrs[iband]

    # no observed bandpass (zero is a valid index), e.g., if there is no fit
    for band, shift in zip(phot.absmag_bands, phot.band_shift):
        specphot[f'KCORR{int(10*shift):02d}_OBSBAND_{band.upper()}'] = -1

    # Compute K-corrections, rest-frame quantities, and physical properties.
    if not np.all(fit.coeff == 0.):

        def synthesize(sedmodel, sedmodel_nolines, lumsmodel=None, debug_plots=False):
            synth_absmag, synth_maggies_rest = phot.synth_absmag(
                redshift, data['dmodulus'], CTools.ztemplatewave,
                sedmodel)

            lums, cfluxes = CTools.continuum_fluxes(
                sedmodel_nolines, uniqueid=data['uniqueid'],
                debug_plots=debug_plots)
            if lumsmodel is not None:
                lums, _ = CTools.continuum_fluxes(lumsmodel, uniqueid=data['uniqueid'])

            return synth_absmag, synth_maggies_rest, lums, cfluxes

        synth_absmag, synth_maggies_rest, lums, cfluxes = synthesize(
            fit.sedmodel, fit.sedmodel_nolines, fit.lumsmodel, debug_plots=debug_plots)

        kcorr, absmag, ivarabsmag, synth_bestmaggies, obsband = phot.kcorr_and_absmag(
            data['photometry']['nanomaggies'].value,
            data['photometry']['nanomaggies_ivar'].value,
            redshift, data['dmodulus'], data['photsys'],
            CTools.ztemplatewave, fit.sedmodel, synth_absmag,
            synth_maggies_rest, bands_to_fit=data['bands_to_fit'])

        for iband, (band, shift) in enumerate(zip(phot.absmag_bands, phot.band_shift)):
            band = band.upper()
            shift = int(10*shift)
            specphot[f'KCORR{shift:02d}_{band}'] = kcorr[iband] # * u.mag
            specphot[f'KCORR{shift:02d}_OBSBAND_{band}'] = obsband[iband]
            specphot[f'ABSMAG{shift:02d}_{band}'] = absmag[iband] # * u.mag
            specphot[f'ABSMAG{shift:02d}_SYNTH_{band}'] = synth_absmag[iband] # * u.mag
            specphot[f'ABSMAG{shift:02d}_IVAR_{band}'] = ivarabsmag[iband] # / (u.mag**2)

        for iband, band in enumerate(phot.bands):
            specphot[f'FLUX_SYNTH_PHOTMODEL_{band.upper()}'] = 1e9 * synth_bestmaggies[iband] # * u.nanomaggy

        lumskeys, _ = CTools.lums_keys()
        for ikey, key in enumerate(lumskeys):
            specphot[key] = lums[ikey]

        cfluxeskeys, _ = CTools.cfluxes_keys()
        for ikey, key in enumerate(cfluxeskeys):
            specphot[key] = cfluxes[ikey]

        # Get the inverse variances via Monte Carlo.
        if fit.sedmodel_monte is not None:
            lumsmodel_monte = [None] * nmonte if fit.lumsmodel_monte is None else fit.lumsmodel_monte
            res = [synthesize(*models) for models in
                   zip(fit.sedmodel_monte, fit.sedmodel_nolines_monte, lumsmodel_monte)]
            synth_absmag_monte, _, lums_monte, cfluxes_monte = tuple(zip(*res))

            for band, shift, ivar in zip(phot.absmag_bands, phot.band_shift, monte_ivar(synth_absmag_monte)):
                if 0. < ivar < F32MAX:
                    band = band.upper()
                    shift = int(10*shift)
                    specphot[f'ABSMAG{shift:02d}_SYNTH_IVAR_{band}'] = ivar

            for lumkey, ivar in zip(lumskeys, monte_ivar(lums_monte)):
                if 0. < ivar < F32MAX:
                    specphot[f'{lumkey}_IVAR'] = ivar

            for cfluxkey, ivar in zip(cfluxeskeys, monte_ivar(cfluxes_monte)):
                if 0. < ivar < F32MAX:
                    specphot[f'{cfluxkey}_IVAR'] = ivar

        if 'stellar' in components:
            _write_stellar_properties(specphot, fit, CTools, debug_plots=debug_plots)

    log.debug(fsftime('continuum_specfit', time.time()-tall))

    if fastphot:
        return fit.sedmodel, None, None, None, None
    else:
        # divide out the aperture correction
        continuummodel = fit.continuummodel / fit.apercorr
        smoothcontinuum = fit.smoothcontinuum / fit.apercorr
        continuummodel_monte = fit.continuummodel_monte
        if continuummodel_monte is not None:
            continuummodel_monte = continuummodel_monte / fit.apercorr
        smoothcontinuum_monte = fit.smoothcontinuum_monte
        if smoothcontinuum_monte is not None:
            smoothcontinuum_monte = smoothcontinuum_monte / fit.apercorr

        return (continuummodel, smoothcontinuum, continuummodel_monte,
                smoothcontinuum_monte, fit.specflux_monte)
