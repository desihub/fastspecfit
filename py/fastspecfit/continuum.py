"""
fastspecfit.continuum
=====================
Methods and tools for continuum-fitting.

"""
import time
import numpy as np
from numba import jit

from fastspecfit.logger import log
from fastspecfit.photometry import Photometry
from fastspecfit.templates import Templates, VDISP_NOMINAL, VDISP_BOUNDS, TAUV_BOUNDS
from fastspecfit.util import (
    C_LIGHT, TINY, F32MAX, FLUXNORM, MASSNORM, NMONTE_DEFAULT,
    SMOOTH_KNOT_SPACING,
    quantile, median, var2ivar, trapz_rebin, trapz_rebin_pre,
    _trapz_rebin_batch, fsftime, _uid)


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
    tauv_guess : float, optional
        Initial guess for the V-band optical depth. Defaults to 0.1.
    vdisp_guess : float, optional
        Initial guess for the velocity dispersion kernel in km/s.
        Defaults to :data:`~fastspecfit.templates.VDISP_NOMINAL`.
    tauv_bounds : tuple, optional
        Lower and upper bounds on tau(V); equal bounds fix tau(V). Defaults
        to :data:`~fastspecfit.templates.TAUV_BOUNDS`.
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
    def __init__(self, data, templates, phot, igm, tauv_guess=0.1,
                 vdisp_guess=VDISP_NOMINAL, tauv_bounds=TAUV_BOUNDS,
                 vdisp_bounds=VDISP_BOUNDS, vdisp_nbin=6,
                 fluxnorm=FLUXNORM, massnorm=MASSNORM, fastphot=False,
                 constrain_age=False):

        self.phot = phot
        self.templates = templates
        self.data = data

        self.massnorm = massnorm  # stellar mass normalization factor [Msun]
        self.fluxnorm = fluxnorm  # flux normalization factor [erg/s/cm2/A]

        self.tauv_guess = tauv_guess
        self.vdisp_guess = vdisp_guess
        self.tauv_bounds = tauv_bounds
        # Equal tauv_bounds signals a fixed (not fitted) tau(V).
        self.fixed_tauv = (tauv_bounds[0] == tauv_bounds[1])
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
                         flux_monte=None, debug_plots=False, return_stats=False):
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


        def _smooth_percamera(camwave, camflux, camivar, camlinemask, camflux_monte=None):

            smoothflux = np.zeros_like(camflux)
            if camflux_monte is None:
                smoothflux_monte = None
            else:
                smoothflux_monte = np.zeros_like(camflux_monte)
            rejected = np.zeros(len(camflux), bool)
            knotwave, knotflux = np.array([]), np.array([])
            dchi2, ndof = 0., 0 # no smooth continuum

            # Mask nmaskpix (presumably noisy) pixels from the edge
            # of each per-camera spectrum.
            cammask = (camlinemask | (camivar <= 0.))
            cammask[:nmaskpix] = True
            cammask[-nmaskpix:] = True
            good = _trim_ends(np.logical_not(cammask))

            # corner case for very wacky spectra
            if np.sum(good) < nminpix:
                return knotwave, knotflux, smoothflux, smoothflux_monte, rejected, dchi2, ndof

            # The knots depend on the mask but not on the flux, so they are
            # the same for every Monte Carlo realization.
            minwave, maxwave = camwave[good][[0, -1]]
            nknot = max(int(np.round((maxwave - minwave) / smooth_knot_spacing)), 1)
            allknots = np.linspace(minwave, maxwave, nknot + 1)[1:-1]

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
                    return knotwave, knotflux, smoothflux, smoothflux_monte, rejected, dchi2, ndof

                # Reject outliers using a robust estimate of the scatter,
                # which can exceed unity when the residuals are dominated by
                # template mismatch rather than noise.
                chi = np.zeros_like(camflux)
                chi[good] = (camflux[good] - spl(camwave[good])) * camistd[good]
                clo, chi_hi = quantile(chi[good], (0.25, 0.75))
                sig = (chi_hi - clo) / 1.349 # robust sigma
                if sig <= 0.:
                    break

                newfitmask = good & (np.abs(chi) < clip_sigma * sig)
                if np.sum(newfitmask) < nminpix or np.all(newfitmask == fitmask):
                    break
                fitmask = newfitmask

            # Evaluate on the original wavelength vector, with constant
            # extrapolation.
            smoothflux = spl(np.clip(camwave, minwave, maxwave))
            if not np.all(np.isfinite(smoothflux)):
                log.warning(f'Smooth-continuum spline is not finite [{uniqueid}].')
                return knotwave, knotflux, np.zeros_like(camflux), smoothflux_monte, rejected, dchi2, ndof

            # very important!
            camgaps = (camflux == 0.) & (camivar == 0.)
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
                    smoothflux_monte = spl_monte(np.clip(camwave, minwave, maxwave)).T
                    smoothflux_monte[:, camgaps] = 0.
                    # no smooth continuum for a realization which is not finite
                    smoothflux_monte[~np.all(np.isfinite(smoothflux_monte), axis=1), :] = 0.

            knotwave = np.hstack((minwave, knots, maxwave))
            knotflux = spl(knotwave)

            # outliers rejected from the final fit (for the QA)
            rejected = good & ~usedmask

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

            return knotwave, knotflux, smoothflux, smoothflux_monte, rejected, dchi2, ndof

        ncam = len(camerapix)
        stats = {'dchi2': np.zeros(ncam), 'ndof': np.zeros(ncam, int)}

        smooth_wave, smooth_flux, smoothcontinuum, smoothcontinuum_monte, rejected = [], [], [], [], []
        for icam, (ss, ee) in enumerate(camerapix):
            (smooth_wave1, smooth_flux1, smoothcontinuum1, smoothcontinuum_monte1, rejected1,
             stats['dchi2'][icam], stats['ndof'][icam]) = _smooth_percamera(
                 wave[ss:ee], flux[ss:ee], ivar[ss:ee], linemask[ss:ee],
                 None if flux_monte is None else flux_monte[:, ss:ee])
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
        from fastspecfit.util import sigmaclip

        def _get_cflux(cwave, linear_fit=False, siglo=2., sighi=2.,
                       ignore_core=False, return_slope=False):
            # continuum flux in 10**-17 erg/s/cm2/A

            lo = np.searchsorted(templatewave, cwave - width1, 'right')
            hi = np.searchsorted(templatewave, cwave + width1, 'left')
            lo2 = np.searchsorted(templatewave, cwave - width2, 'right')
            hi2 = np.searchsorted(templatewave, cwave + width2, 'left')

            if ignore_core:
                ylo, lomask = sigmaclip(continuum[lo2:lo], low=siglo, high=sighi)
                yhi, himask = sigmaclip(continuum[hi:hi2], low=siglo, high=sighi)
                xlo = templatewave[lo2:lo][lomask]
                xhi = templatewave[hi:hi2][himask]
                xfit = np.hstack((xlo, xhi))
                yfit = np.hstack((ylo, yhi))
            else:
                yfit, mask = sigmaclip(continuum[lo2:hi2], low=siglo, high=sighi)
                xfit = templatewave[lo2:hi2][mask]

            if linear_fit:
                slope, cflux = np.polyfit(xfit - cwave, yfit, 1)
            else:
                slope = None
                cflux = median(yfit)

            if return_slope:
                return cflux, slope
            else:
                return cflux

        llabels, lcwaves = self.lums_keys()
        flabels, fcwaves = self.cfluxes_keys()

        lums = np.zeros(len(lcwaves))
        cfluxes = np.zeros(len(fcwaves))

        redshift = self.data['redshift']
        if redshift <= 0.0:
            log.warning(f'Input redshift not defined, zero, or negative [{_uid(self.data)}].')
            return lums, cfluxes

        templatewave = self.templates.wave

        # compute the model continuum flux at 1500 and 2800 A (to facilitate UV
        # luminosity-based SFRs) and at the positions of strong nebular emission
        # lines [OII], Hbeta, [OIII], and Halpha
        dlum = self.data['dluminosity']
        dfactor = (1. + redshift) * 4. * np.pi * (3.08567758e24 * dlum)**2 / self.fluxnorm

        for ilum, (cwave, label) in enumerate(zip(lcwaves, llabels)):
            cflux = _get_cflux(cwave, linear_fit=True) * dfactor # [monochromatic luminosity in erg/s/A]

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
            cfluxes[icflux] = _get_cflux(cwave, linear_fit=True, ignore_core=ignore_core)

        # simple QA
        if debug_plots:
            import matplotlib.pyplot as plt
            import seaborn as sns

            pngfile = f'qa-continuum-fluxes-{uniqueid}.png'
            sns.set(context='talk', style='ticks', font_scale=0.6)

            templatewave = self.templates.wave

            labels = np.hstack((llabels, flabels))
            cwaves = np.hstack((lcwaves, fcwaves))
            #linear_fits = np.hstack(([True] * len(lcwaves), [False] * len(fcwaves)))
            linear_fits = [True] * len(labels)
            ncwaves = len(cwaves)

            ncols = 3
            nrows = int(np.ceil(ncwaves / ncols))

            fig, ax = plt.subplots(nrows, ncols, figsize=(3*ncols, 2*nrows))
            for iwave, (cwave, label, linear_fit, xx) in enumerate(zip(cwaves, labels, linear_fits, ax.flat)):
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
                cflux, slope = _get_cflux(cwave, linear_fit=linear_fit, return_slope=True,
                                          ignore_core=ignore_core)

                xx.plot(templatewave[lo3:hi3] / 1e4, continuum[lo3:hi3])
                if slope is not None:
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


    @staticmethod
    @jit(nopython=True, nogil=True, fastmath=True, cache=True)
    def attenuate(M, A, zfactors, wave, dustflux):
        """
        Compute attenuated version of a model spectrum,
        including contribution of dust emission.

        """
        # Concurrently replace M by M * (atten ** ebv) and
        # compute (by trapezoidal integration) integral of
        # difference of bolometric luminosities before and after
        # attenuation at each wavelength.
        #
        # The integration is equivalent to
        # lbol0   = trapz(M, x=wave)
        # lbolabs = trapz(M*(atten**ebv), x=wave)
        # lbol_diff = lbol0 - lbolabs

        ma = M[0] * A[0]
        prev_d = M[0] - ma
        M[0] = ma

        lbol_diff = 0.
        for i in range(len(M) - 1):
            ma = M[i+1] * A[i+1]
            d = M[i+1] - ma
            M[i+1] = ma

            lbol_diff += (wave[i+1] - wave[i]) * (d + prev_d)

            prev_d  = d
        lbol_diff *= 0.5

        # final result is
        # (M * (atten ** ebv) + lbol_diff * dustflux) * zfactors
        for i in range(len(M)):
            M[i] = (M[i] + lbol_diff * dustflux[i]) * zfactors[i]


    @staticmethod
    @jit(nopython=True, nogil=True, fastmath=True, cache=True)
    def attenuate_nodust(M, A, zfactors):
        """
        Compute attenuated version of a model spectrum M,
        without dust emission.

        """
        # final result is
        # M * (atten ** ebv) * zfactors
        for i in range(len(M)):
            M[i] *= A[i] * zfactors[i]


    def build_stellar_continuum(self, templateflux, templatecoeff,
                                tauv, vdisp=None, conv_pre=None,
                                dust_emission=True):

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
        conv_pre: :class:`tuple` or None
            Optional preprocessing data to accelerate template convolution with vdisp
            (may be present only if vdisp is not None).
        dust_emission : :class:`bool`
            Model impact of infrared dust emission spectrum. Energy-balance is used
            to compute the normalization of this spectrum.

        Returns
        -------
        contmodel : :class:`numpy.ndarray` [npix]
            Full-wavelength, native-resolution, observed-frame model spectrum.

        """
        if conv_pre is None or vdisp > Templates.MAX_PRE_VDISP:
            # Compute the weighted sum of the templates.
            contmodel = templatecoeff.dot(templateflux)

            # Optionally convolve to the desired velocity dispersion.
            if vdisp is not None:
                contmodel = self.templates.convolve_vdisp(contmodel, vdisp)
        else:
            # if conv_pre is present, it contains flux values for non-convolved
            # regions of template fluxes, plus FTs of tempaltes for convolved
            # region.  Both must be combined using template coefficients.
            flux_lohi, ft_flux_mid, fft_len = conv_pre

            # Compute the weighted sum of the templates.
            cont_lohi   = templatecoeff.dot(flux_lohi)
            ft_cont_mid = templatecoeff.dot(ft_flux_mid)

            # Convolve to the desired velocity dispersion. Use the vdisp
            # convolution that takes precomputed FT of flux for convolved
            # region.
            flux_len = templateflux.shape[1]
            contmodel = self.templates.convolve_vdisp_from_pre(
                cont_lohi, ft_cont_mid, flux_len, fft_len, vdisp)

            # sanity check for debugging
            #contmodel0 = templateflux.dot(templatecoeff)
            #contmodel0 = self.templates.convolve_vdisp(contmodel0, vdisp)
            #print("DIFF ", np.max(np.abs(contmodel - contmodel0)))

        # [3] - Apply dust attenuation; ToDo: allow age-dependent
        # attenuation. Also compute the bolometric luminosity before and after
        # attenuation but only if we have dustflux.

        # [4] - Optionally add the dust emission spectrum, conserving the total
        # (absorbed + re-emitted) energy. NB: (1) dustflux must be normalized to
        # unity already (see templates.py); and (2) we are ignoring dust
        # self-absorption, which should be mostly negligible.

        # [5] - Redshift factors.

        # Do this part in Numpy because it is very slow in Numba unless
        # accelerated transcendentals are available via, e.g., Intel SVML.
        A = -tauv * self.templates.dust_klambda
        np.exp(A, out=A)

        if dust_emission:
            self.attenuate(contmodel, A,
                           self.zfactors,
                           self.templates.wave,
                           self.templates.dustflux)
        else:
            self.attenuate_nodust(contmodel, A,
                                  self.zfactors)

        return contmodel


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
            modelmaggies /= self.fluxnorm * self.massnorm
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


    def _stellar_objective(self, params, templateflux, dust_emission,
                           fit_vdisp, conv_pre, objflam, objflamistd,
                           specflux, specistd, synthphot, synthspec,
                           tauv_fixed=None):
        """Objective function for fitting a stellar continuum.

        """
        assert (synthphot or synthspec), "request for empty residuals!"

        # tauv is not part of the parameter vector when it is fixed
        if tauv_fixed is None:
            tauv = params[0]
            params = params[1:]
        else:
            tauv = tauv_fixed

        if fit_vdisp:
            vdisp = params[0]
            templatecoeff = params[1:]
        else:
            vdisp = None
            templatecoeff = params

        fullmodel = self.build_stellar_continuum(
            templateflux, templatecoeff, tauv=tauv,
            vdisp=vdisp, conv_pre=conv_pre,
            dust_emission=dust_emission)

        # save the full model each time we compute the objective;
        # after optimization, the final full model will be
        # saved here. (And yes, it works even if we are using
        # finite-differencing; the last computation of the
        # objective occurs after the last computation of the
        # Jacobian in least_squares().)
        self.optimizer_saved_contmodel = fullmodel

        # Compute residuals versus provided spectroscopy
        # and/or photometry. Allocate a residual array
        # big enough to hold whatever we compute.
        spec_reslen = len(specflux) if synthspec else 0
        phot_reslen = len(objflam)  if synthphot else 0
        resid = np.empty(spec_reslen + phot_reslen)
        resid_split = spec_reslen

        if synthspec:
            modelflux = self.continuum_to_spectroscopy(fullmodel)
            spec_resid = resid[:resid_split]
            np.subtract(modelflux, specflux, spec_resid)
            spec_resid *= specistd

        if synthphot:
            modelflam = self.continuum_to_photometry(fullmodel)
            phot_resid = resid[resid_split:]
            np.subtract(modelflam, objflam, phot_resid)
            phot_resid *= objflamistd

        return resid


    def _fit_stellar_continuum_varpro(self, templateflux, tauv_bounds,
                                      dust_emission, synthphot, synthspec,
                                      objflam, objflamistd, specflux, specistd):
        """Fit stellar continuum via variable projection (VARPRO).

        Handles all ``fit_vdisp=False`` cases (photometry-only,
        spectroscopy-only, or combined).  For fixed ``tauv``, the full model
        (including energy-balance dust emission) is linear in the template
        coefficients, so the inner problem reduces to non-negative least
        squares.  The outer problem is a scalar bounded minimization over
        ``tauv`` solved with Brent's method (~10-15 function evaluations),
        replacing the TRF optimizer that otherwise finite-differences over
        all ``ntemplates + 1`` parameters.

        Spectroscopic and photometric residuals are stacked in that order,
        matching the ``split`` convention used by
        :meth:`stellar_continuum_chi2`.

        """
        from scipy.optimize import minimize_scalar, nnls

        wave     = self.templates.wave
        dust_kl  = self.templates.dust_klambda
        dustflux = self.templates.dustflux
        zfactors = self.zfactors
        ntemplates = templateflux.shape[0]

        nspec = len(specflux) if synthspec else 0
        nphot = len(objflam)  if synthphot else 0
        nrows = nspec + nphot

        # Precompute quantities that are independent of tauv.
        wave_diff    = np.diff(wave)
        dustflux_zf  = dustflux * zfactors
        if dust_emission:
            # Trapezoidal-quadrature weights on the (fixed) template
            # wavelength grid, so that trapz(f, wave) == f @ trapz_weights
            # for any f. The energy-balance term is
            #   d = trapz(templateflux * (1 - A), wave)
            #     = trapz(templateflux, wave) - trapz(templateflux * A, wave)
            #     = template_wave_integral - templateflux @ (A * trapz_weights)
            # and since templateflux doesn't depend on tauv, the first term
            # can be computed once here instead of on every _fill(tauv) call.
            trapz_weights = np.zeros_like(wave)
            trapz_weights[:-1] += 0.5 * wave_diff
            trapz_weights[1:]  += 0.5 * wave_diff
            template_wave_integral = templateflux @ trapz_weights   # (ntemplates,)

        b   = np.empty(nrows)
        Psi = np.empty((nrows, ntemplates))
        phi = np.empty_like(templateflux)

        if synthspec:
            b[:nspec] = specflux * specistd
        if synthphot:
            b[nspec:] = objflam * objflamistd

        bad_b = ~np.isfinite(b)
        if np.any(bad_b):
            nspec_bad = np.sum(bad_b[:nspec]) if synthspec else 0
            nphot_bad = np.sum(bad_b[nspec:]) if synthphot else 0
            errmsg = (f'Non-finite values in fit vector: {nspec_bad} spectroscopic pixel(s), '
                      f'{nphot_bad} photometric band(s) [{_uid(self.data)}]')
            log.critical(errmsg)
            raise ValueError(errmsg)

        # Scratch buffers reused across every _fill(tauv) call (Brent's method
        # evaluates this ~10-15 times per fit) so the outer-product-sized
        # arrays aren't reallocated on every trial tauv.
        npix   = templateflux.shape[1]
        A_buf  = np.empty(npix)
        Az_buf = np.empty(npix)
        if dust_emission:
            Aw_buf    = np.empty(npix)
            outer_buf = np.empty((ntemplates, npix))

        def _fill(tauv):
            np.multiply(dust_kl, -tauv, out=A_buf)
            np.exp(A_buf, out=A_buf)                       # A_buf: A = exp(-tauv*dust_kl)
            np.multiply(A_buf, zfactors, out=Az_buf)       # Az_buf: Az
            np.multiply(templateflux, Az_buf, out=phi)     # phi = templateflux * Az
            if dust_emission:
                np.multiply(A_buf, trapz_weights, out=Aw_buf)
                d = template_wave_integral - templateflux @ Aw_buf  # (ntemplates,)
                np.multiply(d[:, None], dustflux_zf, out=outer_buf)
                phi[:] += outer_buf
            if synthspec:
                spec_batch = self.continuum_to_spectroscopy_batch(phi)  # (ntemplates, nspec)
                np.multiply(spec_batch.T, specistd[:, None], out=Psi[:nspec, :])
            if synthphot:
                phot_batch = self.continuum_to_photometry_batch(phi)    # (ntemplates, nphot)
                np.multiply(phot_batch.T, objflamistd[:, None], out=Psi[nspec:, :])

        def objective(tauv):
            _fill(tauv)
            try:
                coeff, _ = nnls(Psi, b)
            except RuntimeError:
                return np.inf
            return np.sum((Psi @ coeff - b) ** 2)

        if tauv_bounds[0] == tauv_bounds[1]:
            # Fixed tauv: the problem is linear in the coefficients, so the
            # single solve below is the full solution.
            tauv = tauv_bounds[0]
        else:
            import warnings
            with warnings.catch_warnings():
                warnings.filterwarnings('ignore', category=RuntimeWarning,
                                        module='scipy.optimize')
                result = minimize_scalar(objective, bounds=tauv_bounds, method='bounded',
                                         options={'xatol': 1e-4})
            tauv = result.x

        # One explicit final solve at the optimum so that coeff, phi, and
        # the residuals are mutually consistent regardless of Brent's
        # internal bracketing order.
        _fill(tauv)
        try:
            coeff, _ = nnls(Psi, b)
        except RuntimeError:
            log.warning(f'nnls did not converge [{_uid(self.data)}]; adopting zero coefficients.')
            coeff = np.zeros(ntemplates)

        self.optimizer_saved_contmodel = coeff @ phi
        resid = Psi @ coeff - b

        return tauv, self.templates.vdisp_nominal_kernel, coeff, resid


    def fit_stellar_continuum(self, templateflux, fit_vdisp=False, conv_pre=None,
                              vdisp_guess=None, tauv_guess=None, vdisp_bounds=None,
                              tauv_bounds=None, coeff_guess=None, dust_emission=True,
                              objflam=None, objflamistd=None, specflux=None,
                              specistd=None, synthphot=False, synthspec=False,
                              ftol=1e-6, xtol=1e-10):
        """Fit a stellar continuum using bounded non-linear least-squares.

        Parameters
        ----------
        templateflux : :class:`numpy.ndarray` [ntemplate, npix]
            Grid of input (model) spectra.
        fit_vdisp : :class:`bool`
            If `True`, solve for the velocity dispersion;
            if `False`, use a nominal dispersion.
        conv_pre : :class:`tuple` of None
            If not None, preprocessing data for convolving templateflux
            with vdisp values.  (Occurs only if fit_vdisp is True.)
        vdisp_guess : :class:`float`
            Guess for scalar value of the velocity dispersion if fitting.
        tauv_guess : :class:`float`
            Guess scalar value of the dust optical depth.
        coeff_guess : :class:`numpy.ndarray` [ntemplates]
            Guess of the template coefficients.
        vdisp_bounds : :class:`tuple`
            Two-element list of minimum and maximum allowable values of the
            velocity dispersion; only used if `fit_vdisp=True`.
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
        specfluxistd : :class:`numpy.ndarray` [nwave]
            Sqrt of inverse variance of the observed-frame spectrum
            (used if fitting spectroscopy).
        synthphot: :class:`bool`
            True iff fitting objective includes object photometry.
        synthspec: :class:`bool`
            True iff fitting objective includes observed spectrum.
        ftol : float, optional
            Relative tolerance on the cost function for convergence.
            Defaults to ``1e-6``; pass a looser value (e.g. ``1e-3``) when
            only a relative chi2 ranking is needed (e.g. the vdisp scan).
        xtol : float, optional
            Relative tolerance on the parameter step for convergence.
            Defaults to ``1e-10``; pass a looser value (e.g. ``1e-5``) when
            only a relative chi2 ranking is needed.

        Returns
        -------
        tauv : :class:`float`
            Maximum-likelihood V-band optical depth.
        vdisp : :class:`float`
            Maximum-likelihood velocity dispersion in km/s, or
            nominal velocity if it was not fitted.
        templatecoeff : :class:`numpy.ndarray` [ntemplate]
            Column vector of maximum-likelihood template coefficients.
        resid: :class:`numpy.ndarray`
            Vector of residuals at final parameter values.

        Notes
        -----
        This method supports several different fitting 'modes', depending on the
        whether vdisp is fitted or left nominal, and whether the caller requests
        fitting a model against spectroscopy, photometry, or both.

        In all cases, we solve for dust attenuation via the tau(V) parameter and
        we also include IGM attenuation.

        """
        from scipy.optimize import least_squares

        if tauv_guess is None:
            tauv_guess = self.tauv_guess
        if vdisp_guess is None:
            vdisp_guess = self.vdisp_guess
        if tauv_bounds is None:
            tauv_bounds = self.tauv_bounds
        if vdisp_bounds is None:
            vdisp_bounds = self.vdisp_bounds
        tauv_guess = float(np.clip(tauv_guess, *tauv_bounds))

        if not fit_vdisp and (synthphot or synthspec):
            return self._fit_stellar_continuum_varpro(
                templateflux, tauv_bounds, dust_emission, synthphot, synthspec,
                objflam, objflamistd, specflux, specistd)

        ntemplates = templateflux.shape[0]

        # Unpack the input data to infer the fitting "mode" and the objective
        # function.
        farg = {
            'templateflux':  templateflux,
            'dust_emission': dust_emission,
            'fit_vdisp':     fit_vdisp,
            'conv_pre':      conv_pre,
            'objflam':       objflam,
            'objflamistd':   objflamistd,
            'specflux':      specflux,
            'specistd':      specistd,
            'synthphot':     synthphot,
            'synthspec':     synthspec,
        }

        if coeff_guess is None:
            coeff_guess = np.ones(ntemplates)
        else:
            if len(coeff_guess) != ntemplates:
                errmsg = 'Mismatching dimensions between coeff_guess and ntemplates!'
                log.critical(errmsg)
                raise ValueError(errmsg)

        coeff_bounds = (0., 1e6)

        if fit_vdisp:
            initial_guesses = [tauv_guess, vdisp_guess]
            bounds = [tauv_bounds, vdisp_bounds]
        else:
            initial_guesses = [tauv_guess]
            bounds = [tauv_bounds]

        # Equal tauv_bounds signals a fixed tauv; drop it from the parameter
        # vector (least_squares requires lb < ub).
        fixed_tauv = (tauv_bounds[0] == tauv_bounds[1])
        if fixed_tauv:
            farg['tauv_fixed'] = tauv_bounds[0]
            initial_guesses = initial_guesses[1:]
            bounds = bounds[1:]

        initial_guesses = np.concatenate((initial_guesses, coeff_guess))
        bounds = bounds + [coeff_bounds] * ntemplates
        #xscale = np.hstack(([0.1, 50.], np.ones(ntemplates) * 1e-1))

        # NB: `x_scale` has been set to `jac` here to help with the numerical
        # convergence. There may be faster ways, of course...
        fit_info = least_squares(self._stellar_objective, initial_guesses, kwargs=farg,
                                 bounds=tuple(zip(*bounds)), method='trf',
                                 tr_solver='exact', tr_options={'regularize': True},
                                 x_scale='jac', max_nfev=5000, ftol=ftol, xtol=xtol)#, verbose=2)
        bestparams = fit_info.x
        resid      = fit_info.fun

        if fixed_tauv:
            tauv = tauv_bounds[0]
        else:
            tauv = bestparams[0]
            bestparams = bestparams[1:]

        if fit_vdisp:
            vdisp = bestparams[0]
            templatecoeff = bestparams[1:]
        else:
            templatecoeff = bestparams
            vdisp = self.templates.vdisp_nominal_kernel

        return tauv, vdisp, templatecoeff, resid


    def stellar_continuum_chi2(self, resid, ncoeff, vdisp_fitted,
                               split=0, ndof_spec=0, ndof_phot=0,
                               tauv_fitted=True):
        """Compute the reduced spectroscopic and/or photometric chi2.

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
            Number of spectroscopic degrees of freedom. Defaults to 0.
        ndof_phot : int, optional
            Number of photometric degrees of freedom. Defaults to 0.
        tauv_fitted : bool, optional
            ``True`` if tau(V) was a free parameter. Defaults to ``True``.

        Returns
        -------
        rchi2_spec : float
            Reduced chi2 for the spectroscopy.
        rchi2_phot : float
            Reduced chi2 for the photometry.
        rchi2_tot : float
            Reduced chi2 for the combined fit.

        """
        nfree = ncoeff + int(tauv_fitted) + int(vdisp_fitted)

        def _get_rchi2(chi2, ndof, nfree):
            """Guard against ndof=nfree."""
            if ndof > nfree:
                return chi2 / (ndof - nfree)
            else:
                return chi2 / ndof # ???

        if ndof_spec > 0:
            resid_spec = resid[:split]
            chi2_spec = resid_spec.dot(resid_spec)
            rchi2_spec = _get_rchi2(chi2_spec, ndof_spec, nfree)
        else:
            chi2_spec = 0.
            rchi2_spec = 0.

        if ndof_phot > 0:
            resid_phot = resid[split:]
            chi2_phot = resid_phot.dot(resid_phot)
            rchi2_phot = _get_rchi2(chi2_phot, ndof_phot, nfree)
        else:
            chi2_phot = 0.
            rchi2_phot = 0.

        rchi2_tot = _get_rchi2(chi2_spec + chi2_phot, ndof_spec + ndof_phot, nfree)

        return rchi2_spec, rchi2_phot, rchi2_tot


def build_stellar_continuum(coeff, tauv, redshift, templates, cosmo, igm,
                            vdisp=None, fluxnorm=FLUXNORM, massnorm=MASSNORM,
                            dust_emission=True):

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

    # Compute the weighted sum of the templates.
    contmodel = coeff.dot(templates.flux)

    # Optionally convolve to the desired velocity dispersion.
    if vdisp is not None:
        contmodel = templates.convolve_vdisp(contmodel, vdisp)

    # Do this part in Numpy because it is very slow in Numba unless
    # accelerated transcendentals are available via, e.g., Intel SVML.
    A = -tauv * templates.dust_klambda
    np.exp(A, out=A)

    if dust_emission:
        ContinuumTools.attenuate(contmodel, A, zfactors, templates.wave,
                                 templates.dustflux)
    else:
        ContinuumTools.attenuate_nodust(contmodel, A, zfactors)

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
    tuple
        Fitted continuum parameters, model spectra, and uncertainty estimates.
        See source for the full unpacking order.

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
        rchi2_phot = 0.
        sedmodel = np.zeros(len(templates.wave))
        sedmodel_nolines = np.zeros(len(templates.wave))
        dn4000_model = 0.

        coeff_monte = None
        tauv_monte = None
        sedmodel_monte = None
        sedmodel_nolines_monte = None

        tauv = 0.
        tauv_ivar = 0.
        dn4000_model_ivar = 0.
    else:
        objflamistd = np.sqrt(objflamivar)

        t0 = time.time()
        _warned_zero_coeff_fp = [False]

        def do_fit(objflam):
            tauv, _, coeff, resid = CTools.fit_stellar_continuum(
                templates.flux_nomvdisp[agekeep, :], fit_vdisp=False,
                objflam=objflam, objflamistd=objflamistd, synthphot=True,
                synthspec=False)

            if np.all(coeff == 0.):
                if not _warned_zero_coeff_fp[0]:
                    log.warning(f'Continuum coefficients are all zero [{uniqueid}].')
                    _warned_zero_coeff_fp[0] = True
                sedmodel = np.zeros(templates.npix)
                sedmodel_nolines = np.zeros(templates.npix)
                dn4000_model = 0.
            else:
                # Get the best-fitting model with and without line-emission.
                sedmodel = CTools.optimizer_saved_contmodel
                sedmodel_nolines = CTools.build_stellar_continuum(
                    templates.flux_nolines_nomvdisp[agekeep, :], coeff,
                    tauv=tauv, vdisp=None, dust_emission=False)

                # Measure Dn(4000) from the line-free model.
                dn4000_model, _ = Photometry.get_dn4000(
                    templates.wave, sedmodel_nolines, rest=True)

            return (tauv, coeff, sedmodel, sedmodel_nolines, dn4000_model, resid)

        (tauv, coeff, sedmodel, sedmodel_nolines, dn4000_model, resid) = do_fit(objflam)

        if np.all(coeff == 0.):
            rchi2_phot = 0.
        else:
            _, rchi2_phot, _ = CTools.stellar_continuum_chi2(
                resid, ncoeff=len(coeff), vdisp_fitted=False,
                ndof_phot=ndof_phot, tauv_fitted=not CTools.fixed_tauv)

        log.info(fsftime('fit_fastphot', time.time()-t0,
                         context=f'nage={nage}, rchi2_phot={rchi2_phot:.1f}, ndof={ndof_phot:.0f}'))

        # Monte Carlo to get tauv_ivar and coeff_monte.
        if nmonte > 0:
            objflamstd = np.zeros_like(objflamistd)
            I = objflamistd > 0.
            objflamstd[I] = 1. / objflamistd[I]
            objflam_monte = rng.normal(objflam[np.newaxis, :],
                                       objflamstd[np.newaxis, :],
                                       size=(nmonte, len(objflam)))

            res = [do_fit(*args) for args in zip(objflam_monte)]
            (tauv_monte, coeff_monte, sedmodel_monte, sedmodel_nolines_monte,
             dn4000_model_monte, _) = tuple(zip(*res))

            with np.errstate(invalid='ignore'):
                # a fixed tauv has no variance (and nanvar can be non-zero from roundoff)
                tauv_ivar = 0. if CTools.fixed_tauv else var2ivar(np.nanvar(tauv_monte))
                dn4000_model_ivar = var2ivar(np.nanvar(dn4000_model_monte))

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
            dn4000_model_ivar = 0.

    return (coeff, coeff_monte, rchi2_phot, tauv, tauv_monte, tauv_ivar, vdisp,
            dn4000_model, dn4000_model_ivar, sedmodel, sedmodel_monte,
            sedmodel_nolines, sedmodel_nolines_monte)


def vdisp_by_chi2scan(CTools, templates, uniqueid, specflux, specwave,
                      specistd, fitmask, agekeep, deltachi2min=25.,
                      fit_for_min=False, debug_plots=False):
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
    specwave : :class:`numpy.ndarray`
        Observed-frame wavelength array in Angstroms.
    specistd : :class:`numpy.ndarray`
        Square root of the inverse variance of ``specflux``.
    fitmask : :class:`numpy.ndarray` of bool
        Boolean mask selecting the wavelength range used for the vdisp fit.
    agekeep : slice or :class:`numpy.ndarray`
        Index selection for age templates to use.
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
    chi2grid = np.zeros(ngrid)
    tauvgrid = np.zeros(ngrid)
    for iv, vdisp1 in enumerate(CTools.vdisp_grid):
        # convolve the templates at the derived vdisp and fit
        input_templateflux_nolines = templates.convolve_vdisp(
            templates.flux_nolines[agekeep, :], vdisp1)
        tauv1, _, coeff, resid1 = CTools.fit_stellar_continuum(
            input_templateflux_nolines, fit_vdisp=False, conv_pre=None,
            #tauv_bounds=(0., 2.),
            specflux=specflux, specistd=specistd*fitmask,
            dust_emission=False, synthspec=True,
            ftol=1e-3, xtol=1e-5)
        chi2grid[iv] = resid1.dot(resid1)
        tauvgrid[iv] = tauv1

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
        templates.flux_nolines_nomvdisp[agekeep, :], fit_vdisp=False,
        conv_pre=None, specflux=specflux, specistd=specistd,
        dust_emission=False, synthspec=True)
    contmodel = CTools.optimizer_saved_contmodel.copy() # copy needed??

    if compute_chi2:
        chi2 = resid.dot(resid)
    else:
        chi2 = 1e6

    return tauv, vdisp, coeff, contmodel, chi2


def continuum_fastspec(redshift, objflam, objflamivar, CTools, nmonte=NMONTE_DEFAULT,
                       rng=None, uniqueid=0, no_smooth_continuum=False,
                       debug_plots=False, smooth_knot_spacing=SMOOTH_KNOT_SPACING):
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

    Returns
    -------
    tuple
        Fitted continuum parameters, model spectra, and uncertainty estimates.
        See source for the full unpacking order.

    """
    from fastspecfit.util import find_minima, minfit

    data = CTools.data
    phot = CTools.phot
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

    if nmonte > 0 and (ndof_cont > 0 or ndof_phot > 0):
        # ndof_cont==0 should never happen...

        # Use specivar_nolinemask here rather than specivar because we are
        # going to use the same set of realizations in line-fitting.
        specstd = np.zeros_like(specivar_nolinemask)
        I = specivar_nolinemask > 0.
        specstd[I] = 1. / np.sqrt(specivar_nolinemask[I])
        specflux_monte = rng.normal(specflux[np.newaxis, :],
                                    specstd[np.newaxis, :],
                                    size=(nmonte, len(specflux)))

        if ndof_phot > 0:
            objflamstd = np.zeros_like(objflamistd)
            I = objflamistd > 0.
            objflamstd[I] = 1. / objflamistd[I]
            objflam_monte = rng.normal(objflam[np.newaxis, :],
                                       objflamstd[np.newaxis, :],
                                       size=(nmonte, len(objflam)))
        else:
            # should be all zeros
            objflam_monte = np.repeat(objflam, nmonte).reshape(nmonte, len(objflam))
    else:
        specflux_monte = None

    # Attempt to solve for the velocity dispersion based on the rest-wavelength coverage.
    compute_vdisp, (vdisp_s, vdisp_e) = can_compute_vdisp(redshift, specwave)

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
            vdisp_kernel = float(np.sqrt(max(0., vdisp_stars**2 - templates.SIGMA_C3K**2)))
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

        # First, perform a basic chi2 scan over a limited set of vdisp values.
        vdisp, vdisp_ivar = vdisp_by_chi2scan(
            CTools, templates, uniqueid, specflux, specwave,
            specistd, fitmask, agekeep, deltachi2min=25.,
            fit_for_min=False, debug_plots=debug_plots)

        # If the scan is unsuccessful, derive a fallback from the σ–M* relation.
        if vdisp_ivar == 0.:
            tauv, _, coeff, contmodel, _ = _continuum_nominal_vdisp(
                CTools, templates, specflux, specwave,
                specistd, agekeep, compute_chi2=False)

            vdisp, input_templateflux, input_templateflux_nolines = \
                _apply_mstar_vdisp_fallback(coeff, 'vdisp chi2 scan failed')
        else:
            # ...otherwise fit for the maximum likelihood value.

            def do_fit_vdisp(specflux):
                tauv, vdisp, coeff, resid = CTools.fit_stellar_continuum(
                    templates.flux_nolines[agekeep, :], fit_vdisp=True,
                    conv_pre=input_conv_pre_nolines, specflux=specflux,
                    specistd=specistd*fitmask, dust_emission=False, synthspec=True)
                agelum = templates.agelum[agekeep]
                age = coeff.dot(agelum * templates.info['age'][agekeep]) / coeff.dot(agelum) / 1e9 # light-weighted [Gyr]
                return (tauv, vdisp, coeff, age, resid)

            input_conv_pre_nolines = templates.conv_pre_select(
                templates.conv_pre_nolines, agekeep)

            (tauv, vdisp, coeff, age, resid) = do_fit_vdisp(specflux)

            contmodel = CTools.optimizer_saved_contmodel

            # Get the templates, coefficients, and model at the derived vdisp.
            input_templateflux = templates.convolve_vdisp(
                templates.flux[agekeep, :], vdisp)
            input_templateflux_nolines = templates.convolve_vdisp(
                templates.flux_nolines[agekeep, :], vdisp)

            # Monte Carlo to get vdisp_ivar (and the diagnostic plot, if
            # requested).
            if specflux_monte is not None:
                res = [do_fit_vdisp(sf) for sf in specflux_monte]
                (tauv_monte, vdisp_monte, _, age_monte, _) = tuple(zip(*res))

                with np.errstate(invalid='ignore'):
                    vdisp_ivar = var2ivar(np.nanvar(vdisp_monte))

                if debug_plots and vdisp_ivar > 0.:
                    from fastspecfit.qa import _corner_plot

                    tauv_sigma = np.nanstd(tauv_monte)
                    age_sigma = np.nanstd(age_monte)
                    vdisp_sigma = np.nanstd(vdisp_monte)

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
    apercorrs = np.ones(len(phot.synth_bands))
    median_apercorr = 1.

    if not np.any(phot.bands_to_fit):
        log.info('Skipping aperture correction since no bands were fit.')
    else:
        if np.all(coeff == 0.):
            #log.warning(f'Unable to estimate aperture correction because continuum '
            #            f'coefficients are all zero [{data["uniqueid"]}]; adopting 1.0.')
            pass
        else:
            sedflam = CTools.continuum_to_photometry(
                contmodel, filters=phot.synth_filters[data['photsys']])

            I = np.isin(data['photometry']['band'], phot.synth_bands)
            objflam_aper = CTools.fluxnorm * data['photometry'][I]['flam'].value

            I = ((objflam_aper > 0.) & (sedflam > 0.))
            if np.any(I):
                apercorrs[I] = objflam_aper[I] / sedflam[I]

            I = (apercorrs > 0.)
            if np.any(I):
                median_apercorr = median(apercorrs[I])

                if median_apercorr <= 0.:
                    log.warning(f'Aperture correction not well-defined [{_uid(data)}]; adopting 1.0.')
                    median_apercorr = 1.
                else:
                    log.info(f'Median aperture correction {median_apercorr:.3f} ' + \
                             f'[{np.min(apercorrs):.3f}-{np.max(apercorrs):.3f}].')

    # Now do the full spectrophotometric fit with the velocity dispersion
    # fixed and the bounds on tauv relaxed.
    t0 = time.time()

    _warned_zero_coeff = [False]

    def do_fit_full(objflam, specflux):
        tauv, _, coeff, resid = CTools.fit_stellar_continuum(
            input_templateflux, fit_vdisp=False, conv_pre=None,
            objflam=objflam, objflamistd=objflamistd,
            specflux=specflux*median_apercorr,
            specistd=specistd/median_apercorr,
            synthphot=True, synthspec=True)

        if np.all(coeff == 0.):
            if not _warned_zero_coeff[0]:
                log.warning(f'Continuum coefficients are all zero [{_uid(data)}].')
                _warned_zero_coeff[0] = True
            sedmodel = np.zeros(templates.npix)
            sedmodel_nolines = np.zeros(templates.npix)
            desimodel_nolines = np.zeros(len(specflux))
            dn4000_model = 0.
        else:
            # Get the best-fitting model with and without line-emission. Set
            # dust_emission=False for sedmodel_nolines since we only use it to get
            # Dn(4000) and the UV/optical continuum fluxes.
            sedmodel = CTools.optimizer_saved_contmodel
            sedmodel_nolines = CTools.build_stellar_continuum(
                input_templateflux_nolines, coeff, tauv=tauv,
                vdisp=None, conv_pre=None, dust_emission=False)
            desimodel_nolines = CTools.continuum_to_spectroscopy(sedmodel_nolines)

            # Get DN(4000).
            dn4000_model, _ = Photometry.get_dn4000(
                templates.wave, sedmodel_nolines, rest=True)

        return (tauv, coeff, sedmodel, sedmodel_nolines,
                desimodel_nolines, dn4000_model, resid)

    (tauv, coeff, sedmodel, sedmodel_nolines, desimodel_nolines, dn4000_model, resid) = \
        do_fit_full(objflam, specflux)

    if np.all(coeff == 0.):
        rchi2_cont = 0.
        rchi2_phot = 0.
    else:
        _, rchi2_phot, rchi2_cont = CTools.stellar_continuum_chi2(
        resid, ncoeff=nage, vdisp_fitted=False, split=len(specflux),
        ndof_spec=ndof_cont, ndof_phot=ndof_phot,
        tauv_fitted=not CTools.fixed_tauv)

    log.debug(fsftime('fit_fastspec', time.time()-t0,
                      context=f'nage={nage}, rchi2_cont={rchi2_cont:.1f}, ndof_cont={ndof_cont:.0f}, '
                              f'rchi2_phot={rchi2_phot:.1f}, ndof_phot={ndof_phot:.0f}'))

    if specflux_monte is not None:
        res = [do_fit_full(*args) for args in zip(objflam_monte, specflux_monte)]

        (tauv_monte, coeff_monte, sedmodel_monte, sedmodel_nolines_monte,
         desimodel_nolines_monte, dn4000_model_monte, _) = tuple(zip(*res))

        continuummodel_monte = np.vstack(desimodel_nolines_monte)

        with np.errstate(invalid='ignore'):
            tauv_ivar = 0. if CTools.fixed_tauv else var2ivar(np.nanvar(tauv_monte))
            dn4000_model_ivar = var2ivar(np.nanvar(dn4000_model_monte))
    else:
        coeff_monte = None
        tauv_monte = None
        sedmodel_monte = None
        sedmodel_nolines_monte = None
        desimodel_nolines_monte = None
        continuummodel_monte = None

        tauv_ivar = 0.
        dn4000_model_ivar = 0.

    dn4000, dn4000_ivar = Photometry.get_dn4000(
        specwave, specflux, flam_ivar=specivar_nolinemask,
        redshift=redshift, rest=False, uniqueid=_uid(data))

    # Get the smooth continuum.
    t0 = time.time()

    # Per-camera statistics of the smooth continuum; all zero for a camera
    # without one.
    ncam = len(data['camerapix'])
    smoothstats = {'dchi2': np.zeros(ncam), 'ndof': np.zeros(ncam, int), 'rms': np.zeros(ncam)}

    if np.all(coeff == 0.) or no_smooth_continuum:
        smoothcontinuum = np.zeros_like(specwave)
        smoothcontinuum_monte = None
    else:
        gaps = ((specflux == 0.) & (specivar == 0.))

        # Need to be careful we don't pass a large negative residual where
        # there are gaps in the data.
        residuals = specflux * median_apercorr - desimodel_nolines
        residuals[gaps] = 0.

        # Also fit the smooth continuum of each realization so that its
        # uncertainty is propagated into the emission-line fitting.
        if specflux_monte is not None:
            residuals_monte = specflux_monte * median_apercorr - continuummodel_monte
            residuals_monte[:, gaps] = 0.
        else:
            residuals_monte = None

        out = CTools.smooth_continuum(
            specwave, residuals, specivar / median_apercorr**2,
            slinemask, uniqueid=data['uniqueid'],
            camerapix=data['camerapix'], smooth_knot_spacing=smooth_knot_spacing,
            flux_monte=residuals_monte, debug_plots=debug_plots, return_stats=True)

        if residuals_monte is not None:
            smoothcontinuum, smoothcontinuum_monte, stats = out
            # mirror the nominal fit: no smooth continuum without a stellar
            # continuum
            for imonte in range(nmonte):
                if not np.any(coeff_monte[imonte] != 0.):
                    smoothcontinuum_monte[imonte, :] = 0.
        else:
            smoothcontinuum, stats = out
            smoothcontinuum_monte = None
        smoothstats['dchi2'][:] = stats['dchi2']
        smoothstats['ndof'][:] = stats['ndof']

        # RMS of the smooth continuum relative to the median stellar
        # continuum, over all the pixels with data (including the pixels in
        # the emission-line mask). Only measured if this camera has a smooth
        # continuum and a positive stellar continuum.
        for icam, (ss, ee) in enumerate(data['camerapix']):
            if smoothstats['ndof'][icam] == 0:
                continue
            I = specivar_nolinemask[ss:ee] > 0.
            if np.count_nonzero(I) > 3:
                norm = median(desimodel_nolines[ss:ee][I])
                if np.isfinite(norm) and norm > 0.:
                    with np.errstate(over='ignore', invalid='ignore'):
                        rms = np.sqrt(np.mean(smoothcontinuum[ss:ee][I]**2)) / norm
                    # a tiny stellar continuum must not overflow float32 [%]
                    if 100. * rms < F32MAX:
                        smoothstats['rms'][icam] = rms

    log.debug(fsftime('smooth_continuum', time.time()-t0))

    return (coeff, coeff_monte, rchi2_cont, rchi2_phot, median_apercorr, apercorrs,
            tauv, tauv_monte, tauv_ivar, vdisp, vdisp_ivar, dn4000, dn4000_ivar,
            dn4000_model, dn4000_model_ivar, sedmodel, sedmodel_nolines,
            desimodel_nolines, smoothcontinuum, smoothstats, specflux_monte,
            sedmodel_monte, sedmodel_nolines_monte, continuummodel_monte,
            smoothcontinuum_monte)


def continuum_specfit(data, fastfit, specphot, templates, igm, phot,
                      nmonte=NMONTE_DEFAULT, seed=1, constrain_age=False,
                      no_smooth_continuum=False, fitstack=False,
                      fastphot=False, debug_plots=False, vdisp_nbin=6,
                      tauv_bounds=TAUV_BOUNDS, smooth_knot_spacing=SMOOTH_KNOT_SPACING):
    """Fit the non-negative stellar continuum of a single spectrum.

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
        log.warning(f'Input redshift not defined, zero, or negative [{_uid(data)}].')

    if fitstack:
        FLUXNORM = 1.
    else:
        from fastspecfit.util import FLUXNORM

    objflam = data['photometry']['flam'].value * FLUXNORM
    objflamivar = (data['photometry']['flam_ivar'].value / FLUXNORM**2) * phot.bands_to_fit

    bad = ~np.isfinite(objflam)
    if np.any(bad):
        log.warning(f'Masking {np.sum(bad):,d} photometric band(s) with non-finite flux [{_uid(data)}].')
        objflam[bad] = 0.
        objflamivar[bad] = 0.

    if np.any(phot.bands_to_fit):
        # Require at least one *optical* photometric band; do not just fit the
        # IR because we will not be able to compute the aperture correction.
        lambda_eff = data['photometry']['lambda_eff'].value
        opt = ((lambda_eff > 3e3) & (lambda_eff < 1e4))
        if np.all(objflamivar[opt] == 0.):
            log.warning(f'All optical bands are masked; masking all photometry [{_uid(data)}].')
            objflamivar[:] = 0.

    # Instantiate the continuum tools class.
    CTools = ContinuumTools(data, templates, phot, igm, fastphot=fastphot,
                            vdisp_guess=templates.vdisp_nominal_kernel,
                            vdisp_bounds=templates.vdisp_bounds,
                            vdisp_nbin=vdisp_nbin, tauv_bounds=tauv_bounds,
                            fluxnorm=FLUXNORM, constrain_age=constrain_age)

    # Instantiate the random-number generator.
    if nmonte > 0:
        rng = np.random.default_rng(seed=seed)
    else:
        rng = None

    if fastphot:
        # Photometry-only fitting.
        (coeff, coeff_monte, rchi2_phot, tauv, tauv_monte, tauv_ivar, vdisp, dn4000_model,
         dn4000_model_ivar, sedmodel, sedmodel_monte, sedmodel_nolines, sedmodel_nolines_monte) = \
            continuum_fastphot(redshift, objflam, objflamivar, CTools,
                               uniqueid=data['uniqueid'], debug_plots=debug_plots,
                               nmonte=nmonte, rng=rng)
    else:
        (coeff, coeff_monte, rchi2_cont, rchi2_phot, median_apercorr, apercorrs,
         tauv, tauv_monte, tauv_ivar, vdisp, vdisp_ivar, dn4000, dn4000_ivar,
         dn4000_model, dn4000_model_ivar, sedmodel, sedmodel_nolines, continuummodel,
         smoothcontinuum, smoothstats, specflux_monte, sedmodel_monte,
         sedmodel_nolines_monte, continuummodel_monte, smoothcontinuum_monte) = \
             continuum_fastspec(redshift, objflam, objflamivar, CTools,
                                nmonte=nmonte, rng=rng, uniqueid=data['uniqueid'],
                                debug_plots=debug_plots, no_smooth_continuum=no_smooth_continuum,
                                smooth_knot_spacing=smooth_knot_spacing)

        data['apercorr'] = median_apercorr # needed for the line-fitting

        # populate the output table
        for icam, cam in enumerate(np.atleast_1d(data['cameras'])):
            fastfit[f'SNR_{cam.upper()}'] = data['snr'][icam]

        # Cameras without data are not in data['cameras'], so their columns
        # stay at zero.
        msg = ['Smooth continuum (delta-chi2, ndof, rms):']
        for icam, cam in enumerate(np.atleast_1d(data['cameras'])):
            dchi2, ndof, rms = smoothstats['dchi2'][icam], smoothstats['ndof'][icam], smoothstats['rms'][icam]
            fastfit[f'DELTA_SMOOTHCHI2_{cam.upper()}'] = dchi2
            fastfit[f'DELTA_SMOOTHNDOF_{cam.upper()}'] = ndof
            fastfit[f'SMOOTHRMS_{cam.upper()}'] = 100. * rms # [%]
            msg.append(f'{cam}=({dchi2:.1f}, {ndof}, {100.*rms:.3f}%)')
        log.info(' '.join(msg))

    #result['Z'] = redshift
    specphot['SEED'] = seed
    specphot['COEFF'][CTools.agekeep] = coeff
    specphot['RCHI2_PHOT'] = rchi2_phot
    vdisp_intrinsic = np.sqrt(vdisp**2 + templates.SIGMA_C3K**2)
    specphot['VDISP'] = vdisp_intrinsic
    if 0. < dn4000_model_ivar < F32MAX:
        specphot['DN4000_MODEL'] = dn4000_model
        specphot['DN4000_MODEL_IVAR'] = dn4000_model_ivar
    elif coeff_monte is None:
        specphot['DN4000_MODEL'] = dn4000_model

    if not fastphot:
        specphot['RCHI2_CONT'] = rchi2_cont

        # add the initial line-masking parameters to the output table
        fastfit['INIT_SIGMA_UV'] = data['linesigma_broad']
        fastfit['INIT_SIGMA_NARROW'] = data['linesigma_narrow']
        fastfit['INIT_SIGMA_BALMER'] = data['linesigma_balmer_broad']
        fastfit['INIT_VSHIFT_UV'] = data['linevshift_broad']
        fastfit['INIT_VSHIFT_NARROW'] = data['linevshift_narrow']
        fastfit['INIT_VSHIFT_BALMER'] = data['linevshift_balmer_broad']
        fastfit['INIT_BALMER_BROAD'] = data['balmerbroad']

        fastfit['APERCORR'] = median_apercorr
        for iband, band in enumerate(phot.synth_bands):
            fastfit[f'APERCORR_{band.upper()}'] = apercorrs[iband]
        specphot['DN4000_OBS'] = dn4000
        specphot['DN4000_IVAR'] = dn4000_ivar
        # Avoid a divide-by-zero (e.g. a fixed vdisp=0 kernel; see issue
        # #266) when there is no uncertainty to propagate in the first place.
        if vdisp_ivar > 0.:
            specphot['VDISP_IVAR'] = vdisp_ivar * (vdisp_intrinsic / vdisp)**2
        else:
            specphot['VDISP_IVAR'] = 0.

    # Compute K-corrections, rest-frame quantities, and physical properties.
    if not np.all(coeff == 0.):

        def do_kcorr(sedmodel, sedmodel_nolines, debug_plots=False):
            synth_absmag, synth_maggies_rest = phot.synth_absmag(
                redshift, data['dmodulus'], CTools.ztemplatewave,
                sedmodel)

            kcorr, absmag, ivarabsmag, synth_bestmaggies = phot.kcorr_and_absmag(
                data['photometry']['nanomaggies'].value,
                data['photometry']['nanomaggies_ivar'].value,
                redshift, data['dmodulus'], data['photsys'],
                CTools.ztemplatewave, sedmodel, synth_absmag,
                synth_maggies_rest)

            lums, cfluxes = CTools.continuum_fluxes(
                sedmodel_nolines, uniqueid=data['uniqueid'],
                debug_plots=debug_plots)

            return (synth_absmag, synth_maggies_rest, kcorr, absmag,
                    ivarabsmag, synth_bestmaggies, lums, cfluxes)

        (synth_absmag, synth_maggies_rest, kcorr, absmag, ivarabsmag, synth_bestmaggies, lums, cfluxes) = \
            do_kcorr(sedmodel, sedmodel_nolines, debug_plots=debug_plots)

        for iband, (band, shift) in enumerate(zip(phot.absmag_bands, phot.band_shift)):
            band = band.upper()
            shift = int(10*shift)
            specphot[f'KCORR{shift:02d}_{band}'] = kcorr[iband] # * u.mag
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

        # Get the variance via Monte Carlo.
        if sedmodel_monte is not None:
            res = [do_kcorr(sm, snm, False) for sm, snm in zip(sedmodel_monte, sedmodel_nolines_monte)]
            (synth_absmag_monte, _, _, _, _, _, lums_monte, cfluxes_monte) = tuple(zip(*res))

            with np.errstate(invalid='ignore'):
                synth_absmag_var = np.var(synth_absmag_monte, axis=0)
            for band, shift, var in zip(phot.absmag_bands, phot.band_shift, synth_absmag_var):
                if var > TINY:
                    band = band.upper()
                    shift = int(10*shift)
                    specphot[f'ABSMAG{shift:02d}_SYNTH_IVAR_{band}'] = 1. / var

            with np.errstate(invalid='ignore'):
                lums_var = np.var(lums_monte, axis=0)
            for lumkey, var in zip(lumskeys, lums_var):
                if var > TINY:
                    specphot[f'{lumkey}_IVAR'] = 1. / var

            with np.errstate(invalid='ignore'):
                cfluxes_var = np.var(cfluxes_monte, axis=0)
            for cfluxkey, var in zip(cfluxeskeys, cfluxes_var):
                if var > TINY:
                    specphot[f'{cfluxkey}_IVAR'] = 1. / var

        # get the SPS properties
        def _get_sps_properties(coeff):
            tinfo = templates.info[CTools.agekeep]
            mstars = tinfo['mstar'] # [current mass in stars, Msun]
            agelum = templates.agelum[CTools.agekeep] # [flux density near 5500 A]
            masstot = coeff.dot(mstars)
            coefftot = np.sum(coeff)
            if masstot > 0. and coefftot > 0.:
                logmstar = np.log10(CTools.massnorm * masstot)
                zzsun = np.log10(coeff.dot(mstars * 10.**tinfo['zzsun']) / masstot) # mass-weighted
                age = coeff.dot(agelum * tinfo['age']) / coeff.dot(agelum) / 1e9 # light-weighted at 5500 A [Gyr]
                #age = coeff.dot(mstars * tinfo['age']) / masstot / 1e9  # mass-weighted [Gyr]
                if 'dt' in tinfo.colnames:
                    sfr_dt = 100e6  # [yr]
                    t_near = tinfo['age'] - tinfo['dt'] / 2.
                    frac = np.clip((np.minimum(tinfo['age'] + tinfo['dt'] / 2., sfr_dt) - t_near) / tinfo['dt'], 0., 1.)
                    sfr = CTools.massnorm * coeff.dot(frac) / sfr_dt     # [Msun/yr], averaged over 100 Myr
                else:
                    # old templates (<v2.1.0) lack dt; fall back to sp.sfr-based estimate (~30 Myr)
                    sfr = CTools.massnorm * coeff.dot(tinfo['sfr'])      # [Msun/yr]
            else:
                logmstar, zzsun, age, sfr = 0., 0., 0., 0.
            return age, zzsun, logmstar, sfr

        age, zzsun, logmstar, sfr = _get_sps_properties(coeff)
        if 0. < tauv_ivar < F32MAX:
            specphot['TAUV'] = tauv
            specphot['TAUV_IVAR'] = tauv_ivar
        elif coeff_monte is None or CTools.fixed_tauv:
            specphot['TAUV'] = tauv
        specphot['AGE'] = age
        specphot['ZZSUN'] = zzsun
        specphot['LOGMSTAR'] = logmstar
        specphot['SFR'] = sfr

        if coeff_monte is not None:
            res = [_get_sps_properties(c) for c in coeff_monte]
            age_monte, zzsun_monte, logmstar_monte, sfr_monte = tuple(zip(*res))

            for val_monte, col in zip([age_monte, zzsun_monte, logmstar_monte, sfr_monte],
                                      ['AGE_IVAR', 'ZZSUN_IVAR', 'LOGMSTAR_IVAR', 'SFR_IVAR']):
                with np.errstate(invalid='ignore'):
                    val_ivar = var2ivar(np.nanvar(val_monte))
                if val_ivar < F32MAX:
                    specphot[col] = val_ivar

            # optional debugging plot
            if debug_plots:
                from fastspecfit.qa import _corner_plot

                zzsun_sigma = np.nanstd(zzsun_monte)
                tauv_sigma = np.nanstd(tauv_monte)
                sfr_sigma = np.nanstd(sfr_monte)
                logmstar_sigma = np.nanstd(logmstar_monte)
                age_sigma = np.nanstd(age_monte)

                truths = [zzsun, tauv, sfr, logmstar, age]
                sigmas = [zzsun_sigma, tauv_sigma, sfr_sigma, logmstar_sigma, age_sigma]
                sig = [max(5.*zzsun_sigma, 0.1), max(5.*tauv_sigma, 0.005), max(5.*sfr_sigma, 3),
                       max(5.*logmstar_sigma, 0.1), max(5.*age_sigma, 0.005)]
                _corner_plot(
                    plotdata=np.vstack((zzsun_monte, tauv_monte, sfr_monte,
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
        log.info(' '.join(msg))

    log.debug(fsftime('continuum_specfit', time.time()-tall))

    if fastphot:
        return sedmodel, None, None, None, None
    else:
        # divide out the aperture correction
        continuummodel /= median_apercorr
        smoothcontinuum /= median_apercorr
        if continuummodel_monte is not None:
            continuummodel_monte /= median_apercorr
        if smoothcontinuum_monte is not None:
            smoothcontinuum_monte /= median_apercorr

        return (continuummodel, smoothcontinuum, continuummodel_monte,
                smoothcontinuum_monte, specflux_monte)
