"""
fastspecfit.templates
=====================

Tools for handling templates.

"""
import os
import numpy as np
import numba

import fitsio
from astropy.table import Table

from fastspecfit.logger import log

VDISP_NOMINAL = 150. # [km/s]
VDISP_BOUNDS = (50., 500.) # [km/s]
TAUV_BOUNDS = (0., 2.) # V-band optical depth; equal bounds fix tau(V)
VDISP_SIGMA_RELATION = (2.30, 0.25) # (a, b): log σ = a + b*(log M* − 11) [km/s]


def continuity_agebins(nbins, tuniv=13.7):
    """Lookback-time bin edges for a Prospector-style continuity-SFH grid.

    Mirrors ``prospect.models.templates.adjust_continuity_agebins``: the
    first two bins are hard-coded to 0-30 Myr and 30-100 Myr (for young-
    population resolution and to leave a bin edge exactly at 100 Myr), the
    remaining ``nbins-3`` interior bins are log-spaced out to
    ``0.85*tuniv``, and the final bin runs from ``0.85*tuniv`` to
    ``tuniv``.

    Parameters
    ----------
    nbins : :class:`int`
        Number of age bins; must be >= 4.
    tuniv : :class:`float`, optional
        Age of the universe in Gyr. Default is 13.7.

    Returns
    -------
    agelims : :class:`numpy.ndarray`
        Lookback-time bin edges in Gyr, ascending, of length ``nbins+1``,
        from ~0 to ``tuniv``.

    """
    if nbins < 4:
        errmsg = f'nbins must be >= 4 (got {nbins}).'
        log.critical(errmsg)
        raise ValueError(errmsg)

    tbinmax = (tuniv * 0.85) * 1e9
    lim1, lim2 = 7.4772, 8.0
    agelims = np.array([0, lim1] + np.linspace(lim2, np.log10(tbinmax), nbins - 2).tolist() +
                       [np.log10(tuniv * 1e9)]) # log10(yr)
    return 10.**agelims / 1e9 # [Gyr]


class Templates(object):
    """Stellar population synthesis templates for continuum fitting.

    Reads SPS template spectra from a FITS file and pre-caches FFTs for
    velocity-dispersion convolution up to :attr:`MAX_PRE_VDISP` km/s.

    Parameters
    ----------
    template_file : :class:`str` or None, optional
        Full path to the SPS template FITS file. Auto-detected from
        ``FTEMPLATES_DIR`` when ``None``.
    template_version : :class:`str` or None, optional
        Template version string used to build the filename when
        ``template_file`` is ``None``. Defaults to
        :attr:`DEFAULT_TEMPLATEVERSION`.
    imf : :class:`str` or None, optional
        Initial mass function used to build the filename when
        ``template_file`` is ``None``. Defaults to :attr:`DEFAULT_IMF`.
    mintemplatewave : :class:`float` or None, optional
        Minimum wavelength to load into memory (Angstroms). Uses the
        minimum available wavelength when ``None``.
    maxtemplatewave : :class:`float`, optional
        Maximum wavelength to load into memory (Angstroms). Default is
        400 000 Å.
    vdisp_nominal : :class:`float`, optional
        Default σ_stars (km/s) reported in the catalog when vdisp cannot be
        measured. ``vdisp_nominal_kernel = sqrt(vdisp_nominal² − SIGMA_C3K²)``
        is derived from this value and used for template pre-convolution and
        as the optimizer starting point. Default is :data:`VDISP_NOMINAL`.
    vdisp_bounds : tuple of float, optional
        ``(min, max)`` velocity dispersion kernel bounds in km/s. Default is
        :data:`VDISP_BOUNDS`.
    vdisp_sigma_relation : tuple of float, optional
        Coefficients ``(a, b)`` of the σ–M* scaling relation
        ``log σ_stars = a + b*(log M* − 11)`` used to derive a fallback
        velocity dispersion when σ cannot be measured. Default is
        :data:`VDISP_SIGMA_RELATION`.
    fastphot : :class:`bool`, optional
        If ``True``, load in photometry-only mode. Default is ``False``.
    read_linefluxes : :class:`bool`, optional
        If ``True``, also read the model emission-line flux arrays.
        Default is ``False``.

    """
    from fastspecfit.util import C_LIGHT

    # SPS template constants (used by build-templates)
    # https://github.com/moustakas/fsps/tree/master/SPECTRA/C3K_R10K#readme
    R_C3K = 3000.  # [lambda/FWHM]; C3K_R10K resolution in the rest-frame optical
    PIXKMS = C_LIGHT / (R_C3K * 2.)  # [km/s]; native pixel spacing (oversample=2)
    PIXKMS_BOUNDS = (3500., 9800.)
    # Gaussian sigma of C3K templates: σ = c/(R·2√(2 ln 2))
    SIGMA_C3K = C_LIGHT / (R_C3K * np.sqrt(8. * np.log(2.))) # 42.3 [km/s]

    # rest-frame wavelength window [Angstrom] used to light-weight AGE
    AGE_LUMWAVE = (5450., 5550.)

    AGN_PIXKMS = 75.  # [km/s]
    AGN_PIXKMS_BOUNDS = (1075., 3090.)

    DEFAULT_TEMPLATEVERSION = '2.2.0'
    DEFAULT_IMF = 'chabrier'

    # highest vdisp for which we attempt to use cached FFTs
    MAX_PRE_VDISP = 500.

    def __init__(self, template_file=None, template_version=None, imf=None,
                 mintemplatewave=None, maxtemplatewave=40e4, vdisp_nominal=VDISP_NOMINAL,
                 vdisp_bounds=VDISP_BOUNDS, vdisp_sigma_relation=VDISP_SIGMA_RELATION,
                 fastphot=False, read_linefluxes=False):
        self.init_ffts()

        if template_file is None:
            if template_version is None:
                template_version = Templates.DEFAULT_TEMPLATEVERSION
            if imf is None:
                imf = Templates.DEFAULT_IMF
            template_file = self.get_templates_filename(template_version=template_version, imf=imf)

        if not os.path.isfile(template_file):
            errmsg = f'Templates file {template_file} not found.'
            log.critical(errmsg)
            raise IOError(errmsg)

        self.file = template_file

        T = fitsio.FITS(template_file)
        templatewave     = T['WAVE'].read()        # [npix]
        wavehdr          = T['WAVE'].read_header() # [npix]
        templateflux     = T['FLUX'].read()        # [npix x nsed]
        templatelineflux = T['LINEFLUX'].read()    # [npix x nsed]
        templateinfo     = T['METADATA'].read()
        templatehdr      = T['METADATA'].read_header()

        templateflux     = np.transpose(templateflux).copy()
        templatelineflux = np.transpose(templatelineflux).copy()

        primhdr = T[0].read_header()
        if 'VERSION' in primhdr:
            self.version = primhdr['VERSION']
        else:
            self.version = Templates.DEFAULT_TEMPLATEVERSION
            log.warning(f'Templates file {template_file} is missing the VERSION header '
                        f'keyword; assuming {self.version}.')

        # Templates built with a SIGC3K keyword in the WAVE header record
        # their own grid parameters directly, so no inference is needed.
        # Older files lack this keyword; <3.0.0 of those were built on the
        # C3K_a (R~3000) grid with a different segment/pixel-size convention,
        # so fall back to the values that actually match how those files
        # were resampled (bin/build-templates was technically wrong to
        # resample to 25 km/s pixels for that R, but this matches what's
        # actually baked into those files).
        if 'SIGC3K' in wavehdr:
            self.PIXKMS = wavehdr['PIXKMS']
            self.PIXKMS_BOUNDS = (wavehdr['PIXWAVLO'], wavehdr['PIXWAVHI'])
            self.SIGMA_C3K = wavehdr['SIGC3K']
        elif int(self.version.split('.')[0]) < 3:
            self.PIXKMS = 25.  # [km/s]
            self.PIXKMS_BOUNDS = (2750., 9100.)
            self.SIGMA_C3K = Templates.C_LIGHT / (3000. * np.sqrt(8. * np.log(2.))) # 42.4 [km/s]

        self.imf = templatehdr['IMF']
        self.ntemplates = len(templateinfo)

        if mintemplatewave is None:
            mintemplatewave = np.min(templatewave)

        keeplo = np.searchsorted(templatewave, mintemplatewave, 'left')
        keephi = np.searchsorted(templatewave, maxtemplatewave, 'right')
        self.wave = templatewave[keeplo:keephi]
        self.flux = templateflux[:, keeplo:keephi]
        self.flux_nolines = self.flux - templatelineflux[:, keeplo:keephi]
        self.npix = len(self.wave)

        # dust attenuation curve
        self.dust_klambda = Templates.klambda(self.wave)
        if vdisp_bounds[0] > vdisp_bounds[1]:
            errmsg = f'vdisp_bounds must be (lo, hi) with lo <= hi; got {vdisp_bounds}'
            log.critical(errmsg)
            raise ValueError(errmsg)
        self.vdisp_nominal = vdisp_nominal # [km/s] σ_stars reported when vdisp unmeasured
        self.vdisp_nominal_kernel = float(np.sqrt(max(0., vdisp_nominal**2 - self.SIGMA_C3K**2)))
        self.vdisp_bounds = vdisp_bounds # [km/s]
        self.vdisp_sigma_relation = vdisp_sigma_relation # (a, b): log σ = a + b*(log M* − 11)

        pixkms_bounds = np.searchsorted(self.wave, self.PIXKMS_BOUNDS, 'left')
        self.pixkms_bounds = pixkms_bounds

        # interpolation indices and weights used to pad the convolved
        # wavelength range; see _pad_mid
        self.pad_radius = Templates._gaussian_radius(Templates.MAX_PRE_VDISP / self.PIXKMS)
        self.pad_interp = self._pad_interp(self.pad_radius)

        self.conv_pre = self.convolve_vdisp_pre(self.flux)
        self.flux_nomvdisp = self.convolve_vdisp(self.flux, self.vdisp_nominal_kernel)

        self.conv_pre_nolines = self.convolve_vdisp_pre(self.flux_nolines)
        self.flux_nolines_nomvdisp = self.convolve_vdisp(self.flux_nolines, self.vdisp_nominal_kernel)

        self.info = Table(templateinfo)

        # intrinsic (dust- and line-free) flux density of each template near
        # rest-frame 5500 Angstrom, used to compute the light-weighted age
        I = (self.wave >= self.AGE_LUMWAVE[0]) * (self.wave <= self.AGE_LUMWAVE[1])
        if not np.any(I):
            errmsg = f'Templates do not span {self.AGE_LUMWAVE} Angstrom, which is needed to compute AGE.'
            log.critical(errmsg)
            raise ValueError(errmsg)
        self.agelum = np.mean(self.flux_nolines[:, I], axis=1)

        if 'dt' not in self.info.colnames:
            log.warning('Template file lacks dt column; SFR will be averaged over ~30 Myr instead of 100 Myr.')

        if 'DUSTFLUX' not in T:
            errmsg = f'Templates file {template_file} missing mandatory extension DUSTFLUX.'
            log.critical(errmsg)
            raise IOError(errmsg)

        # make sure fluxes are normalized to unity
        dustflux = T['DUSTFLUX'].read()
        #dustflux /= trapz(dustflux, x=templatewave) # should already be 1.0
        self.dustflux = dustflux[keeplo:keephi]

        #dusthdr = T['DUSTFLUX'].read_header()
        #self.qpah     = dusthdr['QPAH']
        #self.umin     = dusthdr['UMIN']
        #self.gamma    = dusthdr['GAMMA']

        # AGNFLUX/AGNWAVE/FEFLUX/FEWAVE are only used by the
        # still-in-development fastqso mode, and are absent from template
        # files built with --no-agn.
        if 'AGNFLUX' in T and 'FEFLUX' in T:
            # construct the AGN wavelength vector
            iragnflux = T['AGNFLUX'].read()
            iragnwave = T['AGNWAVE'].read()
            #iragnflux  /= trapz(iragnflux, x=iragnwave) # should already be 1.0

            trim = np.searchsorted(iragnwave, 1e4, 'left') # hack...
            iragnflux = iragnflux[trim:]
            iragnwave = iragnwave[trim:]

            feflux = T['FEFLUX'].read()
            fewave = T['FEWAVE'].read()

            febounds = np.searchsorted(templatewave, Templates.AGN_PIXKMS_BOUNDS, 'left')
            irbounds = np.searchsorted(templatewave, iragnwave[0], 'left')

            agnwave = np.hstack((templatewave[:febounds[0]], fewave,
                                 templatewave[febounds[1]:irbounds],
                                 iragnwave))
            #self.agnwave = agnwave

            #agnhdr = T['AGNFLUX'].read_header()
            #self.agntau   = agnhdr['AGNTAU']

        # Read the model emission-line fluxes; only present for
        # template_version>=1.1.1 and generally only useful to a power-user.
        if read_linefluxes:
            self.linewaves  = T['LINEWAVES'].read()
            self.linefluxes = T['LINEFLUXES'].read()


    def init_ffts(self):
        """Configure the FFT backend and set the convolution function."""
        import scipy.fft as sc_fft
        import scipy.signal as sc_sig
        from importlib.util import find_spec

        if find_spec("mkl_fft") is not None:
            import mkl_fft._scipy_fft_backend as be
            sc_fft.set_global_backend(be)

            self.convolve = sc_sig.convolve
            log.debug('Using mkl_fft library for FFTs')
        else:
            self.convolve = sc_sig.oaconvolve


    @staticmethod
    def get_templates_filename(template_version, imf):
        """Build the SPS template filename from ``FTEMPLATES_DIR``, version, and IMF."""
        template_dir = os.path.expandvars(os.environ.get('FTEMPLATES_DIR'))
        template_file = os.path.join(template_dir, template_version, f'ftemplates-{imf}-{template_version}.fits')
        return template_file


    def convolve_vdisp_pre(self, templateflux):
        """Precompute FFT data to accelerate repeated velocity-dispersion convolutions.

        Parameters
        ----------
        templateflux : :class:`numpy.ndarray`, shape (ntemplates, nwavelengths)
            Array of template flux spectra.

        Returns
        -------
        conv_pre : :class:`tuple`
            ``(flux_lohi, ft_flux_mid, fft_len)`` where ``flux_lohi`` contains
            the raw fluxes outside :attr:`PIXKMS_BOUNDS`, ``ft_flux_mid`` is
            the FFT of the central wavelength range (padded on each side by
            :attr:`pad_radius` pixels; see :meth:`_pad_mid`), and
            ``fft_len`` is the padded FFT length.

        """
        import scipy.fft as sc_fft

        # determine largest kernel we will support
        # based on the maximum supported vdisp.
        pixsize_kms = self.PIXKMS
        sigma = Templates.MAX_PRE_VDISP / pixsize_kms # [pixels]
        radius = Templates._gaussian_radius(sigma)
        kernel_size = 2*radius + 1

        lo, hi = self.pixkms_bounds

        # extract the un-convolved ranges of templateflux and the padded
        # convolved range
        flux_lo = templateflux[:, :lo]
        flux_hi = templateflux[:, hi:]
        flux_mid = self._pad_mid(templateflux, self.pad_radius)

        mid_len = flux_mid.shape[1]

        fft_len = sc_fft.next_fast_len(mid_len + kernel_size - 1,
                                       real=True)
        ft_flux_mid = sc_fft.rfft(flux_mid, n=fft_len)

        return (np.hstack((flux_lo, flux_hi)), ft_flux_mid, fft_len)


    @staticmethod
    def conv_pre_select(conv_pre, rows):
        """Select a subset of templates from a :meth:`convolve_vdisp_pre` result.

        Parameters
        ----------
        conv_pre : :class:`tuple` or None
            Preprocessing structure from :meth:`convolve_vdisp_pre`, or
            ``None``.
        rows : array-like of int
            Indices of the templates to keep.

        Returns
        -------
        conv_pre_subset : :class:`tuple` or None
            Preprocessing data restricted to the selected rows, or ``None``
            if ``conv_pre`` is ``None``.

        """
        if conv_pre is None:
            return None
        else:
            flux_lohi, ft_flux_mid, fft_len = conv_pre
            return (flux_lohi[rows, :], ft_flux_mid[rows, :], fft_len)


    def convolve_vdisp_from_pre(self, flux_lohi, ft_flux_mid, flux_len, fft_len, vdisp):
        """Convolve a pre-decomposed spectrum with a velocity dispersion.

        Uses precomputed FFT data for the central wavelength range (from
        :meth:`convolve_vdisp_pre`) and raw fluxes for the peripheral ranges.

        Parameters
        ----------
        flux_lohi : :class:`numpy.ndarray`, shape (2*lo,)
            Concatenated raw fluxes for wavelengths outside
            :attr:`PIXKMS_BOUNDS`.
        ft_flux_mid : :class:`numpy.ndarray` of complex
            FFT of the padded central wavelength range.
        flux_len : :class:`int`
            Total length of the output flux array.
        fft_len : :class:`int`
            Padded FFT length used for ``ft_flux_mid``.
        vdisp : :class:`float`
            Velocity dispersion in km/s; must be ≤ :attr:`MAX_PRE_VDISP`.

        Returns
        -------
        output : :class:`numpy.ndarray`, shape (flux_len,)
            Convolved flux spectrum.

        """

        import scipy.fft as sc_fft

        assert vdisp <= Templates.MAX_PRE_VDISP

        output = np.empty(flux_len)

        pixsize_kms = self.PIXKMS
        sigma = vdisp / pixsize_kms # [pixels]

        radius = Templates._gaussian_radius(sigma)
        kernel = Templates._gaussian_kernel1d(sigma, radius)

        # compute FFT of Gaussian kernel, then complete convolution
        ft_kernel = sc_fft.rfft(kernel, n=fft_len)
        conv      = sc_fft.irfft(ft_flux_mid * ft_kernel, n=fft_len)

        lo, hi = self.pixkms_bounds

        # extract the central range, skipping the padding (eqv to
        # mode='valid' on the padded array)
        s = self.pad_radius + radius
        e = s + hi - lo
        output[lo:hi] = conv[s:e]

        output[:lo] = flux_lohi[:lo]
        output[hi:] = flux_lohi[lo:]

        return output


    def convolve_vdisp(self, templateflux, vdisp):
        """Convolve one or more template spectra with a velocity dispersion.

        Only the wavelength range defined by :attr:`PIXKMS_BOUNDS` is
        convolved; pixels outside that range are copied unchanged. The
        convolved range is padded with the spectrum just outside the bounds
        (see :meth:`_pad_mid`) so the edge pixels are not darkened.

        Parameters
        ----------
        templateflux : :class:`numpy.ndarray`
            Either a 1D spectrum or a 2D array of shape
            ``(ntemplates, nwavelengths)``.
        vdisp : :class:`float`
            Velocity dispersion in km/s.

        Returns
        -------
        output : :class:`numpy.ndarray`
            Convolved spectrum or array of spectra, same shape as
            ``templateflux``.

        """
        # Convolve by the velocity dispersion.
        if vdisp <= 0.:
            output = templateflux.copy()
        else:
            output = np.empty_like(templateflux)
            pixsize_kms = self.PIXKMS
            sigma = vdisp / pixsize_kms # [pixels]

            radius = Templates._gaussian_radius(sigma)
            kernel = Templates._gaussian_kernel1d(sigma, radius)

            lo, hi = self.pixkms_bounds
            padflux = self._pad_mid(templateflux, radius)

            if templateflux.ndim == 1:
                output[lo:hi] = self.convolve(padflux, kernel, mode='valid')
                output[:lo] = templateflux[:lo]
                output[hi:] = templateflux[hi:]
            else:
                ntemplates = templateflux.shape[0]
                for ii in range(ntemplates):
                    output[ii, lo:hi] = self.convolve(
                        padflux[ii, :], kernel, mode='valid')
                output[:, :lo] = templateflux[:, :lo]
                output[:, hi:] = templateflux[:, hi:]

        return output


    def _pad_interp(self, radius):
        """Interpolation indices and weights for padding the convolved range.

        Extends the constant-:attr:`PIXKMS` wavelength grid inside
        :attr:`PIXKMS_BOUNDS` by ``radius`` pixels on each side and returns
        the linear-interpolation indices and weights that resample the
        native template grid (which is coarser outside the bounds) onto
        those padding pixels.

        Parameters
        ----------
        radius : :class:`int`
            Number of padding pixels on each side.

        Returns
        -------
        i0 : :class:`numpy.ndarray` of int, shape (2*radius,)
            Index of the native pixel just blueward of each padding pixel;
            the first ``radius`` entries are blueward of the lower bound
            and the last ``radius`` are redward of the upper bound, both in
            increasing wavelength.
        wt : :class:`numpy.ndarray`, shape (2*radius,)
            Interpolation weight of native pixel ``i0+1``.

        """
        lo, hi = self.pixkms_bounds
        dlnwave = self.PIXKMS / Templates.C_LIGHT
        kk = np.arange(1, radius+1)
        padwave = np.hstack((self.wave[lo] * np.exp(-dlnwave * kk[::-1]),
                             self.wave[hi-1] * np.exp(dlnwave * kk)))
        i0 = np.clip(np.searchsorted(self.wave, padwave, 'right') - 1, 0, self.npix-2)
        wt = np.clip((padwave - self.wave[i0]) / (self.wave[i0+1] - self.wave[i0]), 0., 1.)
        return i0, wt


    def _pad_mid(self, templateflux, radius):
        """Return the convolved wavelength range padded on each side.

        The padding samples the spectrum just outside :attr:`PIXKMS_BOUNDS`
        on the same constant-:attr:`PIXKMS` grid as the range itself, so a
        Gaussian kernel of up to ``radius`` pixels sees the true neighboring
        flux at the bounds rather than zeros.

        Parameters
        ----------
        templateflux : :class:`numpy.ndarray`
            Either a 1D spectrum or a 2D array of shape
            ``(ntemplates, nwavelengths)``.
        radius : :class:`int`
            Number of padding pixels on each side.

        Returns
        -------
        padflux : :class:`numpy.ndarray`
            Array of length ``hi - lo + 2*radius`` along the last axis.

        """
        lo, hi = self.pixkms_bounds
        if radius <= self.pad_radius:
            i0, wt = self.pad_interp
            keep = np.arange(self.pad_radius - radius, self.pad_radius + radius)
            i0, wt = i0[keep], wt[keep]
        else:
            i0, wt = self._pad_interp(radius)

        pad = templateflux[..., i0] * (1. - wt) + templateflux[..., i0+1] * wt
        return np.concatenate((pad[..., :radius], templateflux[..., lo:hi],
                               pad[..., radius:]), axis=-1)


    @staticmethod
    def _gaussian_radius(sigma):
        """Return the truncated radius (in pixels) of a Gaussian kernel with stddev ``sigma``."""
        truncate = 4.
        return int(truncate * sigma + 0.5)


    @staticmethod
    def _gaussian_kernel1d(sigma, radius, order=0):
        """Compute a 1-D Gaussian convolution kernel of width ``2*radius + 1``."""
        sigma2 = sigma * sigma
        x = np.arange(-radius, radius+1, dtype=np.float64)
        phi_x = np.exp(-0.5 / sigma2 * x ** 2)
        phi_x /= phi_x.sum()

        if order == 0:
            return phi_x
        else:
            # f(x) = q(x) * phi(x) = q(x) * exp(p(x))
            # f'(x) = (q'(x) + q(x) * p'(x)) * phi(x)
            # p'(x) = -1 / sigma ** 2
            # Implement q'(x) + q(x) * p'(x) as a matrix operator and apply to the
            # coefficients of q(x)
            exponent_range = np.arange(order + 1)
            q = np.zeros(order + 1)
            q[0] = 1
            D = np.diag(exponent_range[1:], 1)  # D @ q(x) = q'(x)
            P = np.diag(np.ones(order)/-sigma2, -1)  # P @ q(x) = q(x) * p'(x)
            Q_deriv = D + P
            for _ in range(order):
                q = Q_deriv.dot(q)
            q = (x[:, None] ** exponent_range).dot(q)
            return q * phi_x


    @staticmethod
    def klambda(wave):
        """Construct the total-to-selective dust attenuation curve k(lambda).

        Parameters
        ----------
        wave : :class:`numpy.ndarray`
            Rest-frame wavelength array in Angstroms.

        Returns
        -------
        klambda : :class:`numpy.ndarray`
            Total-to-selective attenuation curve, same shape as ``wave``.

        """
        dust_power = -0.7     # power-law slope
        dust_normwave = 5500. # pivot wavelength

        return (wave / dust_normwave)**dust_power
