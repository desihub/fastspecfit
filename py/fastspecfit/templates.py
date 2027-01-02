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
DUST_SLOPE = -0.7 # power-law slope of the attenuation curve
# Bounds if the slope is fitted, which cover the slopes of star-forming galaxies
# at 0.5<z<2 (roughly -1.2 to -0.5; Kriek & Conroy 2013, ApJ, 775, L16).
DUST_SLOPE_BOUNDS = (-1.3, -0.4)
DUST_QPAH = 3.5 # percentage of the dust mass in PAHs (Draine & Li 2007)
DUST_GAMMA = 0.01 # fraction of the dust mass in photodissociation regions
VDISP_SIGMA_RELATION = (2.30, 0.25) # (a, b): log σ = a + b*(log M* − 11) [km/s]

class Templates(object):
    """Stellar population synthesis templates for continuum fitting.

    Reads SPS template spectra from a FITS file and convolves them to the
    nominal velocity dispersion.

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
    read_linefluxes : :class:`bool`, optional
        If ``True``, also read the model emission-line flux arrays.
        Default is ``False``.
    logzsol : :class:`float` or None, optional
        Stellar metallicity, log10(Z/Zsun), of the templates to use, which must
        be in the file. Defaults to solar, or to the only one in the file.
    iron_template : :class:`str` or None, optional
        Name of the iron template of quasars to use, which must be in the file.
        Defaults to the first one of :attr:`FE_NAMES` which is in the file.

    Notes
    -----
    There are two file layouts, and this class presents the same attributes for
    both. In the older one (before version 4.0.0), ``FLUX`` and ``LINEFLUX``
    are the spectra with everything included and of the lines alone, for a
    single set of templates, and ``DUSTFLUX`` is a single spectrum. In the
    newer one, the stars, nebular continuum, lines, and dust emission are
    separate, for a grid of metallicities; see ``bin/build-templates``.

    ``flux`` and ``flux_nolines`` are the templates at ``logzsol``, and
    ``flux_grid`` and ``flux_nolines_grid`` [nmetallicity, ntemplates, npix]
    are the ones at every metallicity in ``logzsol_grid``.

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

    # iron emission templates (used by build-templates)
    FE_PIXKMS = 75.  # [km/s]
    FE_NAMES = ('DESI', 'COMBINED') # default iron template, in order of preference
    FE_PIXKMS_BOUNDS = (1075., 7500.)

    DEFAULT_TEMPLATEVERSION = '4.3.0'
    DEFAULT_IMF = 'chabrier'

    def __init__(self, template_file=None, template_version=None, imf=None,
                 mintemplatewave=None, maxtemplatewave=40e4, vdisp_nominal=VDISP_NOMINAL,
                 vdisp_bounds=VDISP_BOUNDS, vdisp_sigma_relation=VDISP_SIGMA_RELATION,
                 read_linefluxes=False, logzsol=None, iron_template=None):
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

        # The newer files have separate components.
        self.has_components = 'STARS' in T
        if self.has_components:
            read = self._read_components
        else:
            read = self._read_combined
        self.imf, self.logzsol_grid, infos, templateflux, templateflux_nolines = read(T, templatewave)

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

        imet = self._metallicity_index(logzsol)
        self.logzsol = self.logzsol_grid[imet]
        self.ntemplates = templateflux.shape[1]

        if mintemplatewave is None:
            mintemplatewave = np.min(templatewave)

        keeplo = np.searchsorted(templatewave, mintemplatewave, 'left')
        keephi = np.searchsorted(templatewave, maxtemplatewave, 'right')
        self.wave = templatewave[keeplo:keephi]
        self.flux_grid = templateflux[:, :, keeplo:keephi]
        self.flux_nolines_grid = templateflux_nolines[:, :, keeplo:keephi]
        self.flux = self.flux_grid[imet]
        self.flux_nolines = self.flux_nolines_grid[imet]
        self.npix = len(self.wave)

        # dust attenuation curve
        self.dust_klambda = Templates.klambda(self.wave)
        if vdisp_bounds[0] > vdisp_bounds[1]:
            errmsg = f'vdisp_bounds must be (lo, hi) with lo <= hi; got {vdisp_bounds}'
            log.critical(errmsg)
            raise ValueError(errmsg)
        self.vdisp_nominal = vdisp_nominal # [km/s] σ_stars reported when vdisp unmeasured
        self.vdisp_nominal_kernel = self.vdisp_kernel(vdisp_nominal)
        self.vdisp_bounds = vdisp_bounds # [km/s]
        self.vdisp_sigma_relation = vdisp_sigma_relation # (a, b): log σ = a + b*(log M* − 11)

        pixkms_bounds = np.searchsorted(self.wave, self.PIXKMS_BOUNDS, 'left')
        self.pixkms_bounds = pixkms_bounds

        self.flux_nomvdisp = self.convolve_vdisp(self.flux, self.vdisp_nominal_kernel)

        self.flux_nolines_nomvdisp = self.convolve_vdisp(self.flux_nolines, self.vdisp_nominal_kernel)

        self.info_grid = infos
        self.info = infos[imet]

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

        # dust emission, normalized to unit luminosity
        if self.has_components:
            self._dustwave = T['DUSTWAVE'].read()
            self._dustbasis = T['DUST'].read() # [nqpah, 2, ndustwave]
            self._dustqpah = T['DUSTQPAH'].read()
            self.dustflux = self.dust_emission()
        else:
            if 'DUSTFLUX' not in T:
                errmsg = f'Templates file {template_file} missing mandatory extension DUSTFLUX.'
                log.critical(errmsg)
                raise IOError(errmsg)
            self.dustflux = T['DUSTFLUX'].read()[keeplo:keephi]

        # Iron emission of quasars, for the fastqso mode; only in version 4.1.0 and later, unless built with --no-agn.
        self.fe, self.fe_name = {}, None # empty for the older templates
        if 'FE' in T:
            self.fewave = T['FEWAVE'].read()
            feinfo = T['FEINFO'].read()
            names = np.char.strip(feinfo['NAME'].astype(str)).tolist()
            self.fe = dict(zip(names, T['FE'].read()))
            # intrinsic width of the lines; the older files only have templates from I Zw 1
            fwhm = feinfo['FWHM'] if 'FWHM' in feinfo.dtype.names else np.full(len(names), 900.)
            self.fe_fwhm = dict(zip(names, fwhm.tolist())) # [km/s]
            self.fe_name = iron_template or next((name for name in self.FE_NAMES if name in names), None)
            if self.fe_name not in names:
                errmsg = f'The templates {self.file} do not have the iron template {self.fe_name}.'
                log.critical(errmsg)
                raise ValueError(errmsg)

        # Read the model emission-line fluxes; only present for
        # template_version>=1.1.1 and generally only useful to a power-user.
        if read_linefluxes:
            if self.has_components:
                self.linewaves  = T['LINEWAVE'].read()
                self.linefluxes = T['LINES'].read()[imet].T
            else:
                self.linewaves  = T['LINEWAVES'].read()
                self.linefluxes = T['LINEFLUXES'].read()


    @staticmethod
    def _read_combined(T, wave):
        """Read the templates from a file with the older layout.

        Parameters
        ----------
        T : :class:`fitsio.FITS`
            Open template file.
        wave : :class:`numpy.ndarray` [npix]
            Wavelengths of the templates.

        Returns
        -------
        imf : :class:`str`
            Initial mass function.
        logzsol : :class:`numpy.ndarray` [nmetallicity]
            Metallicity of each set of templates; NaN if a set has more than one.
        infos : list of :class:`astropy.table.Table`
            Age (yr), metallicity, surviving stellar mass, star formation rate,
            and width of the age bin (yr) of the templates in each set.
        flux, flux_nolines : :class:`numpy.ndarray` [nmetallicity, ntemplates, npix]
            Templates with and without the nebular emission lines.

        """
        flux = np.transpose(T['FLUX'].read()).copy()
        lineflux = np.transpose(T['LINEFLUX'].read()).copy()
        info = Table(T['METADATA'].read())
        logzsol = np.unique(info['zzsun'])
        logzsol = np.array([logzsol[0] if len(logzsol) == 1 else np.nan], dtype='f8')
        return (T['METADATA'].read_header()['IMF'], logzsol, [info],
                flux[np.newaxis], (flux - lineflux)[np.newaxis])


    @staticmethod
    def _read_components(T, wave):
        """Read the templates from a file with separate components; see
        :meth:`_read_combined`."""
        grid, ages, ssp = (T[ext].read() for ext in ('METALLICITY', 'AGE', 'SSPINFO'))
        shape = (len(grid), len(ages))
        ssp = {col: ssp[col].reshape(shape) for col in ssp.dtype.names}

        flux_nolines = T['STARS'].read()
        nebcont = Templates.nebular_continuum(T['NEBCONT'].read(), T['NEBINFO'].read()['TE'], grid['TE'])
        flux_nolines += ssp['HBETA'][:, :, np.newaxis] * nebcont[:, np.newaxis, :]
        flux = flux_nolines.copy()
        if 'LINES' in T:
            flux += T['LINES'].read() @ Templates.line_profiles(wave, T['LINEWAVE'].read())

        infos = [Table({'age': ages['AGE'], 'zzsun': np.full(len(ages), logzsol, 'f4'),
                        'mstar': ssp['MSTAR'][i], 'sfr': ssp['SFR'][i], 'dt': ages['DT']})
                 for i, logzsol in enumerate(grid['LOGZSOL'])]
        return T[0].read_header()['IMF'], grid['LOGZSOL'].astype('f8'), infos, flux, flux_nolines


    def _metallicity_index(self, logzsol):
        """Index of the given metallicity in the file; see :class:`Templates`."""
        grid = self.logzsol_grid
        if logzsol is None:
            if len(grid) == 1:
                return 0
            logzsol = 0.
        I = np.where(np.isclose(grid, logzsol, rtol=0., atol=1e-3))[0]
        if len(I) == 0:
            errmsg = f'Templates file {self.file} has no templates with log10(Z/Zsun)={logzsol}; choose from {grid}.'
            log.critical(errmsg)
            raise ValueError(errmsg)
        return I[0]


    @staticmethod
    def nebular_continuum(nebcont, te_grid, te):
        """Interpolate the nebular continuum linearly in electron temperature.

        Parameters
        ----------
        nebcont : :class:`numpy.ndarray` [nte, npix]
            Nebular continuum per unit H-beta luminosity.
        te_grid : :class:`numpy.ndarray` [nte]
            Electron temperatures of ``nebcont`` in K, in increasing order.
        te : :class:`numpy.ndarray` [ntemp]
            Electron temperatures in K; limited to the range of ``te_grid``.

        Returns
        -------
        :class:`numpy.ndarray` [ntemp, npix]

        """
        te = np.clip(te, te_grid[0], te_grid[-1])
        weights = np.array([np.interp(te, te_grid, row) for row in np.eye(len(te_grid))]) # [nte, ntemp]
        return weights.T @ nebcont


    @staticmethod
    def line_profiles(wave, linewave):
        """Profiles of the nebular emission lines in the templates.

        These are the same as in FSPS (``add_nebular.f90``), i.e., Gaussian in
        F_nu with a standard deviation of two pixels. They are only meant for
        photometry.

        Parameters
        ----------
        wave : :class:`numpy.ndarray` [npix]
            Wavelengths of the templates in Angstroms.
        linewave : :class:`numpy.ndarray` [nline]
            Wavelengths of the lines in Angstroms.

        Returns
        -------
        :class:`numpy.ndarray` [nline, npix]
            F_lambda profile of each line, for a unit flux.

        """
        i = np.clip(np.searchsorted(wave, linewave, 'right') - 1, 0, len(wave) - 2)
        sigma = 2. * (wave[i+1] - wave[i])[:, np.newaxis]
        linewave = np.asarray(linewave)[:, np.newaxis]
        return (np.exp(-0.5 * ((wave - linewave) / sigma)**2) / (np.sqrt(2. * np.pi) * sigma) *
                (linewave / wave)**2)


    def dust_emission(self, qpah=DUST_QPAH, gamma=DUST_GAMMA):
        """Draine & Li (2007) dust emission spectrum.

        Only possible if the templates have separate components. The minimum
        intensity of the radiation field, Umin, is fixed when they are built.

        Parameters
        ----------
        qpah : :class:`float`, optional
            Percentage of the dust mass in PAHs. Defaults to :data:`DUST_QPAH`.
        gamma : :class:`float`, optional
            Fraction of the dust mass heated by a power-law distribution of
            intensities, i.e., in photodissociation regions. Defaults to
            :data:`DUST_GAMMA`.

        Returns
        -------
        :class:`numpy.ndarray` [npix]
            Spectrum normalized to unit luminosity.

        """
        from fastspecfit.util import trapz

        if not self.has_components:
            errmsg = f'The dust emission in templates file {self.file} is fixed.'
            log.critical(errmsg)
            raise ValueError(errmsg)

        grid = self._dustqpah
        if not (grid[0] <= qpah <= grid[-1] and 0. <= gamma <= 1.):
            errmsg = f'qpah={qpah} must be between {grid[0]} and {grid[-1]}, and gamma={gamma} between 0 and 1.'
            log.critical(errmsg)
            raise ValueError(errmsg)

        i = np.clip(np.searchsorted(grid, qpah, 'right') - 1, 0, len(grid) - 2)
        frac = (qpah - grid[i]) / (grid[i+1] - grid[i])
        diffuse, pdr = (1. - frac) * self._dustbasis[i] + frac * self._dustbasis[i+1]
        flux = (1. - gamma) * diffuse + gamma * pdr
        flux /= trapz(flux, x=self._dustwave)
        return np.interp(self.wave, self._dustwave, flux, left=0.)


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


    def vdisp_kernel(self, vdisp):
        """Convolution kernel needed to broaden the templates to ``vdisp``.

        Parameters
        ----------
        vdisp : :class:`float`
            Stellar velocity dispersion in km/s (e.g., ``VDISP`` in the output
            catalogs), which includes the native resolution of the templates.

        Returns
        -------
        kernel : :class:`float`
            Velocity dispersion kernel in km/s; zero if ``vdisp`` is not
            larger than the resolution of the templates.

        """
        return float(np.sqrt(max(0., float(vdisp)**2 - self.SIGMA_C3K**2)))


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
    def klambda(wave, slope=DUST_SLOPE):
        """Construct the total-to-selective dust attenuation curve k(lambda).

        Parameters
        ----------
        wave : :class:`numpy.ndarray`
            Rest-frame wavelength array in Angstroms.
        slope : :class:`float`, optional
            Power-law slope. Defaults to :data:`DUST_SLOPE`.

        Returns
        -------
        klambda : :class:`numpy.ndarray`
            Total-to-selective attenuation curve, same shape as ``wave``.

        """
        dust_normwave = 5500. # pivot wavelength

        return (wave / dust_normwave)**slope
