"""
fastspecfit.components
======================

Components of the continuum model.

At fixed values of a few nonlinear parameters, e.g., the dust optical depth, a
component is a linear combination of templates. Each one is a class with

* ``ncoeff``, the number of (non-negative) coefficients;
* ``columns``, which returns the spectrum of every template at the given
  nonlinear parameters, for solving for the coefficients; and
* ``model``, which returns their sum for the given coefficients.

The spectra are in the observed frame, at the resolution of the templates,
without the aperture correction or the DESI resolution.

"""
import numpy as np
from numba import jit

from fastspecfit.templates import DUST_SLOPE, Templates
from fastspecfit.util import trapz


@jit(nopython=True, nogil=True, fastmath=True, cache=True)
def attenuate(M, A, zfactors, wave, dustflux):
    """Attenuate a spectrum and add the dust emission, in place.

    The result is ``(M * A + L * dustflux) * zfactors``, where ``L`` is the
    luminosity absorbed by dust, i.e., the (trapezoidal) integral of
    ``M * (1 - A)``.

    Parameters
    ----------
    M : :class:`numpy.ndarray` [npix]
        Rest-frame spectrum, updated in place.
    A : :class:`numpy.ndarray` [npix]
        Fraction of the light which is transmitted.
    zfactors : :class:`numpy.ndarray` [npix]
        Redshift-dependent factors.
    wave : :class:`numpy.ndarray` [npix]
        Rest-frame wavelengths.
    dustflux : :class:`numpy.ndarray` [npix]
        Dust emission spectrum, normalized to unit luminosity.

    """
    # Attenuate and integrate in one pass.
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

    for i in range(len(M)):
        M[i] = (M[i] + lbol_diff * dustflux[i]) * zfactors[i]


@jit(nopython=True, nogil=True, fastmath=True, cache=True)
def attenuate_nodust(M, A, zfactors):
    """Attenuate a spectrum in place, without dust emission; see
    :func:`attenuate`."""
    for i in range(len(M)):
        M[i] *= A[i] * zfactors[i]


def transmission(tauv, klambda, dust_slope=DUST_SLOPE):
    """Fraction of the light transmitted by dust at each wavelength.

    Parameters
    ----------
    tauv : float
        V-band optical depth, tau(V).
    klambda : :class:`numpy.ndarray` [npix]
        Attenuation curve relative to the V-band, for a power law with the
        default slope.
    dust_slope : float, optional
        Power-law slope of the attenuation curve. Defaults to
        :data:`~fastspecfit.templates.DUST_SLOPE`.

    Returns
    -------
    :class:`numpy.ndarray` [npix]

    """
    # Use Numpy because this is very slow in Numba unless accelerated
    # transcendentals are available via, e.g., Intel SVML.
    if dust_slope != DUST_SLOPE:
        klambda = klambda**(dust_slope / DUST_SLOPE)
    A = -tauv * klambda
    return np.exp(A, out=A)


class StellarContinuum(object):
    """Stars attenuated by dust, which optionally re-emits the absorbed light.

    All the stars have the same attenuation, and we neglect the self-absorption
    of the dust emission.

    Parameters
    ----------
    templateflux : :class:`numpy.ndarray` [ntemplate, npix]
        Rest-frame templates, already convolved to the velocity dispersion.
    wave : :class:`numpy.ndarray` [npix]
        Rest-frame wavelengths.
    klambda : :class:`numpy.ndarray` [npix]
        Attenuation curve relative to the V-band, for a power law with the
        default slope.
    zfactors : :class:`numpy.ndarray` [npix]
        Redshift-dependent factors, including the attenuation by the
        intergalactic medium and the luminosity distance.
    dustflux : :class:`numpy.ndarray` [npix] or None, optional
        Dust emission spectrum, normalized to unit luminosity. Defaults to
        ``None``, i.e., no dust emission.

    """
    def __init__(self, templateflux, wave, klambda, zfactors, dustflux=None):
        self.templateflux = templateflux
        self.wave = wave
        self.klambda = klambda
        self.zfactors = zfactors
        self.dustflux = dustflux
        self.ncoeff = len(templateflux)
        self._phi = None # see _setup


    def _setup(self):
        """Allocate the arrays used by :meth:`columns`, and compute everything
        which does not depend on the dust attenuation."""
        self._phi = np.empty_like(self.templateflux)
        if self.dustflux is not None:
            # Write the energy balance as trapz(f, wave) = f @ weights, so that
            # only the attenuated luminosity depends on the dust attenuation.
            dwave = np.diff(self.wave)
            self._weights = np.zeros_like(self.wave)
            self._weights[:-1] += 0.5 * dwave
            self._weights[1:]  += 0.5 * dwave
            self._lum = self.templateflux @ self._weights
            self._zdustflux = self.dustflux * self.zfactors
            self._work = np.empty_like(self.templateflux)


    def columns(self, tauv, dust_slope=DUST_SLOPE):
        """Observed-frame spectrum of every template.

        Parameters
        ----------
        tauv : float
            V-band optical depth, tau(V).
        dust_slope : float, optional
            Power-law slope of the attenuation curve. Defaults to
            :data:`~fastspecfit.templates.DUST_SLOPE`.

        Returns
        -------
        :class:`numpy.ndarray` [ntemplate, npix]
            The array is overwritten by the next call, because allocating it
            takes a significant fraction of the time.

        """
        if self._phi is None:
            self._setup()

        A = transmission(tauv, self.klambda, dust_slope)
        phi = np.multiply(self.templateflux, A * self.zfactors, out=self._phi)
        if self.dustflux is not None:
            absorbed = self._lum - self.templateflux @ (A * self._weights)
            phi += np.multiply(absorbed[:, np.newaxis], self._zdustflux, out=self._work)
        return phi


    def model(self, coeff, tauv, dust_slope=DUST_SLOPE):
        """Observed-frame spectrum for the given template coefficients.

        This is ``coeff @ columns(tauv, dust_slope)``, but faster for a single model.

        Parameters
        ----------
        coeff : :class:`numpy.ndarray` [ntemplate]
            Template coefficients.
        tauv : float
            V-band optical depth, tau(V).
        dust_slope : float, optional
            Power-law slope of the attenuation curve. Defaults to
            :data:`~fastspecfit.templates.DUST_SLOPE`.

        Returns
        -------
        :class:`numpy.ndarray` [npix]

        """
        flux = coeff.dot(self.templateflux)
        A = transmission(tauv, self.klambda, dust_slope)
        if self.dustflux is None:
            attenuate_nodust(flux, A, self.zfactors)
        else:
            attenuate(flux, A, self.zfactors, self.wave, self.dustflux)
        return flux


def planck(wave, temperature):
    """Blackbody spectrum normalized to unit luminosity.

    Parameters
    ----------
    wave : :class:`numpy.ndarray` [npix]
        Wavelengths in Angstroms.
    temperature : float
        Temperature in K.

    Returns
    -------
    :class:`numpy.ndarray` [npix]
        F_lambda in 1/Angstrom.

    """
    c2 = 1.438776877e8 # hc/k [Angstrom K]
    x = c2 / (wave * temperature)
    # the integral of x**3 / (exp(x) - 1) is pi**4 / 15
    with np.errstate(over='ignore'):
        return 15. / np.pi**4 * x**4 / (wave * np.expm1(x))


class QuasarContinuum(object):
    """Continuum of a quasar.

    The components, with their names in the ``names`` attribute, are

    * ``PL``, a power law, with a coefficient which is its flux density at
      3000 A (rest);
    * ``FE_UV`` and ``FE_OPT``, iron emission blueward and redward of 4000 A (rest),
      broadened by a Gaussian. Their ratio varies by a factor of a few among
      quasars. The coefficients are the fluxes at 2250-2650 A and 4434-4684 A
      (rest);
    * ``BALMER``, the Balmer continuum, which is optically thick with a uniform
      temperature (Grandi 1982, Dietrich et al. 2002), and the high-order Balmer
      lines, which merge with it at the edge (e.g., Kovacevic et al. 2014). The
      coefficient is the flux density at 3000 A (rest);
    * ``HOST``, the host galaxy, i.e., a fixed combination of stellar populations.
      Only old stars are used by default, because younger ones are degenerate with
      the power law. The coefficient is the flux density at 4200 A (rest); and
    * ``HOT`` and ``WARM``, dust emission which is modeled as two blackbodies, with
      the median temperatures, and typical ratio, of luminous quasars
      (Hernan-Caballero et al. 2016, https://arxiv.org/abs/1605.04867). The
      coefficients are the bolometric fluxes.

    All the coefficients are observed-frame fluxes, before absorption by the
    intergalactic medium. The dust attenuates everything but its own emission and the
    host galaxy, and energy is not conserved, since the dust which emits is not
    necessarily along the line of sight. The coefficients are not corrected for this
    attenuation, because tau(V) is partly degenerate with the slope of the power law,
    and also represents the intrinsic curvature of the continuum.

    Parameters
    ----------
    wave : :class:`numpy.ndarray` [npix]
        Rest-frame wavelengths.
    redshift : float
        Redshift.
    transmission : :class:`numpy.ndarray` [npix]
        Fraction of the light transmitted by the intergalactic medium.
    fewave : :class:`numpy.ndarray` [nfewave]
        Rest-frame wavelengths of the iron template, with a constant pixel size in
        km/s.
    feflux : :class:`numpy.ndarray` [nfewave]
        Iron template, with the typical ratio of the UV and optical emission.
    fe_fwhm : float, optional
        Intrinsic width of the lines of the iron template in km/s.
    hostflux : :class:`numpy.ndarray` [nhost, npix] or None, optional
        Spectra of the stellar populations of the host galaxy, with any
        normalization; ``None`` for no host.
    hostweights : :class:`numpy.ndarray` [nhost] or None, optional
        Fraction of the light of the host at 4200 A from each population. Required
        with ``hostflux``.
    slope_break : tuple, optional
        Rest-frame wavelength of a break in the power law, and the change in the
        slope at longer wavelengths. Defaults to no break.
    dust_slope : float, optional
        Power-law slope of the dust attenuation curve.

    """
    PL_WAVE = 3000.       # reference wavelength [Angstrom]
    FE_FWHM = 900.        # intrinsic width of the lines of I Zw 1 [km/s]
    FE_SIGMA = 1400.      # default width, including the intrinsic one [km/s]
    FE_EDGE = 4000.       # between the UV and optical iron [Angstrom]
    # where the fluxes of the UV and optical iron are defined
    FE_UV_RANGE, FE_OPT_RANGE = (2250., 2650.), (4434., 4684.)
    # reference wavelength of the host galaxy, and another one which is near H-beta [Angstrom]
    HOST_WAVE, HOST_WAVE2 = 4200., 5100.
    HOST_AGE = 6.         # default stellar population [Gyr]
    HOST_VDISP = 200.     # velocity dispersion, which is not fit [km/s]
    TAUV = 0.             # default V-band optical depth
    TAUV_BOUNDS = (0., 1.) # a factor of ~100 at 1500 A
    TAUV_MAXREDSHIFT = 2.2 # tau(V) is degenerate with the slope at higher redshifts
    DUST_SLOPE = -1.3     # slope of the attenuation curve, similar to the SMC bar
    BALMER_EDGE = 3647.05 # vacuum [Angstrom]
    BALMER_TEMP = 15000.  # [K]
    BALMER_TAU = 1.       # optical depth at the edge
    BALMER_FWHM = 5000.   # [km/s]
    # Mean flux density of the Balmer lines from n=9 (H8, n=8, is fit as an emission
    # line), relative to the drop in the continuum at the edge; it is one for n>=20.
    # From PyNeb (Storey & Hummer 1995, Case B) at 15,000 K and 1e10 cm^-3. At the
    # density of the narrow-line region, the lines would not reach the continuum.
    BALMER_NMIN, BALMER_NMAX = 9, 400
    BALMER_LINES = (0.853, 0.909, 0.943, 0.963, 0.975, 0.983, 0.988, 0.991, 0.993, 0.994, 0.996)
    # Section 6.2 of Hernan-Caballero et al. (2016): the median temperatures are 1190 and
    # 415 K, and the median ratio of the hot and warm luminosities is 1.54.
    HOT_TEMP = 1200.      # [K]
    WARM_TEMP = 400.      # [K]
    WARM_HOT_RATIO = 0.65 # typical ratio of the bolometric luminosities

    MIN_PHOTWAVE = 2e4 # shortest effective wavelength of the photometry to fit [Angstrom]

    # output columns with the coefficients
    COLUMNS = {'PL': 'PL_FLUX', 'FE_UV': 'FE_UV_FLUX', 'FE_OPT': 'FE_OPT_FLUX',
               'BALMER': 'BALMERCONT_FLUX', 'HOST': 'HOST_FLUX_4200',
               'HOT': 'HOTDUST_FLUX', 'WARM': 'WARMDUST_FLUX'}

    def __init__(self, wave, redshift, transmission, fewave, feflux,
                 fe_fwhm=FE_FWHM, hostflux=None, hostweights=None,
                 slope_break=(3880., 0.), dust_slope=DUST_SLOPE):
        self.wave = wave
        self.redshift = redshift
        self.transmission = transmission
        self.fewave = fewave
        self.fe_fwhm = fe_fwhm
        # the lines cannot be narrower than in the template
        self.fe_sigma = max(self.FE_SIGMA, fe_fwhm / np.sqrt(8. * np.log(2.)))
        self.slope_break = slope_break
        self.dust_slope = dust_slope

        # Divide the template before it is broadened, so that the sum of the
        # segments does not depend on the edge. The typical ratio of their
        # coefficients is the one of the template.
        inrange = (fewave > self.FE_OPT_RANGE[0]) & (fewave < self.FE_OPT_RANGE[1])
        self.fe_ratio = trapz(feflux[inrange], x=fewave[inrange])
        optical = fewave >= self.FE_EDGE
        self.feflux = [feflux * ~optical, feflux * optical / self.fe_ratio]
        self._iron = {} # iron emission with each width, before attenuation
        self.names = ['PL', 'FE_UV', 'FE_OPT', 'BALMER', 'HOST', 'HOT', 'WARM']
        self.ncoeff = len(self.names)

        # rest-frame wavelengths where each component is not negligible
        balmer_max = self.BALMER_EDGE / (1. - 4. / self.BALMER_NMIN**2)
        self.waverange = {'PL': (0., np.inf), 'BALMER': (2000., balmer_max), 'HOST': (0., np.inf),
                          'HOT': (5000., np.inf), 'WARM': (15000., np.inf)}
        for name, flux in zip(('FE_UV', 'FE_OPT'), self.feflux):
            self.waverange[name] = tuple(fewave[flux > 0.][[0, -1]])

        self.klambda = Templates.klambda(wave)

        # wavelengths and weights which define each of the iron fluxes
        self._ferange = []
        for (lo, hi), flux in zip((self.FE_UV_RANGE, self.FE_OPT_RANGE), self.feflux):
            I = (fewave > lo) & (fewave < hi)
            self._ferange.append((Templates.klambda(fewave[I]), flux[I] / np.sum(flux[I])))

        if hostflux is None:
            hostflux, self.hostweights, self.host_ratio = np.zeros_like(wave), np.zeros(0), 0.
        else:
            norm = np.array([np.interp(self.HOST_WAVE, wave, flux) for flux in hostflux])
            hostflux = (hostweights / norm) @ hostflux
            self.hostweights = hostweights
            self.host_ratio = np.interp(self.HOST_WAVE2, wave, hostflux) # relative to HOST_WAVE

        # these only depend on the attenuation
        self._fixed = np.array([
            self._balmer(), hostflux, planck(wave, self.HOT_TEMP) / (1. + redshift),
            planck(wave, self.WARM_TEMP) / (1. + redshift)]) * transmission


    def _broaden(self, flux, sigma):
        """Broaden a spectrum with the wavelengths of the iron template, and
        interpolate it onto the wavelengths of the model."""
        from scipy.ndimage import gaussian_filter1d
        if sigma > 0.:
            flux = gaussian_filter1d(flux, sigma / Templates.FE_PIXKMS)
        return np.interp(self.wave, self.fewave, flux, left=0., right=0.)


    def _balmer(self):
        """Balmer continuum with unit flux density at 3000 A, and the high-order
        Balmer lines."""
        def model(wave):
            tau = self.BALMER_TAU * (wave / self.BALMER_EDGE)**3
            return planck(wave, self.BALMER_TEMP) * -np.expm1(-tau)

        flux = model(self.fewave) * (self.fewave < self.BALMER_EDGE)

        # The flux of each line is its mean flux density times the line spacing.
        n = np.arange(self.BALMER_NMIN - 1, self.BALMER_NMAX + 2)
        linewave = self.BALMER_EDGE / (1. - 4. / n**2)
        lineflux = model(self.BALMER_EDGE) * 0.5 * (linewave[:-2] - linewave[2:])
        lineflux[:len(self.BALMER_LINES)] *= self.BALMER_LINES
        edges = np.sqrt(self.fewave[1:] * self.fewave[:-1])
        flux[1:-1] += np.histogram(linewave[1:-1], bins=edges, weights=lineflux)[0] / np.diff(edges)

        return self._broaden(flux, self.BALMER_FWHM / np.sqrt(8. * np.log(2.))) / model(self.PL_WAVE)


    def reference_transmission(self, tauv):
        """Fraction of the light transmitted by dust where the coefficient of each
        component is defined.

        Returns
        -------
        :class:`numpy.ndarray` [ncoeff]

        """
        ref = np.ones(self.ncoeff)
        if tauv > 0.:
            ref[[0, 3]] = transmission(tauv, Templates.klambda(np.array([self.PL_WAVE])), self.dust_slope)
            ref[1:3] = [weight @ transmission(tauv, klambda, self.dust_slope)
                        for klambda, weight in self._ferange]
        return ref


    def _attenuate(self, flux, tauv, I):
        """Attenuate the components with indices ``I`` by dust, in place, without
        changing the meaning of their coefficients."""
        if tauv > 0.:
            flux *= transmission(tauv, self.klambda, self.dust_slope)
            flux /= self.reference_transmission(tauv)[I, np.newaxis]
        return flux


    def fixed(self, tauv=TAUV):
        """``BALMER``, ``HOST``, ``HOT``, and ``WARM``, which only depend on the V-band
        optical depth."""
        if tauv == 0.:
            return self._fixed
        flux = self._fixed.copy()
        self._attenuate(flux[:1], tauv, slice(3, 4))
        return flux


    def powerlaw(self, slope, tauv=TAUV):
        """Power law.

        Parameters
        ----------
        slope : float
            Slope of F_nu as a function of frequency (blueward of the break).
        tauv : float, optional
            V-band optical depth, tau(V).

        Returns
        -------
        :class:`numpy.ndarray` [1, npix]

        """
        flux = (self.wave / self.PL_WAVE)**(-2. - slope)
        breakwave, dslope = self.slope_break
        if dslope != 0.:
            flux *= np.maximum(self.wave / breakwave, 1.)**-dslope
        return self._attenuate((flux * self.transmission)[np.newaxis, :], tauv, slice(0, 1))


    def iron(self, sigma, tauv=TAUV):
        """Iron emission.

        Parameters
        ----------
        sigma : float
            Gaussian width of the lines in km/s, including the intrinsic width of
            the template.
        tauv : float, optional
            V-band optical depth, tau(V).

        Returns
        -------
        :class:`numpy.ndarray` [2, npix]
            ``FE_UV`` and ``FE_OPT``.

        """
        if sigma not in self._iron:
            if len(self._iron) >= 16: # enough for the nodes of QuasarSolver
                self._iron.clear()
            kernel = np.sqrt(max(sigma**2 - self.fe_fwhm**2 / (8. * np.log(2.)), 0.))
            flux = np.array([self._broaden(flux, kernel) for flux in self.feflux])
            self._iron[sigma] = flux * self.transmission / (1. + self.redshift)
        return self._attenuate(self._iron[sigma].copy(), tauv, slice(1, 3))


    def columns(self, slope, tauv, fe_sigma):
        """Observed-frame spectrum of every component; see :meth:`powerlaw` and
        :meth:`iron`.

        Returns
        -------
        :class:`numpy.ndarray` [ncoeff, npix]

        """
        return np.vstack((self.powerlaw(slope, tauv), self.iron(fe_sigma, tauv), self.fixed(tauv)))


    def model(self, coeff, slope, tauv, fe_sigma):
        """Observed-frame spectrum for the given coefficients.

        Returns
        -------
        :class:`numpy.ndarray` [npix]

        """
        return coeff @ self.columns(slope, tauv, fe_sigma)
