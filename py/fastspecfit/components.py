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

from fastspecfit.templates import DUST_SLOPE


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
