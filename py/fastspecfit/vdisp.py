"""
fastspecfit.vdisp
=================

Solver for the stellar velocity dispersion.

"""
import numpy as np

from fastspecfit.components import StellarContinuum
from fastspecfit.varpro import Parameter, VarProSolver, solve_nonnegative


class VdispSolver(object):
    """Fit for the velocity dispersion, tau(V), and template coefficients; see
    :mod:`fastspecfit.varpro`.

    The slope of the attenuation curve is fixed, because it is nearly degenerate
    with tau(V) over the fitted wavelengths.

    Parameters
    ----------
    CTools : :class:`fastspecfit.continuum.ContinuumTools`
        Initialized continuum-fitting tools for this object.
    templateflux : :class:`numpy.ndarray`, shape (ntemplates, npix)
        Native-resolution templates.
    specistd : :class:`numpy.ndarray`, shape (nspec,)
        Square root of the inverse variance of the spectrum; pixels which
        should not be fitted must be zero.
    vdisp_bounds, tauv_bounds : tuple, optional
        Bounds on the velocity dispersion kernel [km/s] and tau(V); equal
        ``tauv_bounds`` fix tau(V). Default to the bounds of ``CTools``.
    nvdisp, ntauv : int, optional
        Number of interpolation nodes for each parameter. For the default
        bounds, the defaults change chi2 by less than 1e-4.

    """
    def __init__(self, CTools, templateflux, specistd, vdisp_bounds=None,
                 tauv_bounds=None, nvdisp=12, ntauv=7):
        self.CTools = CTools
        self.templateflux = templateflux
        self.specistd = specistd
        self.keep = specistd > 0.

        vdisp_bounds = CTools.vdisp_bounds if vdisp_bounds is None else vdisp_bounds
        tauv_bounds = CTools.tauv_bounds if tauv_bounds is None else tauv_bounds

        self._last = (None, None) # the convolution is slow
        self.solver = VarProSolver(lambda vdisp, tauv: self._design(vdisp, tauv)[1],
                                   [Parameter(vdisp_bounds, nvdisp, log=vdisp_bounds[0] > 0.),
                                    Parameter(tauv_bounds, ntauv)])


    def _design(self, vdisp, tauv):
        """Full-wavelength attenuated templates, and at the fitted pixels in units of sigma."""
        CTools = self.CTools
        if self._last[0] != vdisp:
            # The fitted wavelengths are in the rest-frame optical, so neglect
            # the dust emission.
            templates = CTools.templates
            self._last = (vdisp, StellarContinuum(
                templates.convolve_vdisp(self.templateflux, vdisp),
                templates.wave, templates.dust_klambda, CTools.zfactors))
        attenflux = self._last[1].columns(tauv, CTools.dust_slope)
        specflux = CTools.continuum_to_spectroscopy_batch(attenflux)
        return attenflux, specflux[:, self.keep] * self.specistd[self.keep]


    def _data(self, specflux):
        return specflux[self.keep] * self.specistd[self.keep]


    def solve(self, specflux):
        """Fit one spectrum.

        Parameters
        ----------
        specflux : :class:`numpy.ndarray`, shape (nspec,)
            Observed-frame spectrum.

        Returns
        -------
        tauv : float
            Best-fitting tau(V).
        vdisp : float
            Best-fitting velocity dispersion kernel [km/s].
        coeff : :class:`numpy.ndarray`, shape (ntemplates,)
            Best-fitting template coefficients.

        """
        (vdisp, tauv), coeff, _ = self.solver.solve(self._data(specflux))
        return tauv, vdisp, coeff


    def scan(self, specflux, vdisps):
        """Fit one spectrum at several fixed values of the velocity dispersion.

        Parameters
        ----------
        specflux : :class:`numpy.ndarray`, shape (nspec,)
            Observed-frame spectrum.
        vdisps : :class:`numpy.ndarray`
            Velocity dispersion kernels [km/s], between the bounds.

        Returns
        -------
        tauv, chi2 : :class:`numpy.ndarray`
            Best-fitting tau(V) and chi-squared at each velocity dispersion.

        """
        data = self._data(specflux)
        fits = [self.solver.fix(0, vdisp).solve(data) for vdisp in vdisps]
        return np.array([values[0] for values, _, _ in fits]), np.array([chi2 for _, _, chi2 in fits])


    def model(self, specflux, tauv, vdisp):
        """Exact (i.e., not interpolated) model at a given tau(V) and velocity dispersion.

        Parameters
        ----------
        specflux : :class:`numpy.ndarray`, shape (nspec,)
            Observed-frame spectrum.
        tauv, vdisp : float
            Dust optical depth and velocity dispersion kernel [km/s].

        Returns
        -------
        coeff : :class:`numpy.ndarray`, shape (ntemplates,)
            Best-fitting template coefficients.
        contmodel : :class:`numpy.ndarray`, shape (npix,)
            Full-wavelength, native-resolution, observed-frame model spectrum.
        chi2 : float
            Chi-squared of the model.

        """
        attenflux, design = self._design(vdisp, tauv)
        data = self._data(specflux)
        coeff = solve_nonnegative(design, data)
        chi2 = np.sum((coeff @ design - data)**2)
        return coeff, coeff @ attenflux, chi2
