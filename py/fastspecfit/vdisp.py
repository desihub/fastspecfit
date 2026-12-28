"""
fastspecfit.vdisp
=================

Solver for the stellar velocity dispersion.

At fixed velocity dispersion and dust optical depth, tau(V), the (dust-attenuated)
stellar continuum is linear in the template coefficients. We therefore iterate
only on these two parameters and solve for the non-negative coefficients at
every step (variable projection).

The convolved, attenuated, and resampled templates vary smoothly with both
parameters, so we compute them once on a small grid of Chebyshev nodes and
interpolate. Furthermore, they span a space with many fewer dimensions than
there are pixels, so we project the templates and the data onto an orthonormal
basis for that space, which leaves chi2 unchanged up to an additive constant.
None of this depends on the observed spectrum, only on its inverse variance, so
all the Monte Carlo realizations of a spectrum share the same setup.

"""
import numpy as np

from numba import jit
from numpy.polynomial import chebyshev

from fastspecfit.components import StellarContinuum
from fastspecfit.emline_fit.solver import bounded_quadratic


@jit(nopython=True, nogil=True, cache=True)
def _grid_chi2(gram, proj):
    """Minimum over non-negative ``c`` of ``c @ gram[i] @ c - 2 * proj[i] @ c``."""
    ngrid, ntemplates = proj.shape
    lo, hi = np.zeros(ntemplates), np.full(ntemplates, np.inf)
    chi2 = np.empty(ngrid)
    for i in range(ngrid):
        c = bounded_quadratic(gram[i], -proj[i], lo, hi, lo)
        chi2[i] = c @ gram[i] @ c - 2. * proj[i] @ c
    return chi2


class VdispSolver(object):
    """Fit for the velocity dispersion, tau(V), and template coefficients.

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
    COMPRESS_TOL = 1e-12 # maximum relative (squared) error of the compressed templates
    MAXSTART = 3         # maximum number of starting points
    MAXITER = 100

    def __init__(self, CTools, templateflux, specistd, vdisp_bounds=None,
                 tauv_bounds=None, nvdisp=12, ntauv=7):
        from scipy.linalg import solve_triangular
        from scipy.linalg.lapack import dpstrf

        self.CTools = CTools
        self.templateflux = templateflux
        self.specistd = specistd
        self.keep = specistd > 0.

        vdisp_bounds = CTools.vdisp_bounds if vdisp_bounds is None else vdisp_bounds
        self.tauv_bounds = CTools.tauv_bounds if tauv_bounds is None else tauv_bounds
        if self.tauv_bounds[0] == self.tauv_bounds[1]:
            ntauv = 1
        # interpolate in log(vdisp)
        self.logv_bounds = np.log(vdisp_bounds)

        ntemplates = len(templateflux)
        self.shape = (nvdisp, ntauv)
        self.unodes = chebyshev.chebpts1(nvdisp) # in [-1, 1]
        self.tnodes = chebyshev.chebpts1(ntauv)

        # weighted templates at every node
        design = np.empty((nvdisp, ntauv, ntemplates, np.count_nonzero(self.keep)))
        for i, u in enumerate(self.unodes):
            component = self._component(self._vdisp(u))
            for j, t in enumerate(self.tnodes):
                design[i, j] = self._design(component, self._tauv(t))[1]

        # Normalize the templates and find an orthonormal basis using a pivoted
        # Cholesky decomposition: design = lower @ basis.
        self.norm = np.sqrt(np.max(np.sum(design**2, axis=-1), axis=(0, 1)))
        self.norm[self.norm == 0.] = 1.
        design /= self.norm[:, np.newaxis]
        design = design.reshape(-1, design.shape[-1])
        chol, piv, nbasis, _ = dpstrf(design @ design.T, lower=1, tol=self.COMPRESS_TOL)
        chol = np.tril(chol)[:, :nbasis]
        piv -= 1
        self.basis = solve_triangular(chol[:nbasis], design[piv[:nbasis]], lower=True)
        lower = np.empty_like(chol)
        lower[piv] = chol

        self.nodes = lower.reshape(nvdisp * ntauv, ntemplates, nbasis)
        self.gram = self.nodes @ self.nodes.transpose(0, 2, 1)

        # Chebyshev coefficients of the compressed templates
        uinv = np.linalg.inv(chebyshev.chebvander(self.unodes, nvdisp - 1))
        tinv = np.linalg.inv(chebyshev.chebvander(self.tnodes, ntauv - 1))
        self.cheb = np.einsum('ki,lj,ij...->kl...', uinv, tinv,
                              self.nodes.reshape(nvdisp, ntauv, -1), optimize=True)
        self.uderiv = chebyshev.chebder(np.eye(nvdisp))
        self.tderiv = chebyshev.chebder(np.eye(ntauv))


    def _vdisp(self, u):
        lo, hi = self.logv_bounds
        return float(np.exp(lo + 0.5 * (u + 1.) * (hi - lo)))


    def _tauv(self, t):
        lo, hi = self.tauv_bounds
        return float(lo + 0.5 * (t + 1.) * (hi - lo))


    def _component(self, vdisp):
        """Stellar continuum at a given velocity dispersion. The fitted
        wavelengths are in the rest-frame optical, so neglect dust emission."""
        templates = self.CTools.templates
        return StellarContinuum(templates.convolve_vdisp(self.templateflux, vdisp),
                                templates.wave, templates.dust_klambda, self.CTools.zfactors)


    def _design(self, component, tauv):
        """Full-wavelength attenuated templates, and at the fitted pixels in units of sigma."""
        attenflux = component.columns(tauv)
        specflux = self.CTools.continuum_to_spectroscopy_batch(attenflux)
        return attenflux, specflux[:, self.keep] * self.specistd[self.keep]


    def _interpolate(self, x):
        """Compressed templates and their derivatives with respect to ``x``."""
        nvdisp, ntauv = self.shape
        _, ntemplates, nbasis = self.nodes.shape
        T = [chebyshev.chebvander(x[i:i+1], n - 1)[0] for i, n in enumerate(self.shape)]
        A = np.tensordot(T[0], self.cheb, 1)
        value = (T[1] @ A).reshape(ntemplates, nbasis)

        deriv = np.zeros((2, ntemplates, nbasis))
        dT = T[0][:-1] @ self.uderiv
        deriv[0] = (T[1] @ np.tensordot(dT, self.cheb, 1)).reshape(ntemplates, nbasis)
        if ntauv > 1:
            dT = T[1][:-1] @ self.tderiv
            deriv[1] = (dT @ A).reshape(ntemplates, nbasis)
        return value, deriv


    def _evaluate(self, x, data):
        """Best coefficients, chi2, and the gradient and (approximate) curvature of chi2/2."""
        value, deriv = self._interpolate(x)
        gram = value @ value.T
        lo = np.zeros(len(gram))
        coeff = bounded_quadratic(gram, -(value @ data), lo, np.full(len(gram), np.inf), lo)
        resid = coeff @ value - data

        # Jacobian of the residuals, accounting for the change in the
        # (nonzero) coefficients (Kaufman 1975)
        jac = coeff @ deriv
        F = coeff > 0.
        if np.any(F):
            jac = jac - np.linalg.lstsq(value[F].T, jac.T, rcond=1e-10)[0].T @ value[F]
        return coeff, resid @ resid, jac @ resid, jac @ jac.T


    def _refine(self, x, data):
        """Bounded Levenberg-Marquardt from the starting point ``x``."""
        coeff, chi2, grad, curv = self._evaluate(x, data)
        damp = 1e-3
        for _ in range(self.MAXITER):
            H = curv + damp * np.diag(np.maximum(np.diag(curv), 1e-8 * np.max(curv)))
            step = bounded_quadratic(H, grad, -1. - x, 1. - x, np.zeros(2))
            predicted = -(2. * grad @ step + step @ curv @ step)
            if not predicted > 1e-7:
                break
            new = np.clip(x + step, -1., 1.)
            trial = self._evaluate(new, data)
            if trial[1] < chi2:
                x, (coeff, chi2, grad, curv) = new, trial
                damp = max(0.1 * damp, 1e-9)
            else:
                damp *= 10.
                if damp > 1e8:
                    break
        return x, coeff, chi2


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
        data = self.basis @ (specflux[self.keep] * self.specistd[self.keep])

        # Start from the lowest local minima of the grid of nodes.
        chi2 = _grid_chi2(self.gram, self.nodes @ data).reshape(self.shape)
        pad = np.pad(chi2, 1, constant_values=np.inf)
        neighbors = np.min([pad[:-2, 1:-1], pad[2:, 1:-1], pad[1:-1, :-2], pad[1:-1, 2:]], axis=0)
        starts = np.argwhere(chi2 <= neighbors)
        starts = starts[np.argsort(chi2[tuple(starts.T)], kind='stable')][:self.MAXSTART]

        fits = [self._refine(np.array([self.unodes[i], self.tnodes[j]]), data) for i, j in starts]
        x, coeff, _ = min(fits, key=lambda fit: fit[2])
        return self._tauv(x[1]), self._vdisp(x[0]), coeff / self.norm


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
        attenflux, design = self._design(self._component(vdisp), tauv)
        design = design / self.norm[:, np.newaxis]
        data = specflux[self.keep] * self.specistd[self.keep]
        lo = np.zeros(len(design))
        coeff = bounded_quadratic(design @ design.T, -(design @ data), lo,
                                  np.full(len(design), np.inf), lo)
        chi2 = np.sum((coeff @ design - data)**2)
        coeff = coeff / self.norm
        return coeff, coeff @ attenflux, chi2
