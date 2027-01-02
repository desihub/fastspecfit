"""
fastspecfit.varpro
==================

General solver for the continuum.

At fixed values of a few nonlinear parameters, e.g., the dust optical depth, the
continuum is linear in the template coefficients. We therefore iterate only on
the nonlinear parameters and solve for the non-negative coefficients at every
step (variable projection).

The model varies smoothly with these parameters, so we compute the templates
once on a small grid of Chebyshev nodes and interpolate. Furthermore, they span a
space with many fewer dimensions than there are data points, so we project the
templates and the data onto an orthonormal basis for that space, which only
changes chi2 by a constant. None of this depends on the data, only on their
uncertainties, so all the Monte Carlo realizations share the same setup.

The number of nodes is the product over all the parameters, so this method is
not practical for more than about three free parameters.

"""
from dataclasses import dataclass

import numpy as np

from numba import jit
from numpy.polynomial import chebyshev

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


def solve_nonnegative(design, data):
    """Linear least squares with non-negative coefficients.

    If there are fewer data points than templates, the solution is not unique
    and depends on the algorithm. In that case, :func:`scipy.optimize.nnls` gives
    stellar masses which agree better with the ones from fitting spectra. However,
    it sometimes fails if the best value of a coefficient is almost exactly zero.

    Parameters
    ----------
    design : :class:`numpy.ndarray`, shape (ntemplates, ndata)
        Templates in units of the uncertainties of the data.
    data : :class:`numpy.ndarray`, shape (ndata,)
        Data in units of their uncertainties.

    Returns
    -------
    :class:`numpy.ndarray`, shape (ntemplates,)
        Best-fitting coefficients.

    """
    from scipy.optimize import nnls

    try:
        return nnls(design.T, data)[0]
    except RuntimeError:
        pass
    lo = np.zeros(len(design))
    return bounded_quadratic(design @ design.T, -(design @ data), lo, np.full(len(design), np.inf), lo)


def exponential_nodes(rate, tol=1e-6):
    """Number of Chebyshev nodes needed to interpolate ``exp(-rate * x)``.

    Parameters
    ----------
    rate : float
        Largest rate, for ``x`` between -1 and 1.
    tol : float, optional
        Maximum error relative to the largest value of the function. Defaults to
        1e-6.

    Returns
    -------
    int

    """
    # The first neglected Chebyshev coefficient is 2 * I_n(rate), where I_n is the
    # modified Bessel function, which is approximately 2 * (rate/2)**n / n!.
    n, err = 1, rate * np.exp(-rate)
    while err > tol or n < rate:
        n += 1
        err *= rate / (2. * n)
    return n


@dataclass(frozen=True)
class Parameter:
    """One nonlinear parameter of the continuum model.

    Parameters
    ----------
    bounds : tuple
        Minimum and maximum value; equal values fix the parameter.
    nnode : int
        Number of nodes used to interpolate the model between the bounds.
    log : bool, optional
        Interpolate in the logarithm of the parameter. Defaults to ``False``.
    prior : tuple or None, optional
        Mean and standard deviation of a Gaussian prior. Defaults to ``None``,
        i.e., all the values between the bounds are equally likely.

    """
    bounds: tuple
    nnode: int
    log: bool = False
    prior: tuple | None = None

    def value(self, u):
        """Value of the parameter; ``u`` is between -1 and 1."""
        if self.bounds[0] == self.bounds[1]:
            return float(self.bounds[0])
        lo, hi = np.log(self.bounds) if self.log else self.bounds
        val = lo + 0.5 * (u + 1.) * (hi - lo)
        return float(np.exp(val)) if self.log else float(val)

    def scaled(self, value):
        """Inverse of :meth:`value`."""
        if self.bounds[0] == self.bounds[1]:
            return 0.
        lo, hi = np.log(self.bounds) if self.log else self.bounds
        val = np.log(value) if self.log else value
        return float(2. * (val - lo) / (hi - lo) - 1.)

    def prior_resid(self, u):
        """Difference from the prior in units of sigma, and its derivative."""
        if self.prior is None or self.bounds[0] == self.bounds[1]:
            return 0., 0.
        mean, sigma = self.prior
        val = self.value(u)
        deriv = 0.5 * (np.log(self.bounds[1] / self.bounds[0]) * val if self.log
                       else self.bounds[1] - self.bounds[0])
        return (val - mean) / sigma, deriv / sigma


class VarProSolver(object):
    """Fit for the nonlinear parameters and non-negative template coefficients.

    Parameters
    ----------
    design : callable
        Function of the values of the nonlinear parameters which returns the
        templates in units of the uncertainties of the data, with shape
        ``(ntemplates, ndata)``. The last parameter varies the fastest.
    params : list of :class:`Parameter`
        Nonlinear parameters.

    """
    COMPRESS_TOL = 1e-12 # maximum relative (squared) error of the compressed templates
    MAXSTART = 3         # maximum number of starting points
    OVERSAMPLE = 4       # finer grid of starting points for a single parameter
    MAXITER = 100
    PERFECT_CHI2 = 1e-3  # see _center

    def __init__(self, design, params):
        from scipy.linalg import solve_triangular
        from scipy.linalg.lapack import dpstrf

        self.params = [Parameter(p.bounds, 1) if p.bounds[0] == p.bounds[1] else p for p in params]
        self.shape = tuple(p.nnode for p in self.params)
        self.unodes = [chebyshev.chebpts1(n) for n in self.shape] # in [-1, 1]

        # weighted templates at every node
        phi = np.array([design(*[p.value(u[i]) for p, u, i in zip(self.params, self.unodes, indx)])
                        for indx in np.ndindex(self.shape)])
        nnodes, ntemplates, ndata = phi.shape
        phi = phi.reshape(-1, ndata)

        # If a template does not depend on all the parameters, then it is the same at
        # many of the nodes, so only keep the first one (in order, for reproducibility).
        unique = {}
        same = np.array([unique.setdefault((i % ntemplates, hash(row.tobytes())), len(unique))
                         for i, row in enumerate(phi)])
        first = np.unique(same, return_index=True)[1]
        phi = phi[first]

        # Normalize the templates and find an orthonormal basis using a pivoted
        # Cholesky decomposition: phi = lower @ basis.
        self.norm = np.sqrt(np.max(np.sum(phi**2, axis=-1)[same].reshape(nnodes, ntemplates), axis=0))
        self.norm[self.norm == 0.] = 1.
        phi /= self.norm[first % ntemplates, np.newaxis]
        chol, piv, nbasis, _ = dpstrf(phi @ phi.T, lower=1, tol=self.COMPRESS_TOL)
        chol = np.tril(chol)[:, :nbasis]
        piv -= 1
        self.basis = solve_triangular(chol[:nbasis], phi[piv[:nbasis]], lower=True)
        lower = np.empty_like(chol)
        lower[piv] = chol

        # Chebyshev coefficients of the compressed templates
        nodes = lower[same].reshape(self.shape + (ntemplates, nbasis))
        cheb = nodes
        for axis, (u, n) in enumerate(zip(self.unodes, self.shape)):
            inv = np.linalg.inv(chebyshev.chebvander(u, n - 1))
            cheb = np.moveaxis(np.tensordot(inv, cheb, (1, axis)), 0, axis)
        self._set_nodes(nodes, cheb)


    def _set_nodes(self, nodes, cheb):
        self.cheb = cheb
        self.deriv = [chebyshev.chebder(np.eye(n)) for n in self.shape]

        # Grid of possible starting points. There can be narrow minima where the
        # best templates change, so use a finer grid if it is cheap.
        self.ugrid = self.unodes
        if len(self.shape) == 1 and self.shape[0] > 1:
            self.ugrid = [np.linspace(-1., 1., self.OVERSAMPLE * self.shape[0] + 1)]
            nodes = np.tensordot(chebyshev.chebvander(self.ugrid[0], self.shape[0] - 1), cheb, 1)
        self.grid = nodes.reshape((-1,) + nodes.shape[-2:])
        self.gram = self.grid @ self.grid.transpose(0, 2, 1)
        prior = [[p.prior_resid(u1)[0]**2 for u1 in u] for p, u in zip(self.params, self.ugrid)]
        self.prior_chi2 = sum(np.meshgrid(*prior, indexing='ij')) if prior else np.zeros(())


    def fix(self, index, value):
        """Return the solver with one of the parameters fixed.

        Parameters
        ----------
        index : int
            Which parameter to fix.
        value : float
            Its value, which must be between the bounds.

        Returns
        -------
        :class:`VarProSolver`
            Solver for the remaining parameters.

        """
        solver = object.__new__(type(self))
        solver.norm, solver.basis = self.norm, self.basis
        for name in ('params', 'unodes'):
            setattr(solver, name, [x for i, x in enumerate(getattr(self, name)) if i != index])
        solver.shape = tuple(p.nnode for p in solver.params)
        T = chebyshev.chebvander(self.params[index].scaled(value), self.shape[index] - 1).ravel()
        cheb = np.tensordot(T, self.cheb, (0, index))
        nodes = cheb
        for axis, (u, n) in enumerate(zip(solver.unodes, solver.shape)):
            V = chebyshev.chebvander(u, n - 1)
            nodes = np.moveaxis(np.tensordot(V, nodes, (1, axis)), 0, axis)
        solver._set_nodes(nodes, cheb)
        return solver


    def drop(self, index):
        """Return the solver without one of the templates.

        Parameters
        ----------
        index : int
            Which template to drop.

        Returns
        -------
        :class:`VarProSolver`
            Solver for the remaining templates.

        """
        solver = object.__new__(type(self))
        solver.params, solver.unodes, solver.shape = self.params, self.unodes, self.shape
        solver.basis = self.basis
        solver.norm = np.delete(self.norm, index)
        cheb = np.delete(self.cheb, index, axis=-2)
        nodes = cheb
        for axis, (u, n) in enumerate(zip(self.unodes, self.shape)):
            V = chebyshev.chebvander(u, n - 1)
            nodes = np.moveaxis(np.tensordot(V, nodes, (1, axis)), 0, axis)
        solver._set_nodes(nodes, cheb)
        return solver


    def _interpolate(self, x):
        """Compressed templates and their derivatives with respect to ``x``."""
        ntemplates, nbasis = self.cheb.shape[-2:]
        T = [chebyshev.chebvander(u, n - 1).ravel() for u, n in zip(x, self.shape)]

        def contract(vectors):
            A = self.cheb
            for v in vectors:
                A = (v @ A.reshape(len(v), -1)).reshape(A.shape[1:])
            return A

        value = contract(T)
        deriv = np.zeros((len(x), ntemplates, nbasis))
        for i, n in enumerate(self.shape):
            if n > 1:
                deriv[i] = contract(T[:i] + [T[i][:-1] @ self.deriv[i]] + T[i+1:])
        return value, deriv


    def _evaluate(self, x, proj):
        """Best coefficients, chi2, and the gradient and (approximate) curvature of chi2/2."""
        value, deriv = self._interpolate(x)
        gram = value @ value.T
        lo = np.zeros(len(gram))
        coeff = bounded_quadratic(gram, -(value @ proj), lo, np.full(len(gram), np.inf), lo)
        resid = coeff @ value - proj
        chi2 = resid @ resid

        # Jacobian of the residuals, accounting for the change in the
        # (nonzero) coefficients (Kaufman 1975)
        jac = coeff @ deriv
        F = coeff > 0.
        if np.any(F):
            jac = jac - np.linalg.lstsq(value[F].T, jac.T, rcond=1e-10)[0].T @ value[F]
        grad, curv = jac @ resid, jac @ jac.T

        for i, (p, u) in enumerate(zip(self.params, x)):
            r, dr = p.prior_resid(u)
            chi2 += r**2
            grad[i] += r * dr
            curv[i, i] += dr**2
        return coeff, chi2, grad, curv


    def _refine(self, x, proj):
        """Bounded Levenberg-Marquardt from the starting point ``x``."""
        coeff, chi2, grad, curv = self._evaluate(x, proj)
        damp = 1e-3
        for _ in range(self.MAXITER):
            H = curv + damp * np.diag(np.maximum(np.diag(curv), 1e-8 * np.max(curv, initial=0.)))
            step = bounded_quadratic(H, grad, -1. - x, 1. - x, np.zeros(len(x)))
            predicted = -(2. * grad @ step + step @ curv @ step)
            if not predicted > 1e-7:
                break
            new = np.clip(x + step, -1., 1.)
            trial = self._evaluate(new, proj)
            if trial[1] < chi2:
                x, (coeff, chi2, grad, curv) = new, trial
                damp = max(0.1 * damp, 1e-9)
            else:
                damp *= 10.
                if damp > 1e8:
                    break
        return x, coeff, chi2


    def _center(self, x, proj, offset):
        """Middle of the range of one parameter which fits the data perfectly.

        With as many free parameters as data points (e.g., three bandpasses),
        chi2 can be zero over a range of the parameter, so its value would
        otherwise depend on the starting point and on numerical noise.

        """
        def perfect(u):
            return self._evaluate(np.array([u]), proj)[1] + offset < self.PERFECT_CHI2

        ends = []
        for end in (-1., 1.):
            # march outward, and then bisect
            good, step = x[0], 0.1 * end
            while True:
                bad = np.clip(good + step, -1., 1.)
                if not perfect(bad):
                    break
                good = bad
                if good == end:
                    break
            if good != end:
                for _ in range(8):
                    mid = 0.5 * (good + bad)
                    if perfect(mid):
                        good = mid
                    else:
                        bad = mid
            ends.append(good)
        x = np.array([np.mean(ends)])
        coeff, chi2, _, _ = self._evaluate(x, proj)
        return x, coeff, chi2


    def solve(self, data, starts=None):
        """Fit one set of data.

        Parameters
        ----------
        data : :class:`numpy.ndarray`, shape (ndata,)
            Data in units of their uncertainties.
        starts : list of tuple of float or None, optional
            Values of the nonlinear parameters from which to start. Defaults to
            the lowest local minima of a grid, which can miss the best one if one
            parameter is so well constrained that the grid is too coarse for it.

        Returns
        -------
        values : list of float
            Best-fitting values of the nonlinear parameters.
        coeff : :class:`numpy.ndarray`, shape (ntemplates,)
            Best-fitting template coefficients.
        chi2 : float
            Chi-squared, including any priors.

        """
        proj = self.basis @ data
        offset = max(data @ data - proj @ proj, 0.) # what no model can fit

        if starts is None:
            # Start from the lowest local minima of the grid.
            chi2 = _grid_chi2(self.gram, self.grid @ proj).reshape(self.prior_chi2.shape) + self.prior_chi2
            lowest = np.ones(chi2.shape, bool)
            for axis in range(chi2.ndim):
                pad = np.pad(np.moveaxis(chi2, axis, 0), [(1, 1)] + [(0, 0)] * (chi2.ndim - 1),
                             constant_values=np.inf)
                lowest &= np.moveaxis((pad[1:-1] <= pad[:-2]) & (pad[1:-1] <= pad[2:]), 0, axis)
            starts = np.argwhere(lowest)
            starts = starts[np.argsort(chi2[lowest], kind='stable')][:self.MAXSTART]
            starts = [np.array([u[i] for u, i in zip(self.ugrid, start)]) for start in starts]
        else:
            starts = [np.array([p.scaled(value) for p, value in zip(self.params, start)]) for start in starts]

        fits = [self._refine(start, proj) for start in starts]
        x, coeff, chi2 = min(fits, key=lambda fit: fit[2])
        if self.shape != (1,) and len(self.shape) == 1 and np.any(coeff > 0.) \
                and chi2 + offset < self.PERFECT_CHI2:
            x, coeff, chi2 = self._center(x, proj, offset)

        values = [p.value(u) for p, u in zip(self.params, x)]
        return values, coeff / self.norm, chi2 + offset
