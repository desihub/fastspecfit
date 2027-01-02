"""Variable-projection solver for the emission-line model.

At fixed line kinematics (velocity shifts and widths), the model is linear in
the line amplitudes and in the slopes and intercepts of any continuum patches.
We therefore iterate only on the kinematics, with a bounded
Levenberg-Marquardt algorithm, and solve exactly for the linear parameters
(subject to their bounds) at every step.

A doublet with a free but bounded amplitude ratio, ``rmin <= A2/A1 <= rmax``, is
also linear: ``(A1, A2) = c1 * (1, rmin) + c2 * (1, rmax)``, where ``c1`` and
``c2`` have the same sign.

All the calculations are done with the normal equations, whose size is the
number of parameters, so the spectrum is only needed to update them when the
kinematics change.

"""
import numpy as np

from numba import jit

from fastspecfit.resolution import SIGMA0_ANGSTROM

from .interface import mulWMJ
from .jacobian import emline_model_jacobian, patch_jacobian


@jit(nopython=True, nogil=True, cache=True)
def _add_gram(endpts, vals, y, offset, G, b):
    """Add one camera's contribution to ``G = J.T @ J`` and ``b = J.T @ y``.

    The columns of ``J`` are sparse, with nonzero values ``vals[i]`` over the
    (camera-relative) pixels ``endpts[i]``.

    """
    n = endpts.shape[0]
    for i in range(n):
        si, ei = endpts[i]
        if si == ei:
            continue
        acc = 0.
        for k in range(si, ei):
            acc += vals[i, k-si] * y[k+offset]
        b[i] += acc
        for j in range(i+1):
            sj, ej = endpts[j]
            s, e = max(si, sj), min(ei, ej)
            if s < e:
                acc = np.dot(vals[i, s-si:e-si], vals[j, s-sj:e-sj])
                G[i, j] += acc
                if i != j:
                    G[j, i] += acc


@jit(nopython=True, nogil=True, cache=True)
def _cross_gram(endpts1, vals1, endpts2, vals2, offset, G):
    """Add ``J1.T @ J2`` to ``G``, where ``offset`` is added to ``endpts1``."""
    for i in range(endpts1.shape[0]):
        si, ei = endpts1[i, 0] + offset, endpts1[i, 1] + offset
        for j in range(endpts2.shape[0]):
            sj, ej = endpts2[j]
            s, e = max(si, sj), min(ei, ej)
            if s < e:
                G[i, j] += np.dot(vals1[i, s-si:e-si], vals2[j, s-sj:e-sj])


@jit(nopython=True, nogil=True, cache=True)
def _project(G, M):
    """Compute ``M.T @ G @ M``, where ``G`` is symmetric and ``M`` is sparse."""
    n, m = M.shape
    rows, cols = np.nonzero(M)
    GM = np.zeros((m, n)) # transposed
    for k, i in zip(rows, cols):
        v = M[k, i]
        for j in range(n):
            GM[i, j] += v * G[k, j]
    H = np.zeros((m, m))
    for i in range(m):
        for k, j in zip(rows, cols):
            H[i, j] += GM[i, k] * M[k, j]
    return H


@jit(nopython=True, nogil=True, cache=True)
def bounded_quadratic(H, g, lo, hi, x0):
    """Minimize ``0.5 * x @ H @ x + g @ x`` subject to ``lo <= x <= hi``.

    Active-set algorithm (Stark & Parker 1995), started from ``x0``. Variables
    with no curvature are left at their (clipped) starting values.

    Parameters
    ----------
    H : :class:`numpy.ndarray`, shape (n, n)
        Symmetric positive semi-definite matrix.
    g : :class:`numpy.ndarray`, shape (n,)
        Linear term.
    lo, hi : :class:`numpy.ndarray`, shape (n,)
        Lower and upper bounds.
    x0 : :class:`numpy.ndarray`, shape (n,)
        Starting point.

    Returns
    -------
    x : :class:`numpy.ndarray`, shape (n,)
        Solution.

    """
    n = len(g)
    x = np.minimum(np.maximum(x0, lo), hi)

    # rescale to unit diagonal
    scale = np.zeros(n)
    dmax = 0.
    for i in range(n):
        dmax = max(dmax, H[i, i])
    live = np.zeros(n, dtype=np.bool_)
    for i in range(n):
        if H[i, i] > 1e-14 * dmax and lo[i] < hi[i]:
            live[i] = True
            scale[i] = 1. / np.sqrt(H[i, i])

    free = live & (x > lo) & (x < hi)
    blocked = np.zeros(n, dtype=np.bool_) # cannot be freed until x moves
    last = -1

    for _ in range(10 * n + 10):
        # minimize over the free variables, stopping at the first bound
        while True:
            F = np.where(free)[0]
            nF = len(F)
            if nF == 0:
                break
            A = np.empty((nF, nF))
            r = np.empty(nF)
            for p in range(nF):
                i = F[p]
                acc = g[i]
                for j in range(n):
                    acc += H[i, j] * x[j]
                r[p] = -acc * scale[i]
                for q in range(nF):
                    A[p, q] = H[i, F[q]] * scale[i] * scale[F[q]]
                A[p, p] += 1e-11
            step = np.linalg.solve(A, r)

            alpha, hit = 1., -1
            for p in range(nF):
                i = F[p]
                d = step[p] * scale[i]
                if x[i] + d < lo[i]:
                    t = (lo[i] - x[i]) / d
                elif x[i] + d > hi[i]:
                    t = (hi[i] - x[i]) / d
                else:
                    continue
                if t < alpha:
                    alpha, hit = max(t, 0.), i
            for p in range(nF):
                i = F[p]
                x[i] = min(max(x[i] + alpha * step[p] * scale[i], lo[i]), hi[i])
            if hit == -1:
                blocked[:] = False
                break
            x[hit] = lo[hit] if step[np.searchsorted(F, hit)] < 0. else hi[hit]
            free[hit] = False
            if alpha > 0.:
                blocked[:] = False
            if hit == last: # freed variable went straight back to its bound
                blocked[hit] = True

        # free the variable which most violates the optimality conditions
        worst, last = 1e-9, -1
        for i in range(n):
            if live[i] and not free[i] and not blocked[i]:
                w = g[i]
                for j in range(n):
                    w += H[i, j] * x[j]
                w *= scale[i]
                if x[i] >= hi[i]:
                    w = -w
                if -w > worst:
                    worst, last = -w, i
        if last == -1:
            break
        free[last] = True

    return x


class VarProSolver(object):
    """Fit the emission-line model by variable projection.

    Parameters
    ----------
    obs_bin_centers : :class:`numpy.ndarray`
        Center wavelength of each observed wavelength bin.
    obs_fluxes : :class:`numpy.ndarray`
        Observed flux in each wavelength bin.
    obs_weights : :class:`numpy.ndarray`
        Weighting factors for each wavelength bin in the residual.
    redshift : float
        Redshift of the observed spectrum.
    line_wavelengths : :class:`numpy.ndarray`
        Nominal rest-frame wavelengths of all fitted lines in Angstroms.
    resolution_matrices : tuple of :class:`fastspecfit.resolution.Resolution`
        Resolution matrices for each camera.
    camerapix : :class:`numpy.ndarray` of int
        Start and end wavelength bin indices for each camera.
    isfree : :class:`numpy.ndarray` of bool
        Which of the ``3*nlines`` line parameters are free.
    tiedtoparam : :class:`numpy.ndarray` of int
        Index of the source of each tied parameter (-1 if not tied).
    tiedfactor : :class:`numpy.ndarray`
        Multiplicative factor of each tied parameter.
    doublet_idx, doublet_src : :class:`numpy.ndarray` of int
        Indices of the doublet-ratio parameters and of their reference
        amplitudes.
    bounds : :class:`numpy.ndarray`, shape (3*nlines, 2)
        Lower and upper bounds of the line parameters.
    continuum_patches : dict or None, optional
        Patch pedestal parameters, or ``None`` if not used.
    prior : tuple of :class:`numpy.ndarray` or None, optional
        Mean and standard deviation of a Gaussian prior on each of the
        ``3*nlines`` line parameters; only used for the kinematic parameters.

    """
    # Maximum change of the velocity shifts and widths in one step, as a
    # fraction of the line width (or MINWIDTH [km/s], if larger).
    MAXSTEP_VSHIFT = 0.5
    MAXSTEP_SIGMA = 0.3
    MINWIDTH = 50.

    def __init__(self, obs_bin_centers, obs_fluxes, obs_weights, redshift,
                 line_wavelengths, resolution_matrices, camerapix, isfree,
                 tiedtoparam, tiedfactor, doublet_idx, doublet_src, bounds,
                 continuum_patches=None, prior=None):

        self.log_obs_bin_centers = np.log(obs_bin_centers)
        self.y = (obs_fluxes * obs_weights).astype(np.float64)
        self.yy = self.y @ self.y
        self.obs_weights = obs_weights
        self.redshift = redshift
        self.line_wavelengths = line_wavelengths
        self.resolution_matrices = resolution_matrices
        self.camerapix = camerapix

        nline = len(line_wavelengths)
        self.nline = nline
        self.isfree = isfree
        self.bounds = bounds

        # Linear parameters: map the coefficients to line amplitudes.
        ratios = {src: idx for idx, src in zip(doublet_idx, doublet_src)
                  if isfree[idx] and isfree[src]}
        columns, lo, hi = [], [], []
        self.amps, self.doublets = [], [] # (parameter, column), (ratio, source, column)
        for iamp in np.where(isfree[:nline])[0]:
            if iamp in ratios.values():
                continue
            col = np.zeros(nline)
            col[iamp] = 1.
            tied = np.where(tiedtoparam[:nline] == iamp)[0]
            col[tied] = tiedfactor[tied]
            if iamp in ratios:
                iratio = ratios[iamp]
                self.doublets.append((iratio, iamp, len(columns)))
                for ratio in bounds[iratio]:
                    col2 = col.copy()
                    col2[iratio] = ratio
                    columns.append(col2)
                    lo.append(bounds[iamp, 0])
                    hi.append(bounds[iamp, 1])
            else:
                self.amps.append((iamp, len(columns)))
                columns.append(col)
                lo.append(bounds[iamp, 0])
                hi.append(bounds[iamp, 1])
        self.ncoeff = len(columns)
        self.L = np.array(columns).T if self.ncoeff > 0 else np.zeros((nline, 0))

        # Nonlinear parameters: map the free kinematic parameters to all the
        # velocity shifts and widths.
        self.kin = nline + np.where(isfree[nline:])[0]
        self.nkin = len(self.kin)
        self.K = np.zeros((2*nline, self.nkin))
        for k, ikin in enumerate(self.kin):
            self.K[ikin-nline, k] = 1.
            tied = nline + np.where(tiedtoparam[nline:] == ikin)[0]
            self.K[tied-nline, k] = tiedfactor[tied]
        self.kin_lo, self.kin_hi = bounds[self.kin, 0], bounds[self.kin, 1]

        # Index of the (free) width of the line of each free kinematic
        # parameter; velocity shifts can be free when the width is tied.
        kinpos = {ikin: k for k, ikin in enumerate(self.kin)}
        self.kin_sigma = np.zeros(self.nkin, dtype=int)
        for k, ikin in enumerate(self.kin):
            isigma = 2*nline + ikin % nline
            if tiedtoparam[isigma] != -1:
                isigma = tiedtoparam[isigma]
            self.kin_sigma[k] = kinpos[isigma]
        self.maxstep_frac = np.where(self.kin < 2*nline, self.MAXSTEP_VSHIFT, self.MAXSTEP_SIGMA)

        if prior is not None:
            self.prior_mean, self.prior_ivar = prior[0][self.kin], prior[1][self.kin]**-2.
        else:
            self.prior_mean, self.prior_ivar = np.zeros(self.nkin), np.zeros(self.nkin)

        # only compute the profiles of lines which are part of the model
        self.live = np.any(self.L != 0., axis=1).astype(np.float64)

        # Continuum patches (independent of the kinematics).
        if continuum_patches is not None:
            self.J_P = patch_jacobian(obs_bin_centers, obs_weights,
                                      continuum_patches['endpts'].value,
                                      continuum_patches['pivotwave'].value)
            self.npatch = self.J_P[0].shape[0]
            self.G_P = np.zeros((self.npatch, self.npatch))
            self.b_P = np.zeros(self.npatch)
            _add_gram(*self.J_P, self.y, 0, self.G_P, self.b_P)
            for key in ('slope_bounds', 'intercept_bounds'):
                lo += list(continuum_patches[key].value[:, 0])
                hi += list(continuum_patches[key].value[:, 1])
        else:
            self.npatch = 0

        # Map the linear parameters to the columns of the normal equations.
        self.M = np.zeros((3*nline + self.npatch, self.ncoeff + self.npatch))
        self.M[:nline, :self.ncoeff] = self.L
        self.M[3*nline:, self.ncoeff:] = np.eye(self.npatch)

        self.lo, self.hi = np.array(lo, dtype=np.float64), np.array(hi, dtype=np.float64)
        self.nfev = 0


    def _normal_equations(self, kin):
        """Normal equations of the unit-amplitude profiles and their derivatives."""
        nl, ncol = self.nline, 3*self.nline + self.npatch
        G, b = np.zeros((ncol, ncol)), np.zeros(ncol)
        nlc = 3 * nl

        parameters = np.hstack((self.live, self.K @ kin))
        for icam, (s, e) in enumerate(self.camerapix):
            res = self.resolution_matrices[icam]
            jac = emline_model_jacobian(parameters, self.log_obs_bin_centers[s:e],
                                        self.redshift, self.line_wavelengths,
                                        SIGMA0_ANGSTROM, res.ndiag)
            endpts, vals = mulWMJ(self.obs_weights[s:e], res.rowdata(), jac)
            _add_gram(endpts, vals, self.y, s, G[:nlc, :nlc], b[:nlc])
            if self.npatch > 0:
                _cross_gram(endpts, vals, *self.J_P, s, G[:nlc, nlc:])

        if self.npatch > 0:
            G[nlc:, :nlc] = G[:nlc, nlc:].T
            G[nlc:, nlc:] = self.G_P
            b[nlc:] = self.b_P

        self.nfev += 1
        return G, b


    def _solve_linear(self, G, b, x0):
        """Solve for the linear parameters at fixed kinematics.

        Returns the solution, the corresponding chi2, and the bounds, which
        differ from the input bounds if a doublet with signed amplitudes is at
        one of the limits of its ratio.

        """
        H = _project(G, self.M)
        g = -(self.M.T @ b)

        def solve(lo, hi, x0):
            x = bounded_quadratic(H, g, lo, hi, x0)
            return x, x @ H @ x + 2. * (g @ x)

        lo, hi = self.lo, self.hi
        x, cost = solve(lo, hi, x0)

        # The two coefficients of a doublet must have the same sign; otherwise,
        # the ratio is at one of its limits (only relevant when the amplitudes
        # are allowed to be negative).
        for _, _, icol in self.doublets:
            if x[icol] * x[icol+1] < 0.:
                best = None
                for izero in (icol, icol+1):
                    lo1, hi1 = lo.copy(), hi.copy()
                    lo1[izero] = hi1[izero] = 0.
                    x1, cost1 = solve(lo1, hi1, x)
                    if best is None or cost1 < best[1]:
                        best = (x1, cost1, lo1, hi1)
                x, cost, lo, hi = best

        return x, self.yy + cost, lo, hi


    def _step(self, G, b, x, lo, hi, kin, lam):
        """Bounded, damped Gauss-Newton step in all the parameters; returns the
        new kinematic parameters."""
        nl, nlin = self.nline, self.ncoeff + self.npatch
        amps = self.L @ x[:self.ncoeff]

        M = np.zeros((3*nl + self.npatch, nlin + self.nkin))
        M[:, :nlin] = self.M
        M[nl:3*nl, nlin:] = np.hstack((amps, amps))[:, np.newaxis] * self.K

        model = np.hstack((amps, np.zeros(2*nl), x[self.ncoeff:]))
        H = _project(G, M)
        g = M.T @ (G @ model - b)

        diag = np.arange(nlin, nlin + self.nkin)
        H[diag, diag] += self.prior_ivar
        g[diag] += self.prior_ivar * (kin - self.prior_mean)
        H[diag, diag] *= (1. + lam)

        # The profiles are only approximately linear in the kinematics for
        # changes which are small compared to the line width.
        maxstep = self.maxstep_frac * np.maximum(kin[self.kin_sigma], self.MINWIDTH)
        step = bounded_quadratic(H, g, np.hstack((lo - x, np.maximum(self.kin_lo - kin, -maxstep))),
                                 np.hstack((hi - x, np.minimum(self.kin_hi - kin, maxstep))),
                                 np.zeros(nlin + self.nkin))
        return np.clip(kin + step[nlin:], self.kin_lo, self.kin_hi)


    def _penalty(self, kin):
        """Contribution of the prior to chi2."""
        return np.sum(self.prior_ivar * (kin - self.prior_mean)**2)


    def solve(self, initials, ftol=1e-6, xtol=1e-4, max_nfev=200):
        """Minimize chi2.

        Parameters
        ----------
        initials : :class:`numpy.ndarray`
            Initial line parameters; only the kinematic parameters are used.
        ftol : float, optional
            Stop when chi2 improves by less than this fraction.
        xtol : float, optional
            Stop when every kinematic parameter changes by less than this
            many km/s.
        max_nfev : int, optional
            Maximum number of model evaluations.

        Returns
        -------
        parameters : :class:`numpy.ndarray`
            Best-fitting values of the ``3*nlines`` line parameters (zero for
            fixed and tied parameters).
        patches : :class:`numpy.ndarray`
            Best-fitting slopes and intercepts of the continuum patches.
        converged : bool
            ``False`` if ``max_nfev`` was reached.

        """
        kin = np.clip(initials[self.kin], self.kin_lo, self.kin_hi)
        G, b = self._normal_equations(kin)
        x, chi2, lo, hi = self._solve_linear(G, b, np.zeros(len(self.lo)))
        chi2 += self._penalty(kin)

        lam, converged = 1e-3, self.nkin == 0
        while not converged and self.nfev < max_nfev:
            newkin = self._step(G, b, x, lo, hi, kin, lam)
            if np.max(np.abs(newkin - kin)) < xtol:
                converged = True
                break
            newG, newb = self._normal_equations(newkin)
            newx, newchi2, newlo, newhi = self._solve_linear(newG, newb, x)
            newchi2 += self._penalty(newkin)
            if newchi2 < chi2:
                converged = (chi2 - newchi2) < ftol * chi2
                kin, G, b, x, chi2, lo, hi = newkin, newG, newb, newx, newchi2, newlo, newhi
                lam = max(0.1 * lam, 1e-9)
            else:
                lam = max(10. * lam, 1e-3)
                if lam > 1e10:
                    converged = True

        self.chi2 = chi2 - self._penalty(kin)

        parameters = np.zeros(3 * self.nline)
        for iamp, icol in self.amps:
            parameters[iamp] = x[icol]
        for iratio, iamp, icol in self.doublets:
            amp = x[icol] + x[icol+1]
            parameters[iamp] = amp
            if amp != 0.:
                rmin, rmax = self.bounds[iratio]
                ratio = (rmin * x[icol] + rmax * x[icol+1]) / amp
                parameters[iratio] = min(max(ratio, rmin), rmax)
            else:
                parameters[iratio] = initials[iratio]
        parameters[self.kin] = kin

        return parameters, x[self.ncoeff:], converged
