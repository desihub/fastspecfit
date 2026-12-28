"""
Unit tests for fastspecfit.emline_fit.solver.

"""
import numpy as np
import pytest

from astropy.table import Table

REDSHIFT = 0.1
NLINE = 4
LINEWAVES = np.array([5008.24, 4960.295, 3729.874, 3727.092])
# parameters: 4 amplitudes, 4 velocity shifts, 4 widths; line 1 is tied to line
# 0 with a fixed ratio, and "amplitude" 3 is the ratio of lines 3 and 2
DOUBLET_IDX, DOUBLET_SRC = np.array([3]), np.array([2])
TIEDTO = np.array([-1, 0, -1, -1,  -1, 4, 4, 4,  -1, 8, 8, 8])
FACTOR = np.array([0., 0.34, 0., 0.,  0., 1., 1., 1.,  0., 1., 1., 1.])
FREE = TIEDTO == -1


def _bounds(maxamp=100., allow_negative=False):
    lo = -maxamp if allow_negative else 0.
    return np.array([(lo, maxamp)]*3 + [(0., 2.)] + [(-500., 500.)]*4 + [(1., 750.)]*4)


def _initials(vshift=0., sigma=150.):
    return np.hstack((np.ones(NLINE), np.full(NLINE, vshift), np.full(NLINE, sigma)))


@pytest.fixture(scope='module')
def problem():
    """Return a function which simulates a two-camera spectrum and its solver."""
    from fastspecfit.resolution import Resolution
    from fastspecfit.emline_fit import EMLine_Objective, EMLine_ParamsMapping, EMLine_Solver

    waves = [np.arange(3900., 4500., 0.8), np.arange(5300., 5700., 0.8)]
    camerapix = np.array([[0, len(waves[0])], [len(waves[0]), sum(map(len, waves))]])
    wave = np.hstack(waves)
    profile = np.exp(-0.5 * (np.arange(-5, 6) / 1.1)**2)
    profile /= profile.sum()
    res = tuple(Resolution(np.repeat(profile[:, np.newaxis], len(w), axis=1)) for w in waves)
    mapping = EMLine_ParamsMapping(3*NLINE, FREE, TIEDTO, FACTOR, DOUBLET_IDX, DOUBLET_SRC)

    def _problem(truth, noise=0., seed=1, allow_negative=False, prior=None, patches=None):
        weights = np.full(len(wave), 1. / max(noise, 1e-2))
        args = (LINEWAVES, res, camerapix)
        objective = EMLine_Objective(wave, np.zeros(len(wave)), weights, REDSHIFT, *args,
                                     mapping, continuum_patches=patches)
        flux = objective.objective(truth) / weights
        flux += noise * np.random.default_rng(seed).normal(size=len(wave))
        objective.obs_fluxes = flux
        solver = EMLine_Solver(wave, flux, weights, REDSHIFT, *args, FREE, TIEDTO, FACTOR,
                               DOUBLET_IDX, DOUBLET_SRC, _bounds(allow_negative=allow_negative),
                               continuum_patches=patches, prior=prior)
        return solver, objective

    return _problem


@pytest.mark.parametrize('seed', range(20))
def test_bounded_quadratic(seed):
    """Matches scipy for random problems, including nearly degenerate ones."""
    from scipy.optimize import lsq_linear
    from fastspecfit.emline_fit.solver import bounded_quadratic

    rng = np.random.default_rng(seed)
    A = rng.normal(size=(40, 8)) * 10.**rng.uniform(-3, 3, 8)
    A[:, 1] = A[:, 0] * (1. + 1e-2 * rng.normal(size=40))
    y = rng.normal(size=40)
    scale = 1. / np.linalg.norm(A, axis=0)
    lo, hi = -0.1 * scale, 0.5 * scale

    x = bounded_quadratic(A.T @ A, -(A.T @ y), lo, hi, np.zeros(8))
    assert np.all((x >= lo) & (x <= hi))
    best = lsq_linear(A * scale, y, bounds=(lo / scale, hi / scale), method='bvls', tol=1e-14)
    assert np.sum((A @ x - y)**2) <= 2. * best.cost * (1. + 1e-8)


def test_bounded_quadratic_no_data():
    """Variables with no curvature stay at their starting value."""
    from fastspecfit.emline_fit.solver import bounded_quadratic
    x = bounded_quadratic(np.diag([1., 0.]), np.array([-2., 0.]), np.zeros(2),
                          np.full(2, 10.), np.zeros(2))
    assert np.allclose(x, [2., 0.])


@pytest.mark.parametrize('truth, allow_negative', [
    ([10., 4., 0.7, 60., 90.], False),
    ([10., 4., 2.0, -120., 200.], False), # ratio at its upper bound
    ([10., -4., 0.7, 60., 90.], True),    # doublet in absorption
])
def test_recovers_truth(problem, truth, allow_negative):
    solver, _ = problem(np.array(truth), allow_negative=allow_negative)
    params, _, converged = solver.solve(_initials(), ftol=1e-12, xtol=1e-8)
    assert converged
    assert np.allclose(params[FREE], truth, rtol=1e-4)
    assert np.all(params[~FREE] == 0.)


@pytest.mark.parametrize('allow_negative', [False, True])
@pytest.mark.parametrize('seed', range(5))
def test_chi2(problem, seed, allow_negative):
    """chi2 agrees with the objective function and is no worse than least_squares."""
    from scipy.optimize import least_squares

    solver, objective = problem(np.array([3., 1., 1., 50., 100.]), noise=0.5,
                                seed=seed, allow_negative=allow_negative)
    params, _, _ = solver.solve(_initials())
    bounds = _bounds(allow_negative=allow_negative)[FREE]
    assert np.all((params[FREE] >= bounds[:, 0]) & (params[FREE] <= bounds[:, 1]))
    chi2 = np.sum(objective.objective(params[FREE])**2)
    assert np.isclose(solver.chi2, chi2)

    fit = least_squares(objective.objective, _initials()[FREE], bounds=bounds.T, x_scale=[1., 1., 1., 50., 50.])
    assert chi2 < 2. * fit.cost + 0.1


def test_undetected_line_is_unbiased(problem):
    """Only signed amplitudes average to zero for lines which are not there."""
    truth = np.array([20., 0., 1., 50., 100.]) # strong line 0 sets the kinematics
    mean, err = {}, {}
    for allow_negative in (False, True):
        amps = np.array([problem(truth, noise=0.5, seed=seed, allow_negative=allow_negative)[0]
                         .solve(_initials())[0][2] for seed in range(200)])
        mean[allow_negative], err[allow_negative] = np.mean(amps), np.std(amps) / np.sqrt(len(amps))
    assert abs(mean[True]) < 3. * err[True]
    assert mean[False] > 5. * err[False]


def test_continuum_patches(problem):
    patches = Table({'endpts': [[100, 400], [800, 1200]], 'pivotwave': [4100., 5500.],
                     'slope_bounds': [[-1e2, 1e2]]*2, 'intercept_bounds': [[-1e5, 1e5]]*2})
    truth = np.array([10., 4., 0.7, 60., 90., 0.01, -0.02, 3., -2.])
    solver, objective = problem(truth, patches=patches)
    params, patchparams, _ = solver.solve(_initials(), ftol=1e-12, xtol=1e-8)
    assert np.allclose(np.hstack((params[FREE], patchparams)), truth, rtol=1e-4)
    assert np.sum(objective.objective(np.hstack((params[FREE], patchparams)))**2) < 1e-6


def test_prior(problem):
    """The prior controls the kinematics of undetected lines but not of strong ones."""
    prior = (_initials(), np.hstack((np.full(NLINE, np.inf), np.full(2*NLINE, 100.))))

    faint = np.array([0., 0., 1., 0., 150.])
    shifts, widths = [], []
    for seed in range(20):
        fits = [problem(faint, noise=1., seed=seed, prior=p)[0].solve(_initials())[0]
                for p in (None, prior)]
        shifts.append([abs(fit[4]) for fit in fits])
        widths.append([abs(fit[8] - 150.) for fit in fits])
    for change in (np.median(shifts, axis=0), np.median(widths, axis=0)):
        assert change[1] < 0.5 * change[0]
        assert change[1] < 100.

    strong = np.array([100., 50., 1., 200., 90.])
    solver, _ = problem(strong, noise=1., prior=prior)
    params, _, _ = solver.solve(_initials())
    assert np.allclose(params[[4, 8]], strong[3:], atol=3.)
