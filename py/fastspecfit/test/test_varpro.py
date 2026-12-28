"""
fastspecfit.test.test_varpro
============================

Tests of the general continuum solver.

"""
import numpy as np


def test_power_law():
    """Fit the index of a power law added to templates which do not change,
    without and with a prior."""
    from fastspecfit.varpro import Parameter, VarProSolver

    x = np.linspace(0.4, 1., 500)
    istd = 100.
    stars = np.array([1. + 0.5 * np.sin(20. * x), x**2 * (1. + 0.3 * np.cos(35. * x))])

    def design(index):
        return istd * np.vstack((stars, x**index))

    truth, coeff = -1.5, np.array([0.7, 0., 0.4])
    data = coeff @ design(truth)
    (index,), fit, chi2 = VarProSolver(design, [Parameter((-3., 1.), 12)]).solve(data)
    assert np.isclose(index, truth, atol=1e-3)
    assert np.allclose(fit, coeff, atol=1e-3)
    assert chi2 < 1e-2

    # a very narrow prior determines the index
    prior = Parameter((-3., 1.), 12, prior=(-1., 1e-5))
    (index,), _, chi2 = VarProSolver(design, [prior]).solve(data)
    assert np.isclose(index, -1., atol=1e-3)
    assert chi2 > 1.


def test_perfect_fit():
    """If a range of values fits the data perfectly, return the middle of it."""
    from fastspecfit.varpro import Parameter, VarProSolver

    # the ratio of the two points is between those of the two templates if t < 1
    solver = VarProSolver(lambda t: 100. * np.array([[1., t], [1., 3.]]), [Parameter((0., 2.), 4)])
    (t,), coeff, chi2 = solver.solve(np.array([100., 100.]))
    assert np.isclose(t, 0.5, atol=0.01)
    assert np.isclose(np.sum(coeff), 1., atol=1e-3)
    assert chi2 < 1e-3
