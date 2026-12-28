"""
Unit tests for fastspecfit.vdisp.

"""
import numpy as np
import pytest
from types import SimpleNamespace

# See conftest.py for the `templates` fixture.


@pytest.fixture(scope='module')
def tools(templates):
    """Minimal stand-in for ContinuumTools at zero redshift."""
    from fastspecfit.templates import Templates, VDISP_BOUNDS, TAUV_BOUNDS, DUST_SLOPE

    T = Templates(template_file=templates)
    wave = np.arange(3800., 6000., 1.)

    def continuum_to_spectroscopy_batch(phi):
        return np.array([np.interp(wave, T.wave, row) for row in phi])

    norm = np.median(T.flux_nolines[:, (T.wave > 5000.) & (T.wave < 5500.)])
    return SimpleNamespace(
        templates=T, zfactors=np.full(len(T.wave), 1. / norm), nspec=len(wave),
        vdisp_bounds=VDISP_BOUNDS, tauv_bounds=TAUV_BOUNDS, dust_slope=DUST_SLOPE,
        continuum_to_spectroscopy_batch=continuum_to_spectroscopy_batch)


def _simulate(tools, vdisp, tauv, snr=30., noise=True, seed=1):
    """Old stellar population with a little recent star formation."""
    T = tools.templates
    coeff = np.zeros(T.ntemplates)
    coeff[-1], coeff[1] = 1., 0.02
    flux = T.convolve_vdisp(coeff @ T.flux_nolines, vdisp) * np.exp(-tauv * T.dust_klambda) * tools.zfactors
    flux = tools.continuum_to_spectroscopy_batch(flux[np.newaxis, :])[0]
    sigma = np.median(flux) / snr
    if noise:
        flux = flux + np.random.default_rng(seed).normal(scale=sigma, size=len(flux))
    istd = np.full(len(flux), 1. / sigma)
    istd[500:550] = 0. # masked pixels
    flux[500:550] = 1e3
    return flux, istd


@pytest.mark.parametrize('vdisp, tauv', [(60., 0.), (180., 0.4), (420., 1.5)])
def test_recovers_truth(tools, vdisp, tauv):
    from fastspecfit.vdisp import VdispSolver
    flux, istd = _simulate(tools, vdisp, tauv, noise=False)
    solver = VdispSolver(tools, tools.templates.flux_nolines, istd)
    tauv_fit, vdisp_fit, coeff = solver.solve(flux)
    assert np.isclose(vdisp_fit, vdisp, rtol=2e-3)
    assert np.isclose(tauv_fit, tauv, atol=2e-3)
    assert np.all(coeff >= 0.)


@pytest.mark.parametrize('seed', range(3))
def test_reaches_minimum(tools, seed):
    """chi2 with the exact model is as good as from a direct minimization."""
    from scipy.optimize import minimize
    from fastspecfit.vdisp import VdispSolver

    truth = (180., 0.4)
    flux, istd = _simulate(tools, *truth, seed=seed)
    solver = VdispSolver(tools, tools.templates.flux_nolines, istd)
    tauv, vdisp, coeff = solver.solve(flux)
    coeff_exact, contmodel, chi2 = solver.model(flux, tauv, vdisp)

    assert contmodel.shape == tools.templates.wave.shape
    assert np.allclose(coeff, coeff_exact, atol=1e-3 * np.max(coeff_exact))
    model = tools.continuum_to_spectroscopy_batch(contmodel[np.newaxis, :])[0]
    assert np.isclose(chi2, np.sum(((flux - model) * istd)**2))

    best = minimize(lambda x: solver.model(flux, x[1], 100. * x[0])[2],
                    [truth[0] / 100., truth[1]], method='Nelder-Mead',
                    bounds=[(0.5, 5.), (0., 2.)], options={'fatol': 1e-4, 'xatol': 1e-4})
    assert chi2 < best.fun + 1e-3


def test_monte_carlo(tools):
    """Many realizations share one solver and scatter around the truth."""
    from fastspecfit.vdisp import VdispSolver
    flux, istd = _simulate(tools, 180., 0.4, noise=False)
    solver = VdispSolver(tools, tools.templates.flux_nolines, istd)
    vdisp = [solver.solve(_simulate(tools, 180., 0.4, seed=seed)[0])[1] for seed in range(50)]
    sigma = np.std(vdisp)
    assert 0.5 < sigma < 20.
    assert abs(np.mean(vdisp) - 180.) < 4. * sigma / np.sqrt(len(vdisp))


def test_fixed_tauv(tools):
    """Equal tauv_bounds fix tau(V)."""
    from fastspecfit.vdisp import VdispSolver
    flux, istd = _simulate(tools, 180., 0.4, noise=False)
    solver = VdispSolver(tools, tools.templates.flux_nolines, istd, tauv_bounds=(0.4, 0.4))
    tauv, vdisp, _ = solver.solve(flux)
    assert tauv == 0.4
    assert np.isclose(vdisp, 180., rtol=2e-3)


@pytest.mark.parametrize('tauv, dust_slope', [(0.8, -1.1), (-0.05, -0.7)])
def test_free_dust_slope(tools, tauv, dust_slope):
    """The slope of the attenuation curve is nominal if there is no attenuation,
    e.g., if the spectrum is bluer than the templates because of noise."""
    from fastspecfit.components import StellarContinuum
    from fastspecfit.continuum import ContinuumSolver
    from fastspecfit.templates import DUST_SLOPE_BOUNDS

    T = tools.templates
    component = StellarContinuum(T.flux_nolines, T.wave, T.dust_klambda, tools.zfactors)
    coeff = np.zeros(T.ntemplates)
    coeff[-1], coeff[1] = 1., 0.02
    flux = tools.continuum_to_spectroscopy_batch(component.model(coeff, tauv, dust_slope)[np.newaxis, :])[0]

    solver = ContinuumSolver(tools, component, specistd=np.full(len(flux), 1e3 / np.median(flux)),
                             dust_slope_bounds=DUST_SLOPE_BOUNDS)
    tauv_fit, dust_slope_fit, _, _, _ = solver.solve(specflux=flux)
    assert np.isclose(tauv_fit, max(tauv, 0.), atol=0.01)
    assert np.isclose(dust_slope_fit, dust_slope, atol=0.02)


def test_zero_spectrum(tools):
    """A spectrum with no (or negative) flux has no stellar continuum."""
    from fastspecfit.vdisp import VdispSolver
    flux, istd = _simulate(tools, 180., 0.4, noise=False)
    solver = VdispSolver(tools, tools.templates.flux_nolines, istd)
    for spec in (np.zeros_like(flux), -flux):
        tauv, vdisp, coeff = solver.solve(spec)
        assert np.all(coeff == 0.)
        assert tools.vdisp_bounds[0] <= vdisp <= tools.vdisp_bounds[1]
