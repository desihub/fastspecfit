"""
fastspecfit.test.test_util
===========================

"""
import os
import numpy as np
import pytest

@pytest.fixture
def data():
    filtername = 'decam2014-g'
    ebv = np.array([0.07, 0.458])
    yield {'filtername': filtername, 'ebv': ebv}


@pytest.fixture
def expected():
    mwdust = np.array([0.81295031, 0.25796548])
    yield {'mwdust': mwdust}


def test_ZWarningMask():
    from fastspecfit.util import ZWarningMask
    assert(ZWarningMask.NODATA == 2**9)
    assert(len(ZWarningMask.flags()) == 12)


def test_mwdust(data, expected):
    from fastspecfit.util import mwdust_transmission
    mwdust = mwdust_transmission(data['ebv'], data['filtername'])
    assert(np.allclose(mwdust, expected['mwdust']))


def test_var_tofrom_ivar():
    from fastspecfit.util import var2ivar, ivar2var

    assert(var2ivar(10.) == 0.1)
    assert(var2ivar(10., sigma=True) == 0.01)
    assert(var2ivar(0.) == 0.)
    assert(var2ivar(0., sigma=True) == 0.)

    vals = np.array([0., 10., 0., 3., 100.])
    vals2 = np.array([0., 1e-9, 0.1])

    var, mask = ivar2var(vals)
    assert(mask[0] == False & mask[2] == False)

    var, mask = ivar2var(vals, sigma=True)
    assert(var[4] == 0.1)

    with pytest.raises(ValueError):
        ivar2var(np.array([0.]))

    var, mask = ivar2var(np.array([0.]), allmasked_ok=True)
    assert(mask[0] == False)

    var, mask = ivar2var(vals2)
    assert(np.all(var[[0, 1]] == 0.))


def test_minima():
    from fastspecfit.util import find_minima, minfit
    xx = np.arange(-7, 8, 0.5)
    x0 = 1.6
    yy = 2 * (xx-x0)**2

    imin = find_minima(yy)
    a, b, c, warn = minfit(xx, yy)
    assert(xx[imin] == 1.5)
    assert(np.isclose(a, x0))


def test_stats():
    from fastspecfit.util import sigmaclip, quantile, median
    xx = np.arange(35)
    xgood, mask = sigmaclip(xx)
    assert(np.all(mask))

    # Smooth functions with a flat minimum, which are clipped until the remaining
    # values only differ by round-off; do not clip all of them.
    xx1 = np.linspace(-1., 1., 235)
    for x0, power, offset in ((0.19, 3, 1.29), (0.22, 3, 2.5), (-0.06, 4, 1.91)):
        xgood, _ = sigmaclip(offset + 0.1 * np.abs(xx1 - x0)**power, 2., 2.)
        assert(len(xgood) > 1)

    q1, q2 = quantile(xx, np.asarray([0.1, 0.9]))
    assert(np.isclose(q1, 3.4) & np.isclose(q2, 30.6))

    with pytest.raises(ValueError):
        quantile(xx, np.asarray([10., 90.]))

    assert(np.isclose(median(xx), 17.))


# ── MPPool ────────────────────────────────────────────────────────────────────

# These functions must be at the module level so they can be pickled.
_offset = 0

def _pool_init(offset, fail=False):
    global _offset
    if fail:
        raise ValueError('failed initialization')
    _offset = offset


def _pool_task(x, crash=False):
    if crash:
        os.abort() # simulate a segmentation fault
    return x + _offset


def _pool_callbacks(x):
    """Create ctypes callbacks which return `x`, wait for the other workers to
    do the same, then call them."""
    import time, ctypes
    callbacks = [ctypes.CFUNCTYPE(ctypes.c_int)(lambda: x) for _ in range(20)]
    time.sleep(1.)
    return [callback() for callback in callbacks]


@pytest.mark.parametrize('nworkers', [1, 2])
def test_mppool(nworkers):
    from fastspecfit.util import MPPool
    if nworkers == 1:
        _pool_init(0) # no initializer is called without a pool
    pool = MPPool(nworkers, initializer=_pool_init, init_argdict={'offset': 10})
    offset = 0 if nworkers == 1 else 10
    out = list(pool.starmap(_pool_task, [{'x': x} for x in range(20)]))
    pool.close()
    assert out == [x + offset for x in range(20)]


def test_mppool_dead_worker():
    """A dead worker raises an exception (not a hang), and the pool recovers."""
    from concurrent.futures.process import BrokenProcessPool
    from fastspecfit.util import MPPool
    pool = MPPool(2, initializer=_pool_init, init_argdict={'offset': 10})
    with pytest.raises(BrokenProcessPool):
        pool.starmap(_pool_task, [{'x': x, 'crash': x == 3} for x in range(6)])
    assert pool.starmap(_pool_task, [{'x': 1}, {'x': 2}]) == [11, 12]
    pool.close()


def test_mppool_failed_initializer():
    from concurrent.futures.process import BrokenProcessPool
    from fastspecfit.util import MPPool
    pool = MPPool(2, initializer=_pool_init, init_argdict={'offset': 0, 'fail': True})
    with pytest.raises(BrokenProcessPool):
        pool.starmap(_pool_task, [{'x': 1}, {'x': 2}])
    pool.close()


def test_mppool_ctypes_callbacks():
    """Workers must not share (and so corrupt) the memory used for callbacks."""
    from fastspecfit.util import MPPool
    pool = MPPool(3)
    out = pool.starmap(_pool_callbacks, [{'x': x} for x in range(3)])
    pool.close()
    assert out == [[x] * 20 for x in range(3)]


def test_percentile_sigma():
    """Matches the standard deviation of a Gaussian but ignores a few outliers."""
    from fastspecfit.util import percentile_sigma
    values = np.random.default_rng(1).normal(loc=200., scale=20., size=10000)
    sigma = percentile_sigma(values)
    assert np.isclose(sigma, 20., rtol=0.03)
    values[:100] = 500.
    assert np.isclose(percentile_sigma(values), sigma, rtol=0.03)
    assert np.std(values) > 1.5 * sigma
    assert percentile_sigma([150.]) == 0. # one realization


def test_percentile_sigma_bounds():
    """Use the standard deviation if many values are at a bound."""
    from fastspecfit.util import percentile_sigma, monte_ivar
    values = np.random.default_rng(1).normal(size=1000)
    for frac in (0.3, 0.8, 0.9):
        bound = np.quantile(values, frac)
        for clipped in (np.maximum(values, bound), np.minimum(values, -bound)):
            assert np.isclose(percentile_sigma(clipped), np.std(clipped))
            assert np.isclose(monte_ivar(clipped), 1. / np.var(clipped))
            # even if the values at the bound differ by roundoff
            roundoff = clipped * (1. + 1e-15 * np.arange(-500, 500))
            assert np.isclose(percentile_sigma(roundoff), np.std(clipped))

    # identical values have no uncertainty, even with roundoff in the variance
    values = np.full(50, 0.3)
    assert percentile_sigma(values) == 0.
    assert monte_ivar(values) == 0.


def test_monte_ivar():
    """Non-finite values are ignored and two-dimensional input is by column."""
    from fastspecfit.util import percentile_sigma, monte_ivar
    values = np.random.default_rng(1).normal(scale=[1., 10., 0.], size=(100, 3))
    ivar = monte_ivar(values)
    assert ivar.shape == (3, )
    assert ivar[2] == 0.
    for icol in range(3):
        assert np.isclose(ivar[icol], monte_ivar(values[:, icol]))
    assert np.isclose(ivar[0], 1. / percentile_sigma(values[:, 0])**2)

    bad = np.hstack((values[:, 0], np.nan, np.inf, -np.inf))
    assert np.isclose(monte_ivar(bad), ivar[0])
    assert monte_ivar([np.nan, np.nan]) == 0.


def test_monte_ivar_min_sigma():
    """Small uncertainties, including zero, are replaced by the minimum."""
    from fastspecfit.util import monte_ivar
    values = np.random.default_rng(1).normal(scale=[1., 1e-3, 0.], size=(100, 3))
    for use_std in (False, True):
        ivar = monte_ivar(values, min_sigma=0.01, use_std=use_std)
        assert ivar[0] == monte_ivar(values[:, 0], use_std=use_std) # no change
        assert np.allclose(ivar[1:], 1e4)

    # no uncertainty without at least two realizations
    for bad in ([], [1.], [1., np.nan], [np.nan, np.inf]):
        assert monte_ivar(bad, min_sigma=0.01) == 0.


def test_monte_ivar_std():
    """The standard deviation includes the outliers."""
    from fastspecfit.util import monte_ivar
    values = np.random.default_rng(1).normal(size=1000)
    values[:50] = 20.
    assert np.isclose(monte_ivar(values, use_std=True), 1. / np.var(values))
    assert monte_ivar(values) > 5. * monte_ivar(values, use_std=True)


@pytest.mark.parametrize('use_std', [False, True])
def test_monte_ivar_roundoff(use_std):
    """Scatter from roundoff is not an uncertainty, but a small one is."""
    from fastspecfit.util import monte_ivar
    values = 0.015 * (1. + 2e-16 * np.arange(50))
    assert np.ptp(values) > 0.
    assert monte_ivar(values, use_std=use_std) == 0.
    values = 0.015 * (1. + 1e-6 * np.arange(50))
    assert monte_ivar(values, use_std=use_std) > 0.


def test_reduced_chi2():
    from astropy.table import Table
    from fastspecfit.util import reduced_chi2
    new = Table({'CHI2': [30.], 'CHI2_LINE': [20.], 'NDATA_LINE': [15], 'NFREE_LINE': [5],
                 'CHI2_CONT': [40.], 'NDATA_CONT': [14], 'NFREE_CONT': [4],
                 'CHI2_PHOT': [9.], 'NDATA_PHOT': [3]})[0]
    assert reduced_chi2(new) == 2.
    assert reduced_chi2(new, 'LINE') == 2.
    assert reduced_chi2(new, 'CONT') == 4.
    assert reduced_chi2(new, 'PHOT') == 3. # fewer bands than free parameters

    # catalogs before version 4.0.0
    old = Table({'RCHI2': [1.5], 'RCHI2_PHOT': [2.5]})[0]
    assert reduced_chi2(old) == 1.5
    assert reduced_chi2(old, 'PHOT') == 2.5

    nofit = Table({'CHI2_PHOT': [0.], 'NDATA_PHOT': [0], 'NFREE_CONT': [0]})[0]
    assert reduced_chi2(nofit, 'PHOT') == 0.


@pytest.mark.parametrize('dtype', ['f4', 'f8', '>f4'])
@pytest.mark.parametrize('nbits', [8, 13, 16])
def test_round_mantissa(dtype, nbits):
    """The error is bounded, the low bits are zero, and rounding is stable."""
    from fastspecfit.util import round_mantissa

    rng = np.random.default_rng(1)
    values = (rng.normal(size=1000) * 10.**rng.uniform(-20., 20., 1000)).astype(dtype)
    original = values.copy()
    rounded = round_mantissa(values, nbits)

    assert np.array_equal(values, original) # not modified
    assert rounded.dtype == values.dtype
    assert np.any(rounded != values)
    assert np.all(np.abs(rounded - values) <= 2.**-(nbits+1) * np.abs(values))
    assert np.array_equal(round_mantissa(rounded, nbits), rounded)
    # an exact multiple of the last bit which is kept
    mantissa = np.frexp(rounded.astype('f8'))[0] * 2.**(nbits+1)
    assert np.array_equal(mantissa, np.rint(mantissa))


def test_round_mantissa_special():
    """Special values, other types, and enough bits are not changed."""
    from fastspecfit.util import round_mantissa

    big = np.finfo('f4').max
    values = np.array([0., -0., 1., -2., np.inf, -np.inf, np.nan, big, -big], dtype='f4')
    rounded = round_mantissa(values, 13)
    assert np.array_equal(rounded, values, equal_nan=True)
    assert np.array_equal(np.signbit(rounded), np.signbit(values))

    # a NaN with every bit set must not wrap around
    nan = np.array([0xffffffff], dtype='u4').view('f4')
    assert np.isnan(round_mantissa(nan, 13))

    values = np.array([np.pi, np.e], dtype='f4')
    assert np.array_equal(round_mantissa(values, None), values)
    assert np.array_equal(round_mantissa(values, 23), values)
    assert np.array_equal(round_mantissa(np.array([2**30 + 1]), 8), [2**30 + 1])
    assert round_mantissa(values.reshape(2, 1), 8).shape == (2, 1)


def test_read_table(tmp_path):
    """read_table gives the same result as fitsio.read."""
    import fitsio
    from fastspecfit.util import read_table

    data = np.zeros(20, dtype=[('ID', 'i8'), ('flux', 'f4', 3), ('NAME', 'U5'), ('Z', 'f8')])
    data['ID'] = np.arange(20)
    data['flux'] = np.arange(60).reshape(20, 3)
    data['NAME'] = [f'n{ii}' for ii in range(20)]
    data['Z'] = np.linspace(0., 1., 20)
    filename = str(tmp_path / 'table.fits')
    fitsio.write(filename, data[:2], extname='FIRST')
    fitsio.write(filename, data, extname='SECOND')

    rows = np.array([3, 4, 11])
    for ext, kwargs in ((None, {}), ('SECOND', {}), ('SECOND', {'rows': rows}),
                        # not in the same order or case as in the file
                        ('SECOND', {'columns': ['Z', 'FLUX', 'ID']}),
                        ('SECOND', {'columns': ('NAME', 'ID'), 'rows': rows})):
        expected = fitsio.read(filename, ext=ext, **kwargs)
        result = read_table(filename, ext, **kwargs)
        assert result.dtype == expected.dtype
        assert np.array_equal(result, expected)

    assert read_table(filename, 'SECOND', upper=True).dtype.names == ('ID', 'FLUX', 'NAME', 'Z')

    # rows do not have to be sorted
    assert list(read_table(filename, 'SECOND', rows=[7, 2, 7])['ID']) == [7, 2, 7]

    with pytest.raises(ValueError, match='NOTACOLUMN'):
        read_table(filename, 'SECOND', columns=['ID', 'NOTACOLUMN'])


def test_simpson():
    """Same as scipy for odd and even numbers of irregularly spaced points."""
    from scipy import integrate
    from fastspecfit.util import simpson
    rng = np.random.default_rng(1)
    for n in (2, 3, 4, 5, 100, 101):
        x, y = np.sort(rng.uniform(size=n)), rng.normal(size=n)
        assert np.isclose(simpson(y, x), integrate.simpson(y, x=x), rtol=1e-10)
