"""
fastspecfit.test.test_resolution
=================================
Unit tests for the DESI resolution matrix handling in resolution.py.
"""
import numpy as np
import pytest


# ── shared fixtures ───────────────────────────────────────────────────────────

@pytest.fixture(scope='module')
def diag_matrix():
    """Synthetic normalized Gaussian band matrix in DESI diagonal-storage format."""
    ndiag, npix = 11, 100
    w2 = ndiag // 2
    D = np.zeros((ndiag, npix))
    for i in range(ndiag):
        k = w2 - i
        D[i, :] = np.exp(-0.5 * k**2 / 2.0**2)
    D /= D.sum(axis=0, keepdims=True)
    return D


@pytest.fixture(scope='module')
def res(diag_matrix):
    from fastspecfit.resolution import Resolution
    return Resolution(diag_matrix)


# ── _mat_torows / _mat_tocolumns ──────────────────────────────────────────────

class TestDiagConversions:

    def test_torows_shape_preserved(self, diag_matrix):
        from fastspecfit.resolution import _mat_torows
        result = _mat_torows(diag_matrix)
        assert result.shape == diag_matrix.shape

    def test_tocolumns_shape_preserved(self, diag_matrix):
        from fastspecfit.resolution import _mat_tocolumns
        result = _mat_tocolumns(diag_matrix)
        assert result.shape == diag_matrix.shape

    def test_torows_involution(self, diag_matrix):
        """_mat_torows applied twice is the identity (it is its own inverse)."""
        from fastspecfit.resolution import _mat_torows
        assert np.allclose(_mat_torows(_mat_torows(diag_matrix)), diag_matrix)

    def test_tocolumns_roundtrip(self, diag_matrix):
        """_mat_tocolumns(_mat_torows(X)) recovers X exactly."""
        from fastspecfit.resolution import _mat_torows, _mat_tocolumns
        assert np.allclose(_mat_tocolumns(_mat_torows(diag_matrix)), diag_matrix)

    def test_torows_preserves_center_diagonal(self, diag_matrix):
        from fastspecfit.resolution import _mat_torows
        w2 = diag_matrix.shape[0] // 2
        result = _mat_torows(diag_matrix)
        assert np.allclose(result[w2, :], diag_matrix[w2, :])

    def test_tocolumns_preserves_center_diagonal(self, diag_matrix):
        from fastspecfit.resolution import _mat_tocolumns
        w2 = diag_matrix.shape[0] // 2
        result = _mat_tocolumns(diag_matrix)
        assert np.allclose(result[w2, :], diag_matrix[w2, :])


# ── deconvolve_resolution_matrix ──────────────────────────────────────────────

class TestDeconvolve:

    def test_output_shape(self, diag_matrix):
        from fastspecfit.resolution import deconvolve_resolution_matrix
        W = deconvolve_resolution_matrix(diag_matrix)
        assert W.shape == diag_matrix.shape

    def test_nonstandard_width_uses_fallback(self):
        """Width != 11 triggers the non-cached solve path."""
        from fastspecfit.resolution import deconvolve_resolution_matrix
        ndiag, npix = 7, 80
        w2 = ndiag // 2
        D = np.zeros((ndiag, npix))
        for i in range(ndiag):
            k = w2 - i
            D[i, :] = np.exp(-0.5 * k**2 / 2.0**2)
        D /= D.sum(axis=0, keepdims=True)
        W = deconvolve_resolution_matrix(D)
        assert W.shape == (ndiag, npix)


# ── Resolution class ──────────────────────────────────────────────────────────

class TestResolution:

    def test_shape(self, diag_matrix, res):
        npix = diag_matrix.shape[1]
        assert res.shape == (npix, npix)

    def test_ndiag(self, diag_matrix, res):
        assert res.ndiag == diag_matrix.shape[0]

    # ── dot (raw R) ───────────────────────────────────────────────────────────

    def test_dot_output_shape(self, res):
        npix = res.shape[0]
        v = np.ones(npix)
        assert res.dot(v).shape == (npix,)

    def test_dot_out_parameter(self, res):
        npix = res.shape[0]
        v   = np.ones(npix)
        out = np.empty(npix)
        result = res.dot(v, out=out)
        assert result is out
        assert np.allclose(result, res.dot(v))

    def test_dot_linearity(self, res):
        """dot(a * v) == a * dot(v)."""
        rng  = np.random.default_rng(42)
        v    = rng.standard_normal(res.shape[0])
        a    = 3.7
        assert np.allclose(res.dot(a * v), a * res.dot(v))

    def test_dot_additivity(self, res):
        """dot(v1 + v2) == dot(v1) + dot(v2)."""
        rng = np.random.default_rng(0)
        v1  = rng.standard_normal(res.shape[0])
        v2  = rng.standard_normal(res.shape[0])
        assert np.allclose(res.dot(v1 + v2), res.dot(v1) + res.dot(v2))

    def test_dot_zero_vector(self, res):
        v = np.zeros(res.shape[0])
        assert np.all(res.dot(v) == 0.)

    def test_dot_uses_raw_matrix(self, diag_matrix, res):
        """dot applies data0 (raw R), not the deconvolved W."""
        npix = res.shape[0]
        v    = np.ones(npix)
        # Reconstruct what a raw matvec should produce from data0 directly.
        from fastspecfit.resolution import Resolution
        ndiag = diag_matrix.shape[0]
        expected = np.zeros(npix)
        w2 = ndiag // 2
        for i in range(ndiag):
            k       = w2 - i
            i_start = max(0, -k)
            j_start = max(0,  k)
            j_end   = min(npix + k, npix)
            for n in range(j_end - j_start):
                expected[i_start + n] += diag_matrix[i, j_start + n] * v[j_start + n]
        assert np.allclose(res.dot(v), expected)

    # ── dot_deconv (deconvolved W) ────────────────────────────────────────────

    def test_dot_deconv_output_shape(self, res):
        npix = res.shape[0]
        v = np.ones(npix)
        assert res.dot_deconv(v).shape == (npix,)

    def test_dot_deconv_out_parameter(self, res):
        npix = res.shape[0]
        v   = np.ones(npix)
        out = np.empty(npix)
        result = res.dot_deconv(v, out=out)
        assert result is out
        assert np.allclose(result, res.dot_deconv(v))

    def test_dot_deconv_linearity(self, res):
        rng = np.random.default_rng(7)
        v   = rng.standard_normal(res.shape[0])
        a   = 2.5
        assert np.allclose(res.dot_deconv(a * v), a * res.dot_deconv(v))

    def test_dot_deconv_differs_from_dot(self, res):
        """dot and dot_deconv operate on different matrices."""
        rng = np.random.default_rng(99)
        v   = rng.standard_normal(res.shape[0])
        assert not np.allclose(res.dot(v), res.dot_deconv(v))

    # ── rowdata ───────────────────────────────────────────────────────────────

    def test_rowdata_shape(self, res):
        rows = res.rowdata()
        assert rows.shape == (res.shape[0], res.ndiag)

    def test_rowdata_cached(self, res):
        """rowdata() returns the same object on repeated calls."""
        r1 = res.rowdata()
        r2 = res.rowdata()
        assert r1 is r2


# ── gaps in the resolution matrix ─────────────────────────────────────────────

class TestResolutionGaps:

    @pytest.fixture
    def gappy(self):
        """Resolution matrix whose rows are zero in pixels 40-49."""
        from fastspecfit.resolution import Resolution, _mat_torows, _mat_tocolumns
        npix = 100
        kernel = np.exp(-0.5 * (np.arange(-5, 6) / 1.2)**2)
        data = np.tile(kernel / kernel.sum(), (npix, 1)).T
        rows = _mat_torows(data)
        rows[:, 40:50] = 0.
        return Resolution(data), Resolution(_mat_tocolumns(rows))

    def test_gaps(self, gappy):
        full, gap = gappy
        assert not np.any(full.gaps())
        assert np.array_equal(np.where(gap.gaps())[0], np.arange(40, 50))

    def test_gaps_at_edge(self):
        """Gaps are identified at the edges, irrespective of the unused elements."""
        from fastspecfit.resolution import Resolution
        data = np.ones((11, 100))
        for i in range(11): # zero out rows 0-2 of the matrix
            for row in range(3):
                col = row + 5 - i
                if col >= 0:
                    data[i, col] = 0.
        assert np.array_equal(np.where(Resolution(data).gaps())[0], np.arange(3))

    def test_interpolate_gaps(self, gappy):
        """Models are zero in the gap; interpolating recovers the full model."""
        full, gap = gappy
        filled = gap.interpolate_gaps()
        model = 1. + np.exp(-0.5 * ((np.arange(100.) - 45.) / 3.)**2)
        for dot in ('dot', 'dot_deconv'):
            truth = getattr(full, dot)(model)
            assert np.allclose(getattr(gap, dot)(model)[40:50], 0.)
            assert np.allclose(getattr(filled, dot)(model), truth)

    def test_no_gaps_returns_self(self, gappy):
        full, _ = gappy
        assert full.interpolate_gaps() is full
