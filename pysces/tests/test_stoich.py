"""
Stoichiometric analysis in ``PyscesStoich``: the low-level matrix helpers in
``MathArrayFunc`` (ported from ``PyscesTest.PyscesBasicTest``) and ``Stoich``
on stoichiometric matrices given directly, checked against independent
results: the rank from ``numpy.linalg.matrix_rank`` and the invariants

- K = [I; K0] spans the null space of N:          N . K = 0
- L = [I; L0] links N to the reduced matrix Nr:   N = L . Nr
- the conservation matrix is a left null space:   G . N = 0

with K0 having rank(N) rows and L0 having rank(N) columns.

Without conservation relations ``conservation_matrix`` is the string
``'no conservation'`` and L is the identity; without a null space (N of full
column rank) ``info_flux_conserve`` is 0. Both cases are flagged, so the
tests check the flags there, not the placeholder matrices.

``StructMatrix`` (``mod.Nmatrix`` etc.) is tested on models in
``test_model_structure.py``. ``Stoich.USE_QR``/``GetUpperMatrixUsingQR`` and
``castCopyAndTranspose`` are not tested: they are unused and to be removed
(user decision 2026-12-06).

Rank detection: the LU analysis repeats pivot sorting and factorization until
the matrix is in echelon form. It used to stop as soon as the row below the
last pivot was zero, even when rows further down were not, and so
underestimated the rank of about 3% of random network matrices with up to 60
species (a spurious conservation relation in models, without a warning; see
``test_model_structure.py``). The 15 x 18 matrix below is one such case, and
larger random networks are part of the random-network tests.

An all-zero N (no variable species changes in any reaction) raises a
``ValueError`` that says so; it used to raise ``UnboundLocalError``.

``assertRank2`` (a non-2-D array) and ``PLUfactorize`` (LAPACK reports an
illegal argument) raise ``numpy.linalg.LinAlgError``; both used to raise
``NameError`` (``LinAlgError`` was undefined).
"""

import contextlib
import io

import numpy as np
import pytest
import scipy.linalg
from numpy import array
from numpy.testing import assert_allclose, assert_array_equal

from pysces import PyscesStoich

pytestmark = pytest.mark.basic


@pytest.fixture(scope='module')
def math_array():
    return PyscesStoich.MathArrayFunc()


# ---------------------------------------------------------------------------
# MathArrayFunc
# ---------------------------------------------------------------------------


@pytest.mark.parametrize('dtype', ['d', 'D'], ids=['real', 'complex'])
def test_swaprow(math_array, dtype):
    arr = array([[1, 2, 3], [4, 5, 6], [7, 8, 9]], dtype)
    karr = array([[7, 8, 9], [4, 5, 6], [1, 2, 3]], dtype)
    swap = math_array.SwapRowd if dtype == 'd' else math_array.SwapRowz
    assert_array_equal(swap(arr, 0, 2), karr)


@pytest.mark.parametrize('dtype', ['d', 'D'], ids=['real', 'complex'])
def test_swapcol(math_array, dtype):
    arr = array([[1, 2, 3], [4, 5, 6], [7, 8, 9]], dtype)
    karr = array([[3, 2, 1], [6, 5, 4], [9, 8, 7]], dtype)
    swap = math_array.SwapCold if dtype == 'd' else math_array.SwapColz
    assert_array_equal(swap(arr, 0, 2), karr)


@pytest.mark.parametrize(
    'dtype, result',
    [('i', 'd'), ('d', 'd'), ('D', 'D')],
    ids=['int', 'real', 'complex'],
)
def test_generic_swaps_upcast(math_array, dtype, result):
    arr = array([[1, 2], [3, 4]], dtype)
    rows = math_array.SwapRow(arr, 0, 1)
    cols = math_array.SwapCol(arr, 0, 1)
    assert rows.dtype.char == cols.dtype.char == result
    assert_array_equal(rows, [[3, 4], [1, 2]])
    assert_array_equal(cols, [[2, 1], [4, 3]])


def test_swapelem(math_array):
    assert_array_equal(math_array.SwapElem(array([0, 1, 2, 3]), 0, 3), [3, 1, 2, 0])


@pytest.mark.parametrize(
    'dtypes, result',
    [(('i',), 'd'), (('f',), 'd'), (('d', 'i'), 'd'), (('d', 'D'), 'D'), (('F',), 'D')],
)
def test_common_type(math_array, dtypes, result):
    arrays = [np.zeros((1, 1), t) for t in dtypes]
    assert math_array.commonType(*arrays) == result


def test_matrixfloatfix(math_array):
    arr = array([[1.0e-15, 2, 3], [4, -0.0, 6], [7, 8, 1.0e-15]])
    karr = array([[0.0, 2, 3], [4, 0.0, 6], [7, 8, 0.0]])
    math_array.MatrixFloatFix(arr, val=1.0e-13)
    assert_array_equal(arr, karr)


def test_matrix_value_compare(math_array):
    # smallest and largest nonzero absolute values, returned with their sign
    small, big = math_array.MatrixValueCompare(array([[0, -3e-3, 2], [5, 0, -7]]))
    assert (small, big) == (-3e-3, -7.0)


def test_assert_rank2_accepts_2d(math_array):
    math_array.assertRank2(np.zeros((2, 3)), np.zeros((1, 1)))


def test_assert_rank2_rejects_1d(math_array):
    with pytest.raises(np.linalg.LinAlgError, match='two-dimensional'):
        math_array.assertRank2(np.zeros((2, 2)), np.zeros(3))


def test_plufactorize_illegal_argument(monkeypatch):
    # getrf only reports an illegal argument for invalid calls, which
    # PLUfactorize does not make, so a fake LAPACK reports one
    class FakeLapack:
        @staticmethod
        def dgetrf(a):
            return a, np.zeros(a.shape[0], dtype=int), -4

    monkeypatch.setattr(PyscesStoich, 'myflapack', FakeLapack)
    stc = PyscesStoich.Stoich(np.eye(2))
    with pytest.raises(np.linalg.LinAlgError, match='argument 4'):
        with contextlib.redirect_stdout(io.StringIO()):
            stc.PLUfactorize(np.eye(2))


# ---------------------------------------------------------------------------
# Stoich
# ---------------------------------------------------------------------------


def analyse(N, diagmode=0):
    """Run the L and K analysis on N; return the Stoich instance and the output."""
    stc = PyscesStoich.Stoich(np.array(N, dtype=float))
    stc.__stoichdiagmode__ = diagmode
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        stc.AnalyseL()
        stc.AnalyseK()
    return stc, out.getvalue()


def check_invariants(N, stc):
    """Check the analysis of N against the rank from numpy and the invariants."""
    N = np.array(N, dtype=float)
    m, n = N.shape
    r = np.linalg.matrix_rank(N)
    assert stc.nrmatrix.shape == (r, n)
    assert sorted(stc.nmatrix_row) == list(range(m))

    # K = [I; K0], rows in kmatrix_row (reaction) order
    assert bool(stc.info_flux_conserve) == (n > r)
    if n > r:
        assert stc.kmatrix.shape == (n, n - r)
        assert stc.kzeromatrix.shape == (r, n - r)
        assert_allclose(stc.kmatrix[: n - r], np.eye(n - r), atol=1e-12)
        assert_allclose(stc.kmatrix[n - r :], stc.kzeromatrix, atol=0)
        assert sorted(stc.kmatrix_row) == list(range(n))
        assert_allclose(N[:, list(stc.kmatrix_row)] @ stc.kmatrix, 0.0, atol=1e-10)

    # L = [I; L0], rows in lmatrix_row (species) order; Nr rows = independent species
    assert stc.lmatrix.shape == (m, r)
    assert_allclose(stc.lmatrix[:r], np.eye(r), atol=1e-12)
    assert sorted(stc.lmatrix_row) == list(range(m))
    assert list(stc.nrmatrix_row) == list(stc.lmatrix_row[:r])
    assert_allclose(stc.nrmatrix, N[list(stc.nrmatrix_row)], atol=0)
    assert_allclose(stc.lmatrix @ stc.nrmatrix, N[list(stc.lmatrix_row)], atol=1e-10)

    # conservation matrix: one row per dependent species
    assert bool(stc.info_moiety_conserve) == (m > r)
    if m > r:
        assert_allclose(stc.lmatrix[r:], stc.lzeromatrix, atol=0)
        G = stc.conservation_matrix
        assert G.shape == (m - r, m)
        assert np.linalg.matrix_rank(G) == m - r
        assert_allclose(G @ N[list(stc.conservation_matrix_col)], 0.0, atol=1e-10)
    else:
        assert stc.conservation_matrix == 'no conservation'


HAND_MADE = {
    'linear chain': [[1, -1, 0], [0, 1, -1]],
    'branch': [[1, -1, -1]],
    'moiety': [[-1, 1], [1, -1]],
    'moiety and chain': [[-1, 1, 0, 0], [1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1]],
    'two moieties': [
        [-1, 1, 0, 0],
        [1, -1, 0, 0],
        [0, 0, -1, 1],
        [0, 0, 1, -1],
    ],
    'duplicate species': [[1, -1, 0, 0], [0, 1, -1, 0], [0, 1, -1, 0]],
    'duplicate reactions': [[1, 1, -1, 0], [0, 0, 1, -1]],
    'fractional': [[0.5, -1, 0], [0, 2.5, -1.5]],
    'no null space': [[1, 0], [0, 1], [1, 1]],
    'square, full rank': [[1, -1], [0, 1]],
}


@pytest.mark.parametrize('N', HAND_MADE.values(), ids=HAND_MADE.keys())
def test_hand_made_matrices(N):
    stc, _ = analyse(N)
    check_invariants(N, stc)


def random_network(seed, n_species, n_reactions):
    """A random network matrix: each reaction has up to 2 substrates and 2
    products (coefficients 1 or 2), some species pairs form moieties, and
    every species takes part in a reaction."""
    rng = np.random.default_rng(seed)
    N = np.zeros((n_species, n_reactions))
    for j in range(n_reactions):
        n_sub, n_prod = rng.integers(0, 3, 2)
        n_sub = max(n_sub, 1 - n_prod)
        sp = rng.choice(n_species, min(n_sub + n_prod, n_species), replace=False)
        n_sub = min(n_sub, len(sp))
        N[sp[:n_sub], j] -= rng.choice([1, 1, 1, 2], n_sub)
        N[sp[n_sub:], j] += rng.choice([1, 1, 1, 2], len(sp) - n_sub)
    for _ in range(rng.integers(0, 3)):
        a, b = rng.choice(n_species, 2, replace=False)
        N[b, N[a] != 0] = -N[a, N[a] != 0]
    N = N[N.any(axis=1)]
    return N[:, N.any(axis=0)]


@pytest.mark.parametrize('seed', range(40))
def test_random_networks(seed):
    rng = np.random.default_rng(1000 + seed)
    N = random_network(seed, int(rng.integers(3, 16)), int(rng.integers(3, 20)))
    stc, _ = analyse(N)
    check_invariants(N, stc)


# Larger networks (20-60 species), where the old stopping test failed most
# often: it got the rank wrong for seeds 9, 11, 38, 39, 72, 76 and 78, each for
# N and N transposed (14 of these 200 cases).
@pytest.mark.parametrize('transpose', [False, True], ids=['N', 'N transposed'])
@pytest.mark.parametrize('seed', range(100))
def test_larger_random_networks(seed, transpose):
    rng = np.random.default_rng(2000 + seed)
    ns = int(rng.integers(20, 61))
    N = random_network(seed, ns, int(rng.integers(ns // 2, int(1.5 * ns))))
    if transpose:
        N = N.T.copy()
    stc, _ = analyse(N)
    check_invariants(N, stc)


# K rank 12 instead of 13 with the old stopping test (sparse columns:
# (species, coefficient))
RANK_BUG_COLUMNS = [
    ((12, 1),), ((0, 1),), ((1, 1), (12, 2)), ((14, -1),), ((5, -1),),
    ((7, -1), (8, -1)), ((6, -1), (13, -1)), ((4, -1), (6, -2)), ((6, -1),),
    ((4, -2),), ((1, -1), (12, -1)), ((2, -1),), ((2, -1),), ((5, 2), (13, 1)),
    ((2, 2), (4, -1), (14, 1)), ((10, 1),), ((3, 1), (9, 1)), ((1, 1), (11, 1)),
]  # fmt: skip


def from_columns(columns, n_species):
    N = np.zeros((n_species, len(columns)))
    for j, col in enumerate(columns):
        for i, c in col:
            N[i, j] = c
    return N


@pytest.mark.parametrize('transpose', [False, True], ids=['N', 'N transposed'])
def test_rank_bug(transpose):
    N = from_columns(RANK_BUG_COLUMNS, 15)
    if transpose:  # then L was wrong instead of K
        N = N.T.copy()
    assert np.linalg.matrix_rank(N) == 13
    stc, _ = analyse(N)
    check_invariants(N, stc)


def test_values_below_fp_zero_are_ignored():
    N = np.array(HAND_MADE['moiety and chain'], dtype=float)
    stc, _ = analyse(N)
    noisy = N.copy()
    noisy[0, 3] = stc.stoichiometric_analysis_fp_zero / 100
    stc_noisy, _ = analyse(noisy)
    check_invariants(N, stc_noisy)


def test_precision_settings():
    stc = PyscesStoich.Stoich(np.zeros((2, 2)))
    eps = np.finfo(float).eps
    assert stc.stoichiometric_analysis_fp_zero == pytest.approx(2e4 * eps)
    assert (
        stc.stoichiometric_analysis_lu_precision == stc.stoichiometric_analysis_fp_zero
    )
    assert stc.stoichiometric_analysis_gj_precision == pytest.approx(
        10 * stc.stoichiometric_analysis_lu_precision
    )


def test_progress_output():
    _, out = analyse(HAND_MADE['moiety and chain'])
    assert 'Calculating L matrix' in out and 'Calculating K matrix' in out
    assert 'KMATRIX' not in out


def test_diagnostic_mode():
    N = HAND_MADE['moiety and chain']
    stc, _ = analyse(N)
    stc_diag, out = analyse(N, diagmode=1)
    assert 'LMATRIX' in out and 'KMATRIX' in out
    assert_array_equal(stc_diag.kmatrix, stc.kmatrix)
    assert_array_equal(stc_diag.lmatrix, stc.lmatrix)


@pytest.mark.parametrize('transpose', [False, True], ids=['N', 'N transposed'])
def test_all_zero_matrix(transpose):
    N = np.zeros((3, 2))
    if transpose:
        N = N.T.copy()
    with pytest.raises(ValueError, match='only zero entries'):
        analyse(N)


@pytest.mark.parametrize(
    'name, N',
    [('tall', HAND_MADE['moiety and chain']), ('wide', HAND_MADE['linear chain'])],
)
def test_svd_rank_check(name, N):
    stc, _ = analyse(N)
    r = np.linalg.matrix_rank(np.array(N, float))
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        u, s, vh = stc.SVD_Rank_Check(resultback=1)
    lines = out.getvalue().splitlines()
    for prefix in ('SVD', 'LU (Kmatrix)', 'LU (Lmatrix)'):
        line = next(ln for ln in lines if ln.startswith(prefix) and 'rank' in ln)
        assert line.split()[-1] == str(r)
    assert_allclose(s, scipy.linalg.svd(np.array(N, float), compute_uv=False))


def test_svd_rank_check_returns_nothing_by_default():
    stc, _ = analyse(HAND_MADE['linear chain'])
    with contextlib.redirect_stdout(io.StringIO()):
        assert stc.SVD_Rank_Check() is None
