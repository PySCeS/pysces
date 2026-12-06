"""
Structural (stoichiometric) invariants for ``PysMod``:

- K is a kernel (null-space) matrix of N:      N . K = 0
- L links N to the reduced stoichiometry:      N = L . Nr
- the conservation matrix G is a left null space of N:  G . N = 0
- moiety totals are conserved: G . s(steady state) = G . s(initial)
"""

import numpy as np
import pytest
from numpy.testing import assert_allclose

pytestmark = pytest.mark.model

MODELS = ['linear1', 'branch1', 'moiety1']


def _idx(src, tgt):
    src = list(src)
    return [src.index(t) for t in tgt]


@pytest.fixture(params=MODELS)
def struct_model(request):
    return request.getfixturevalue(request.param)


def test_kernel_matrix(struct_model):
    N, K = struct_model.Nmatrix, struct_model.Kmatrix
    N_k = N.array[:, _idx(N.col, K.row)]
    assert_allclose(N_k @ K.array, 0.0, rtol=0, atol=1e-12)


def test_link_matrix(struct_model):
    N, L, Nr = struct_model.Nmatrix, struct_model.Lmatrix, struct_model.Nrmatrix
    N_l = N.array[np.ix_(_idx(N.row, L.row), _idx(N.col, Nr.col))]
    Nr_l = Nr.array[_idx(Nr.row, L.col)]
    assert_allclose(N_l, L.array @ Nr_l, rtol=0, atol=1e-12)


def test_no_moieties_in_unconserved_models(linear1, branch1):
    for mod in (linear1, branch1):
        assert not mod.__HAS_MOIETY_CONSERVATION__
        assert mod.Lmatrix.array.shape[0] == mod.Lmatrix.array.shape[1]


class TestMoietyConservation:
    @staticmethod
    def _G(mod):
        """Conservation matrix and its column species names."""
        cols = [mod.species[i] for i in mod.conservation_matrix_col]
        return mod.conservation_matrix, cols

    def test_has_moieties(self, moiety1):
        assert moiety1.__HAS_MOIETY_CONSERVATION__
        G, _ = self._G(moiety1)
        n_dep = moiety1.Lmatrix.array.shape[0] - moiety1.Lmatrix.array.shape[1]
        assert G.shape[0] == n_dep

    def test_left_null_space(self, moiety1):
        G, cols = self._G(moiety1)
        N = moiety1.Nmatrix
        assert_allclose(G[:, _idx(cols, N.row)] @ N.array, 0.0, rtol=0, atol=1e-12)

    def test_totals_conserved_at_steady_state(self, moiety1):
        G, cols = self._G(moiety1)
        s0 = np.array([getattr(moiety1, f'{s}_init') for s in cols])
        moiety1.State()
        s_ss = moiety1.state_species[_idx(moiety1.species, cols)]
        assert_allclose(G @ s_ss, G @ s0, rtol=1e-10)


class TestSerialStoichiometry:
    """Stoichiometry_Save_Serial / Stoichiometry_Load_Serial round-trip."""

    def test_serial_dir_is_isolated(self, moiety1, isolate_pysces_dirs):
        serial_dir = moiety1.__settings__['serial_dir']
        assert serial_dir.startswith(str(isolate_pysces_dirs))

    def test_roundtrip(self, struct_model):
        struct_model.Stoichiometry_Save_Serial()
        stc = struct_model.Stoichiometry_Load_Serial()
        assert list(stc.__species__) == list(struct_model.__species__)
        assert list(stc.__reactions__) == list(struct_model.__reactions__)
        assert_allclose(stc.nmatrix, struct_model.nmatrix, rtol=0, atol=0)
        assert_allclose(stc.lmatrix, struct_model.lmatrix, rtol=0, atol=0)
        assert_allclose(stc.kmatrix, struct_model.kmatrix, rtol=0, atol=0)

    def test_reload_uses_saved_stoichiometry(self, moiety1, capsys):
        moiety1.State()
        ref = moiety1.state_species.copy()
        moiety1.Stoichiometry_Save_Serial()
        capsys.readouterr()

        moiety1.reLoad(stoich_load=1)
        out = capsys.readouterr().out
        assert 'Stoichiometry verified' in out
        moiety1.State()
        assert_allclose(moiety1.state_species, ref, rtol=1e-12)

    def test_load_missing_raises(self, linear1):
        with pytest.raises(RuntimeError, match='does not exist'):
            linear1.Stoichiometry_Load_Serial()

    def test_reload_without_saved_file_reanalyses(self, linear1, capsys):
        linear1.reLoad(stoich_load=1)
        assert 'reanalysing' in capsys.readouterr().out
        test_kernel_matrix(linear1)  # the fresh analysis is still consistent


# ---------------------------------------------------------------------------
# StructMatrix: mod.Nmatrix, mod.Kmatrix, mod.Lmatrix, mod.Nrmatrix, ...
# ---------------------------------------------------------------------------

STRUCT_MATRICES = ['Nmatrix', 'Nrmatrix', 'Kmatrix', 'K0matrix', 'Lmatrix', 'L0matrix']


class TestStructMatrix:
    """``StructMatrix`` accessors, on moiety1 (whose K, L and Nr have reordered
    or selected rows, so original indices and array positions differ).

    Known bugs (strict xfails), user decisions 2026-12-06:

    - ``getByIdx``/``setByIdx`` check that row/col are original indices (in
      ``ridx``/``cidx``) but then use them as array positions: an
      ``IndexError`` or another species'/reaction's value. Intended: original
      indices, looked up at their position.
    - ``getRowsByName``/``getColsByName`` with an unknown label print a
      message and return None; they should raise an error naming the label.
    """

    @pytest.mark.parametrize('name', STRUCT_MATRICES)
    def test_labels_follow_indexes(self, moiety1, name):
        sm = getattr(moiety1, name)
        assert sm() is sm.array
        assert sm.shape == sm.array.shape == (len(sm.ridx), len(sm.cidx))
        assert sm.getLabels() == (sm.row, sm.col)
        assert sm.getLabels('row') == sm.row and sm.getLabels('col') == sm.col
        assert sm.getIndexes() == (sm.ridx, sm.cidx)
        assert sm.getIndexes('row') == sm.ridx and sm.getIndexes('col') == sm.cidx

    def test_n_labels(self, moiety1):
        N = moiety1.Nmatrix
        assert list(N.row) == [moiety1.species[i] for i in N.ridx]
        assert list(N.col) == [moiety1.reactions[i] for i in N.cidx]

    def test_set_row_and_col(self, moiety1):
        K = moiety1.Kmatrix
        row, col = list(K.row), list(K.col)
        K.row = K.col = None
        K.setRow(moiety1.reactions)
        K.setCol(moiety1.reactions)
        assert K.row == row and K.col == col

    def test_by_position(self, moiety1):
        Nr = moiety1.Nrmatrix
        assert_allclose(Nr.getRowsByIdx(0, 2), Nr.array[[0, 2]])
        assert_allclose(Nr.getColsByIdx(1), Nr.array[:, [1]])

    def test_by_name(self, moiety1):
        Nr = moiety1.Nrmatrix
        r, c = Nr.row[-1], Nr.col[2]
        assert_allclose(Nr.getRowsByName(r, Nr.row[0]), Nr.array[[-1, 0]])
        assert_allclose(Nr.getColsByName(c), Nr.array[:, [2]])
        assert Nr.getByName(r, c) == Nr.array[-1, 2]
        Nr.setByName(r, c, 42.0)
        assert Nr.array[-1, 2] == 42.0

    def test_invalid_name(self, moiety1):
        with pytest.raises(AssertionError, match='invalid name'):
            moiety1.Nmatrix.getByName('nothing', moiety1.Nmatrix.col[0])
        with pytest.raises(AssertionError, match='invalid name'):
            moiety1.Nmatrix.setByName(moiety1.Nmatrix.row[0], 'nothing', 1.0)

    @staticmethod
    def _positions(sm):
        """(original row, original col, array row, array col) for all elements."""
        return [
            (r, c, i, j) for i, r in enumerate(sm.ridx) for j, c in enumerate(sm.cidx)
        ]

    @pytest.mark.xfail(
        strict=True, reason='getByIdx uses original indices as positions'
    )
    @pytest.mark.parametrize('name', ['Nrmatrix', 'Kmatrix', 'Lmatrix'])
    def test_get_by_original_index(self, moiety1, name):
        sm = getattr(moiety1, name)
        for r, c, i, j in self._positions(sm):
            assert sm.getByIdx(r, c) == sm.array[i, j]

    @pytest.mark.xfail(
        strict=True, reason='setByIdx uses original indices as positions'
    )
    @pytest.mark.parametrize('name', ['Nrmatrix', 'Kmatrix', 'Lmatrix'])
    def test_set_by_original_index(self, moiety1, name):
        sm = getattr(moiety1, name)
        for n, (r, c, i, j) in enumerate(self._positions(sm)):
            sm.setByIdx(r, c, 100.0 + n)
            assert sm.array[i, j] == 100.0 + n

    def test_invalid_index(self, moiety1):
        K = moiety1.Kmatrix
        with pytest.raises(AssertionError, match='invalid index'):
            K.getByIdx(max(K.ridx) + 1, K.cidx[0])

    @pytest.mark.xfail(strict=True, reason='unknown labels print and return None')
    @pytest.mark.parametrize('method', ['getRowsByName', 'getColsByName'])
    def test_unknown_label(self, moiety1, method):
        with pytest.raises((KeyError, ValueError), match='nothing'):
            getattr(moiety1.Nmatrix, method)('nothing')


# ---------------------------------------------------------------------------
# Rank bug in the structural analysis (see test_stoich.py, bug 1)
# ---------------------------------------------------------------------------

# A random 40 x 57 network (sparse columns: (species, coefficient)). As a
# model, PySCeS finds rank 37 instead of 38 for both L and K, so its K/L
# consistency check passes, and reports 3 conservation relations instead of 2,
# one of them spurious (G . N != 0), without any warning.
RANK_BUG_NETWORK = [
    ((2, -2), (30, -2)), ((30, -1), (33, 1)), ((20, 1),), ((21, 1), (27, 2)),
    ((6, -1), (27, -1)), ((22, 1), (32, -1)), ((7, -1),), ((5, 1), (34, 1)),
    ((7, 1),), ((17, -1), (24, -1)), ((36, 1),),
    ((11, -1), (14, -1), (17, 1), (19, 1)), ((7, -1), (33, 1)),
    ((30, -1), (37, 2), (39, 2)), ((18, -1),), ((8, 1), (15, 1)),
    ((9, 1), (18, -2), (19, -2), (28, 1)), ((37, -1),),
    ((0, -1), (24, 2), (26, 1), (34, -1)), ((1, -1), (19, -1), (25, 1), (28, 1)),
    ((19, -2),), ((25, 2),), ((31, -1), (38, -1)), ((31, 1),), ((6, 1),),
    ((27, -1),), ((28, -1),), ((3, -2),), ((9, 2), (38, 1)), ((1, -2), (27, -1)),
    ((2, -1), (10, -1), (18, 1)), ((1, 1), (16, -1), (28, -1), (29, 1)),
    ((0, 1), (13, 1)), ((10, -1),), ((32, -1),), ((1, -2), (13, -1)),
    ((10, 2), (12, -1), (23, -1), (38, 1)), ((11, -2), (31, 1), (34, -1)),
    ((4, 1), (31, -1)), ((3, 1), (9, 1)), ((14, -1), (30, -1), (35, 1)),
    ((4, -2), (16, -1)), ((9, 1), (32, 1)), ((1, 1), (7, 1), (31, -1)),
    ((16, 1),), ((34, 2),), ((0, 2), (5, -1), (17, -2), (22, 1)), ((18, -1),),
    ((2, -2), (26, -1)), ((31, 2), (34, 1)), ((6, 1),), ((24, -1),),
    ((6, 1), (31, 1)), ((5, -1),), ((31, 1), (34, -1)), ((5, 2), (22, -2)),
    ((34, -1), (38, -2)),
]  # fmt: skip


def network_psc(columns):
    """PSC model for a network: mass-action rates, a fixed source/sink where
    a reaction has no substrates/products."""

    def side(col, sign, fixed):
        terms = [
            ('{%d}' % abs(c) if abs(c) != 1 else '') + 'S%02d' % i
            for i, c in col
            if np.sign(c) == sign
        ]
        return ' + '.join(terms) or fixed

    species = sorted({i for col in columns for i, _ in col})
    lines = ['FIX: Xin Xout', '']
    for j, col in enumerate(columns):
        subs = ['S%02d' % i for i, c in col if c < 0] or ['Xin']
        lines += [
            'R%02d:' % j,
            '    %s > %s' % (side(col, -1, 'Xin'), side(col, 1, 'Xout')),
            '    k%02d * %s' % (j, ' * '.join(subs)),
            '',
        ]
    lines += ['Xin = 1.0', 'Xout = 0.0']
    lines += ['S%02d = 1.0' % i for i in species]
    lines += ['k%02d = 1.0' % j for j in range(len(columns))]
    return '\n'.join(lines) + '\n'


@pytest.mark.xfail(strict=True, reason='LU analysis underestimates the rank')
def test_rank_bug_gives_spurious_moiety(string_model):
    mod = string_model(network_psc(RANK_BUG_NETWORK), name='rank_bug')
    N = mod.nmatrix
    r = np.linalg.matrix_rank(N)
    assert N.shape == (40, 57) and r == 38
    G = np.atleast_2d(mod.conservation_matrix)
    assert_allclose(G @ N[list(mod.conservation_matrix_col)], 0.0, atol=1e-10)
    assert G.shape[0] == N.shape[0] - r
    assert mod.Nrmatrix.shape[0] == r
