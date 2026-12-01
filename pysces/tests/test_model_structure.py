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
        assert_allclose(
            G[:, _idx(cols, N.row)] @ N.array, 0.0, rtol=0, atol=1e-12
        )

    def test_totals_conserved_at_steady_state(self, moiety1):
        G, cols = self._G(moiety1)
        s0 = np.array([getattr(moiety1, f'{s}_init') for s in cols])
        moiety1.State()
        s_ss = moiety1.state_species[_idx(moiety1.species, cols)]
        assert_allclose(G @ s_ss, G @ s0, rtol=1e-10)
