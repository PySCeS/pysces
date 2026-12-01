"""
Metabolic control analysis invariants for ``PysMod`` (``EvalEvar``/``EvalCC``).

These tests check theorems that must hold for any model at a steady state,
not stored reference numbers:

- flux summation:          sum_k C^J_k = 1  (every row of the flux CC matrix)
- concentration summation: sum_k C^S_k = 0  (every row of the conc. CC matrix)
- flux connectivity:       C^J . eps . L_s = 0
- conc. connectivity:      C^S . eps . L_s = -L_s

where ``eps`` is the scaled variable-elasticity matrix and ``L_s`` is the link
matrix scaled to match: ``L_s = diag(1/s) . L . diag(s_indep)``. For models
without moiety conservation ``L`` is the identity and the scaling cancels.

PySCeS stores the matrices in different row/column orders (the CC matrices
follow the K/L-matrix reordering), so everything is first brought into the
species order of ``Lmatrix.row`` and the reaction order of ``cc_flux_col``.
"""

import numpy as np
import pytest
from numpy.testing import assert_allclose

pytestmark = pytest.mark.model

MODELS = ['linear1', 'branch1', 'moiety1']

ATOL = 1e-10


def _idx(src, tgt):
    """Positions of the labels ``tgt`` in the label sequence ``src``."""
    src = list(src)
    return [src.index(t) for t in tgt]


@pytest.fixture(params=MODELS)
def mca_model(request):
    mod = request.getfixturevalue(request.param)
    mod.doMca()
    return mod


def _aligned(mod):
    """Return (CJ, CS, eps, L_scaled) in a common species/reaction order."""
    species = list(mod.Lmatrix.row)
    indep = list(mod.Lmatrix.col)
    reactions = list(mod.cc_flux_col)

    CJ = mod.cc_flux[
        np.ix_(_idx(mod.cc_flux_row, reactions), _idx(mod.cc_flux_col, reactions))
    ]
    CS = mod.cc_conc[
        np.ix_(_idx(mod.cc_conc_row, species), _idx(mod.cc_conc_col, reactions))
    ]
    eps = mod.elas_var[
        np.ix_(_idx(mod.elas_var_row, reactions), _idx(mod.elas_var_col, species))
    ]
    s = mod.state_species[_idx(mod.species, species)]
    s_indep = mod.state_species[_idx(mod.species, indep)]
    L_scaled = np.diag(1.0 / s) @ mod.Lmatrix.array @ np.diag(s_indep)
    return CJ, CS, eps, L_scaled


class TestSummationTheorems:
    def test_flux_summation(self, mca_model):
        sums = mca_model.cc_flux.sum(axis=1)
        assert_allclose(sums, np.ones_like(sums), rtol=0, atol=ATOL)

    def test_concentration_summation(self, mca_model):
        sums = mca_model.cc_conc.sum(axis=1)
        assert_allclose(sums, np.zeros_like(sums), rtol=0, atol=ATOL)


class TestConnectivityTheorems:
    def test_flux_connectivity(self, mca_model):
        CJ, _, eps, L_s = _aligned(mca_model)
        assert_allclose(CJ @ eps @ L_s, 0.0, rtol=0, atol=ATOL)

    def test_concentration_connectivity(self, mca_model):
        _, CS, eps, L_s = _aligned(mca_model)
        assert_allclose(CS @ eps @ L_s, -L_s, rtol=0, atol=ATOL)
