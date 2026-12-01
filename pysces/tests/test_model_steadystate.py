"""
Steady-state invariants for ``PysMod.State`` and ``PysMod.EvalEigen``.

- at a steady state the net rate of change is zero: N . v = 0
- the bundled test models have stable steady states, so every eigenvalue of
  the (reduced) Jacobian has a negative real part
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
def ss_model(request):
    mod = request.getfixturevalue(request.param)
    mod.State()
    return mod


def test_steady_state_found(ss_model):
    assert ss_model.__StateOK__
    assert np.all(np.isfinite(ss_model.state_species))
    assert np.all(np.isfinite(ss_model.state_flux))


def test_net_rates_zero(ss_model):
    """N . v = 0, with v reordered to the N-matrix column order."""
    N = ss_model.Nmatrix
    v = ss_model.state_flux[_idx(ss_model.reactions, N.col)]
    scale = np.abs(v).max()
    assert_allclose(N.array @ v, 0.0, rtol=0, atol=1e-10 * scale)


def test_eigenvalues_stable(ss_model):
    ss_model.EvalEvar()  # EvalEigen builds the Jacobian from elas_var_u
    ss_model.EvalEigen()
    eig = ss_model.eigen_values
    # one eigenvalue per independent species
    assert len(eig) == ss_model.Lmatrix.array.shape[1]
    assert np.all(eig.real < 0)
