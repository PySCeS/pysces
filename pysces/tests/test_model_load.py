"""
Model loading and copying for ``PysMod``.

``clone()`` deep-copies the model. Known bug: when pandas output is enabled
(``custom_datatype = pandas`` in the user config, or ``enableDataPandas(True)``)
the model stores a reference to the ``pandas`` module (``PysMod.__pandas``),
which ``copy.deepcopy`` cannot copy, so ``clone()`` raises ``TypeError``. That
case is marked as a strict xfail until the bug is fixed.
"""

import numpy as np
import pytest
from numpy.testing import assert_allclose

import pysces.PyscesModel as _PyscesModel

pytestmark = pytest.mark.model

MODELS = ['linear1', 'branch1', 'moiety1']

DATATYPES = [
    pytest.param(None, id='numpy'),
    pytest.param(
        'pandas',
        id='pandas',
        marks=pytest.mark.xfail(
            raises=TypeError,
            strict=True,
            reason='clone() cannot deepcopy the stored pandas module',
        ),
    ),
]


@pytest.fixture(params=DATATYPES)
def datatype(request, monkeypatch):
    """Set the custom datatype that newly loaded models pick up."""
    if request.param == 'pandas':
        pytest.importorskip('pandas')
    monkeypatch.setattr(_PyscesModel, '__CUSTOM_DATATYPE__', request.param)
    return request.param


@pytest.fixture(params=MODELS)
def clone_model(request, datatype):
    # depends on ``datatype`` so the datatype is set before the model loads
    return request.getfixturevalue(request.param)


class TestClone:
    def test_same_steady_state(self, clone_model):
        clone = clone_model.clone()
        assert clone is not clone_model
        clone_model.State()
        clone.State()
        assert clone.__StateOK__
        assert_allclose(clone.state_species, clone_model.state_species, rtol=1e-12)
        assert_allclose(clone.state_flux, clone_model.state_flux, rtol=1e-12)

    def test_independent(self, clone_model):
        clone = clone_model.clone()
        par = clone_model.parameters[0]
        orig_value = getattr(clone_model, par)
        clone_model.State()
        orig_flux = clone_model.state_flux.copy()

        setattr(clone, par, 2 * orig_value)
        clone.State()

        assert getattr(clone_model, par) == orig_value
        clone_model.State()
        assert_allclose(clone_model.state_flux, orig_flux, rtol=1e-12)
        assert not np.allclose(clone.state_flux, orig_flux)

    def test_reactions_bound_to_clone(self, clone_model):
        """Reaction objects must refer back to the clone, not the original."""
        clone = clone_model.clone()
        for r in clone.reactions:
            assert getattr(clone, r).mod is clone
