"""
Model export round-trips for ``PysMod``: write the model with ``savePSC`` or
``exportSBML``, load the result again and check that it describes the same
model (same species/reactions/fixed species/parameters) with the same steady
state.

The SBML round-trip may reorder parameters, so names are compared as sets and
steady-state values are matched by name.
"""

import numpy as np
import pytest
from numpy.testing import assert_allclose

import pysces

pytestmark = pytest.mark.model

MODELS = ['linear1', 'branch1', 'moiety1']


@pytest.fixture(params=MODELS)
def export_model(request):
    return request.getfixturevalue(request.param)


def _steady_state(mod):
    """Steady-state species concentrations and fluxes keyed by name."""
    mod.State()
    assert mod.__StateOK__
    species = dict(zip(mod.species, mod.state_species))
    fluxes = dict(zip(mod.reactions, mod.state_flux))
    return species, fluxes


def _assert_same_model(orig, new):
    assert set(new.species) == set(orig.species)
    assert set(new.reactions) == set(orig.reactions)
    assert set(new.fixed_species) == set(orig.fixed_species)
    assert set(new.parameters) == set(orig.parameters)
    for p in orig.parameters:
        assert getattr(new, p) == pytest.approx(getattr(orig, p), rel=1e-12)


def _assert_same_steady_state(orig, new):
    s_orig, j_orig = _steady_state(orig)
    s_new, j_new = _steady_state(new)
    names = sorted(s_orig)
    assert_allclose([s_new[n] for n in names], [s_orig[n] for n in names], rtol=1e-10)
    names = sorted(j_orig)
    assert_allclose([j_new[n] for n in names], [j_orig[n] for n in names], rtol=1e-10)


class TestSavePSC:
    def test_roundtrip(self, export_model, tmp_path):
        export_model.savePSC(filename='roundtrip', directory=str(tmp_path))
        assert (tmp_path / 'roundtrip.psc').exists()

        reloaded = pysces.model('roundtrip.psc', dir=str(tmp_path))
        _assert_same_model(export_model, reloaded)
        # savePSC preserves the declaration order as well
        assert reloaded.species == export_model.species
        assert reloaded.reactions == export_model.reactions
        _assert_same_steady_state(export_model, reloaded)

    @pytest.mark.parametrize('ivalues', [True, False])
    def test_ivalues(self, linear1, tmp_path, ivalues):
        """iValues=True writes initial values, False the current values."""
        linear1.State()  # current species values now differ from the initial ones
        linear1.savePSC(filename='iv', directory=str(tmp_path), iValues=ivalues)
        reloaded = pysces.model('iv.psc', dir=str(tmp_path))
        for i, s in enumerate(linear1.species):
            expected = (
                getattr(linear1, f'{s}_init') if ivalues else linear1.state_species[i]
            )
            assert getattr(reloaded, f'{s}_init') == pytest.approx(expected, rel=1e-10)


@pytest.mark.sbml
class TestExportSBML:
    def test_roundtrip(self, export_model, tmp_path):
        export_model.exportSBML(filename='roundtrip', directory=str(tmp_path))
        assert (tmp_path / 'roundtrip.xml').exists()

        pysces.interface.convertSBML2PSC(
            'roundtrip.xml',
            sbmldir=str(tmp_path),
            pscfile='roundtrip_sbml.psc',
            pscdir=str(tmp_path),
        )
        reloaded = pysces.model('roundtrip_sbml.psc', dir=str(tmp_path))
        _assert_same_model(export_model, reloaded)
        _assert_same_steady_state(export_model, reloaded)
