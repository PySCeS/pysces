"""
Model loading, parsing and copying for ``PysMod``.

Loading: ``LoadFromFile`` (incl. the interactive prompt for a missing file),
``LoadFromString``, ``autoload=False`` + ``ModelLoad``/``doLoad``, ``reLoad``.
Parsing: a small string model exercising the PSC syntax features documented
in ``docs/source/inputfile_doc.rst`` (keywords, comments, functions,
stoichiometric coefficients, irreversible reactions, ``$pool``, multi-line
rate equations).

``clone()`` deep-copies the model. Known bug: when pandas output is enabled
(``custom_datatype = pandas`` in the user config, or ``enableDataPandas(True)``)
the model stores a reference to the ``pandas`` module (``PysMod.__pandas``),
which ``copy.deepcopy`` cannot copy, so ``clone()`` raises ``TypeError``. That
case is marked as a strict xfail until the bug is fixed.

Known bug (strict xfail), found 2026-12-09: loading a model changes the
working directory to ``PyscesModel.CWD``, the working directory when PySCeS
was imported (``output_dir`` with ``change_dir_on_start``): ``ParsePSC`` moves
to a temporary directory and returns to ``CWD`` instead of to where it was.
After ``os.chdir()`` to another directory, the next load silently moves back,
and files written with relative paths end up elsewhere. Loading should leave
the working directory unchanged. (conftest.py patches ``CWD`` to each test's
temporary directory.)
"""

import os

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

import pysces
import pysces.PyscesModel as _PyscesModel

pytestmark = pytest.mark.model

MODELS = ['linear1', 'branch1', 'moiety1']

# A model using most PSC syntax features. The steady state satisfies
# N.v = 0 with N = [[2, -1, 1, 0], [0, 1, -1, -1]] (S1, S2 x R1..R4).
SYNTAX_MODEL = '''
Modelname: syntax_model
Description: PSC syntax features (test)
"""
multi-line
comment
"""
FIX: X0 X3

Function: mm, V, s, K {
V*s/(K + s)
}

R1:
    X0 = {2.0}S1   # reversible, stoichiometric coefficient
    k1*X0 - k2*S1**2

R2:
    S1 > S2
    mm(V2, S1, K2)

R3:
    S2 = X3 + S1
    k3*S2
      - k4*X3*S1

R4:
    S2 > $pool
    k5*sqrt(S2)

k1 = 10.0
k2 = 1.0e-1
V2 = 5.0
K2 = 2.0
k3 = 1.0
k4 = 0.5
k5 = 0.1
X0 = 1.0
X3 = 0.5
S1 = 1.0
S2 = 0.5
'''


@pytest.fixture
def syntax_model(string_model):
    return string_model(SYNTAX_MODEL, name='syntax_model')


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------


class TestLoadFromFile:
    def test_extension_is_optional(self, model_dir):
        mod = pysces.model('pysces_test_linear1', dir=model_dir)
        assert mod.ModelFile == 'pysces_test_linear1.psc'
        assert mod.ModelDir == model_dir

    def test_missing_dir_falls_back_to_model_dir(self, model_dir, tmp_path):
        mod = pysces.model('pysces_test_linear1.psc', dir=str(tmp_path / 'nope'))
        assert mod.ModelDir == model_dir

    def test_missing_file_prompts(self, model_dir, monkeypatch, capsys):
        answers = iter(['pysces_test_linear1'])
        monkeypatch.setattr('builtins.input', lambda prompt='': next(answers))
        mod = pysces.model('does_not_exist.psc', dir=model_dir)
        assert mod.ModelFile == 'pysces_test_linear1.psc'
        out = capsys.readouterr().out
        assert 'You need to specify a valid model file' in out
        assert 'pysces_test_branch1.psc' in out  # available models are listed

    def test_no_autoload(self, model_dir):
        mod = pysces.model('pysces_test_linear1.psc', dir=model_dir, autoload=False)
        assert not hasattr(mod, 'species')
        mod.doLoad()
        assert mod.species == ('s0', 's1', 's2')

    def test_doload_after_autoload_only_informs(self, linear1, capsys):
        linear1.doLoad()
        assert 'automatically loads the model' in capsys.readouterr().out

    @pytest.mark.xfail(strict=True, reason='loading changes the working directory')
    def test_working_directory_unchanged(self, model_dir, tmp_path, monkeypatch):
        work = tmp_path / 'work'
        work.mkdir()
        monkeypatch.chdir(work)
        pysces.model('pysces_test_linear1.psc', dir=model_dir)
        assert os.getcwd() == str(work)


class TestLoadFromString:
    def test_writes_file_to_model_dir(self, syntax_model, model_dir):
        assert syntax_model.ModelFile == 'syntax_model.psc'
        assert syntax_model.ModelDir == os.path.join(model_dir, 'orca')
        assert os.path.exists(os.path.join(model_dir, 'orca', 'syntax_model.psc'))

    def test_same_as_file(self, model_dir, string_model):
        with open(os.path.join(model_dir, 'pysces_test_branch1.psc')) as f:
            from_string = string_model(f.read(), name='branch1_copy')
        from_file = pysces.model('pysces_test_branch1.psc', dir=model_dir)
        assert from_string.species == from_file.species
        assert from_string.reactions == from_file.reactions
        assert_array_equal(from_string.nmatrix, from_file.nmatrix)
        from_string.State()
        from_file.State()
        assert_allclose(from_string.state_flux, from_file.state_flux, rtol=1e-12)


class TestReload:
    def test_reload_resets_parameters(self, linear1):
        orig = linear1.k1
        linear1.k1 = 2 * orig
        linear1.reLoad()
        assert linear1.k1 == orig

    def test_reload_picks_up_file_changes(self, model_dir, tmp_path):
        with open(os.path.join(model_dir, 'pysces_test_linear1.psc')) as f:
            text = f.read()
        (tmp_path / 'edit.psc').write_text(text)
        mod = pysces.model('edit.psc', dir=str(tmp_path))
        (tmp_path / 'edit.psc').write_text(text.replace('k1 = 10.0', 'k1 = 20.0'))
        assert mod.k1 == 10.0
        mod.reLoad()
        assert mod.k1 == 20.0


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------


class TestParsing:
    def test_components(self, syntax_model):
        assert syntax_model.species == ('S1', 'S2')
        assert set(syntax_model.fixed_species) == {'X0', 'X3'}
        assert syntax_model.reactions == ('R1', 'R2', 'R3', 'R4')
        # fixed species are listed among the parameters as well
        assert set(syntax_model.parameters) == {
            'k1', 'k2', 'V2', 'K2', 'k3', 'k4', 'k5', 'X0', 'X3',
        }  # fmt: skip

    def test_keywords(self, syntax_model):
        kw = syntax_model.__KeyWords__
        assert kw['Modelname'] == 'syntax_model'
        assert kw['Description'] == 'PSC syntax features (test)'
        # defaults when not given
        assert kw['Species_In_Conc'] is True
        assert kw['Output_In_Conc'] is True

    def test_initial_values(self, syntax_model):
        assert syntax_model.k2 == 0.1  # scientific notation
        assert syntax_model.S1 == syntax_model.S1_init == 1.0
        assert syntax_model.X3 == 0.5

    def test_stoichiometry(self, syntax_model):
        N = syntax_model.Nmatrix
        assert N.row == ['S1', 'S2']
        assert N.col == ['R1', 'R2', 'R3', 'R4']
        # {2.0} coefficient, S1 as a product of R3, $pool contributes nothing
        assert_array_equal(N.array, [[2, -1, 1, 0], [0, 1, -1, -1]])

    def test_reversibility(self, syntax_model):
        types = {r: syntax_model.__nDict__[r]['Type'] for r in syntax_model.reactions}
        assert types == {'R1': 'Rever', 'R2': 'Irrev', 'R3': 'Rever', 'R4': 'Irrev'}

    def test_function_definition(self, syntax_model):
        assert syntax_model.__functions__['mm']['args'] == ['V', 's', 'K']
        # R2 = mm(V2, S1, K2) at the initial values
        assert syntax_model.R2() == pytest.approx(5.0 * 1.0 / (2.0 + 1.0))

    def test_rate_equations(self, syntax_model):
        m = syntax_model
        assert m.R1() == pytest.approx(10.0 * 1.0 - 0.1 * 1.0**2)
        # multi-line rate equation
        assert m.R3() == pytest.approx(1.0 * 0.5 - 0.5 * 0.5 * 1.0)
        assert m.R4() == pytest.approx(0.1 * np.sqrt(0.5))

    def test_steady_state(self, syntax_model):
        syntax_model.State()
        assert syntax_model.__StateOK__
        N = syntax_model.Nmatrix.array
        assert_allclose(N @ syntax_model.state_flux, 0.0, atol=1e-10)

    def test_fix_position_is_free(self, string_model):
        """FIX: may appear after the reactions."""
        text = SYNTAX_MODEL.replace('FIX: X0 X3\n', '') + '\nFIX: X0 X3\n'
        mod = string_model(text, name='fix_last')
        assert set(mod.fixed_species) == {'X0', 'X3'}
        assert mod.species == ('S1', 'S2')


class TestParseErrors:
    @pytest.mark.parametrize(
        'old, new',
        [
            pytest.param('S1 > S2', 'S1 >> S2', id='bad-arrow'),
            pytest.param('k1*X0 - k2', 'k1*(X0 - k2', id='unbalanced-bracket'),
        ],
    )
    def test_syntax_error_raises(self, string_model, old, new):
        with pytest.raises(AssertionError, match='Input File Error'):
            string_model(SYNTAX_MODEL.replace(old, new), name='bad')

    def test_uninitialised_parameter_warns(self, string_model, capsys):
        mod = string_model(SYNTAX_MODEL.replace('k5 = 0.1\n', ''), name='no_k5')
        assert 'parameter "k5"  has not been initialised' in capsys.readouterr().out
        assert mod.k5 is None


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
