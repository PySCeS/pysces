"""
Smoke tests for the ``PysMod`` text output methods: ``show*``, ``showModel``
and ``Write_array``/``Write_array_latex``/``Write_array_html``.

Every ``show*`` method writes either to the screen (checked with ``capsys``) or
to an open file object (a ``StringIO`` here). The tests check that output is
produced and that it mentions the expected species/reactions/parameters; the
numbers themselves are covered by the regression and invariant tests.

Known bugs (strict xfails until fixed):

- ``showRate`` always raises ``NameError`` (it uses an undefined ``r`` and
  deletes an undefined ``s``).
- ``showEigen(File=...)`` calls ``scipy.io.write_array``, which SciPy removed.
- ``showState`` before any ``State()`` raises ``TypeError`` instead of printing
  "No valid steady state found": ``__StateOK__`` is initialised to ``True``.
- ``showModifiers(File=...)`` only writes to the file when at least one
  reaction has no modifiers.
- ``showModel(filename=..., skipcheck=1)`` raises ``UnboundLocalError``.
- ``showCC`` and ``showEigen`` before the analysis has been run raise
  ``AttributeError``; like ``showEvar``/``showEpar`` they should print a hint
  to run ``EvalCC()``/``doMca()`` or ``EvalEigen()`` first.
"""

import builtins
import io

import numpy as np
import pytest

import pysces
from pysces.tests.test_model_output import (
    _assert_same_model,
    _assert_same_steady_state,
)

pytestmark = pytest.mark.model

MODELS = ['linear1', 'branch1', 'moiety1']

# methods that work on any analysed model, screen and file
SHOW_METHODS = [
    'showConserved',
    'showFluxRelationships',
    'showEvar',
    'showEpar',
    'showElas',
    'showCC',
    'showEigen',
    'showSpecies',
    'showSpeciesI',
    'showSpeciesFixed',
    'showPar',
    'showModifiers',
    'showState',
    'showRate',
    'showRateEq',
    'showODE',
    'showODEr',
    'showN',
    'showNr',
    'showK',
    'showL',
]

KNOWN_BROKEN = {
    ('showRate', 'screen'): (NameError, 'showRate uses an undefined variable r'),
    ('showRate', 'file'): (NameError, 'showRate uses an undefined variable r'),
    ('showEigen', 'file'): (AttributeError, 'scipy.io.write_array was removed'),
}

# every reaction has a species modifier (R2 by the fixed X0)
ALL_MODIFIED = """
FIX: X0 X1
R1:
    X0 = S1
    k1*X0/(1 + S2)
R2:
    S1 = S2
    k2*S1*X0
R3:
    S2 = X1
    k3*S2*S1
X0 = 1
X1 = 0
S1 = 1
S2 = 1
k1 = 1
k2 = 1
k3 = 1
"""

# R1 is modified by S2, R2 and R3 have no modifiers
SOME_MODIFIED = """
FIX: X0 X1
R1:
    X0 = S1
    k1*X0/(1 + S2)
R2:
    S1 = S2
    k2*S1
R3:
    S2 = X1
    k3*S2
X0 = 1
X1 = 0
S1 = 1
S2 = 1
k1 = 1
k2 = 1
k3 = 1
"""


def _analyse(mod):
    mod.doMca()
    mod.EvalEigen()
    return mod


@pytest.fixture(params=MODELS)
def analysed(request):
    return _analyse(request.getfixturevalue(request.param))


def _call(mod, method, target, capsys, **kwargs):
    """Call ``mod.method`` on screen or file; return the text it produced."""
    capsys.readouterr()
    if target == 'screen':
        getattr(mod, method)(**kwargs)
        return capsys.readouterr().out
    buf = io.StringIO()
    getattr(mod, method)(File=buf, **kwargs)
    return buf.getvalue()


def _params(target):
    out = []
    for m in SHOW_METHODS:
        if (m, target) in KNOWN_BROKEN:
            exc, reason = KNOWN_BROKEN[(m, target)]
            mark = pytest.mark.xfail(raises=exc, strict=True, reason=reason)
            out.append(pytest.param(m, marks=mark))
        else:
            out.append(m)
    return out


class TestShowSmoke:
    @pytest.mark.parametrize('method', _params('screen'))
    def test_screen(self, analysed, method, capsys):
        assert _call(analysed, method, 'screen', capsys).strip()

    @pytest.mark.parametrize('method', _params('file'))
    def test_file(self, analysed, method, capsys):
        assert _call(analysed, method, 'file', capsys).strip()


class TestShowContent:
    @pytest.mark.parametrize('target', ['screen', 'file'])
    def test_species(self, analysed, target, capsys):
        text = _call(analysed, 'showSpecies', target, capsys)
        for s in analysed.species:
            assert f'{s} = ' in text

    @pytest.mark.parametrize('target', ['screen', 'file'])
    def test_species_initial(self, analysed, target, capsys):
        text = _call(analysed, 'showSpeciesI', target, capsys)
        for s in analysed.species:
            assert f'{s}_init' in text or f'{s} = ' in text

    @pytest.mark.parametrize('target', ['screen', 'file'])
    def test_fixed_species(self, analysed, target, capsys):
        text = _call(analysed, 'showSpeciesFixed', target, capsys)
        for s in analysed.fixed_species:
            assert s in text

    @pytest.mark.parametrize('target', ['screen', 'file'])
    def test_parameters(self, analysed, target, capsys):
        text = _call(analysed, 'showPar', target, capsys)
        for p in analysed.parameters:
            assert p in text

    @pytest.mark.parametrize('target', ['screen', 'file'])
    def test_state(self, analysed, target, capsys):
        text = _call(analysed, 'showState', target, capsys)
        for s in analysed.species:
            assert f'{s}_ss = ' in text
        for r in analysed.reactions:
            assert f'J_{r} = ' in text
        assert 'No valid steady state' not in text

    def test_state_failed(self, linear1, capsys):
        linear1.State()
        linear1.__StateOK__ = False
        text = _call(linear1, 'showState', 'file', capsys)
        assert 'No valid steady state found' in text

    @pytest.mark.xfail(
        raises=TypeError, strict=True, reason='__StateOK__ is initialised True'
    )
    def test_state_before_state(self, linear1, capsys):
        text = _call(linear1, 'showState', 'file', capsys)
        assert 'No valid steady state found' in text

    @pytest.mark.parametrize('target', ['screen', 'file'])
    def test_rate_equations(self, analysed, target, capsys):
        text = _call(analysed, 'showRateEq', target, capsys)
        for r in analysed.reactions:
            assert r in text

    @pytest.mark.parametrize('target', ['screen', 'file'])
    def test_odes(self, analysed, target, capsys):
        text = _call(analysed, 'showODE', target, capsys)
        for s in analysed.species:
            assert s in text

    @pytest.mark.parametrize('method', ['showN', 'showNr', 'showK', 'showL'])
    def test_matrices_label_species_or_reactions(self, analysed, method, capsys):
        text = _call(analysed, method, 'file', capsys)
        assert any(s in text for s in analysed.species + analysed.reactions)

    @pytest.mark.parametrize('target', ['screen', 'file'])
    def test_conserved_with_moiety(self, moiety1, target, capsys):
        text = _call(moiety1, 'showConserved', target, capsys)
        assert ' = ' in text
        assert moiety1.conserved_sums in text
        assert 'No moiety conservation' not in text

    def test_conserved_without_moiety(self, linear1, capsys):
        text = _call(linear1, 'showConserved', 'screen', capsys)
        assert 'No moiety conservation' in text

    def test_conserved_screenwrite_off(self, moiety1, capsys):
        capsys.readouterr()
        moiety1.showConserved(screenwrite=0)
        assert capsys.readouterr().out == ''
        assert ' = ' in moiety1.conserved_sums

    def test_eigen_stability(self, analysed, capsys):
        text = _call(analysed, 'showEigen', 'screen', capsys)
        assert 'Max real part' in text


class TestShowMCASettings:
    """``mode_mca_scaled`` and ``mca_ccall_altout`` change the LaTeX output."""

    @pytest.mark.parametrize('scaled', [1, 0])
    def test_elasticities(self, linear1, scaled, capsys):
        linear1.__settings__['mode_mca_scaled'] = scaled
        _analyse(linear1)
        text = _call(linear1, 'showElas', 'file', capsys)
        prefix = '\\ec{' if scaled else '\\uec{'
        assert prefix in text
        if scaled:
            assert '\\uec{' not in text

    @pytest.mark.parametrize('altout', [0, 1])
    @pytest.mark.parametrize('scaled', [1, 0])
    def test_control_coefficients(self, linear1, scaled, altout, capsys):
        linear1.__settings__['mode_mca_scaled'] = scaled
        linear1.__settings__['mca_ccall_altout'] = altout
        _analyse(linear1)
        text = _call(linear1, 'showCC', 'file', capsys)
        prefix = '\\cc{' if scaled else '\\ucc{'
        assert prefix in text
        for r in linear1.reactions:
            assert r in text

    def test_number_format(self, linear1, capsys):
        linear1.State()
        linear1.__settings__['mode_number_format'] = '%.7f'
        text = _call(linear1, 'showState', 'file', capsys)
        value = linear1.state_species[0]
        assert f'{linear1.species[0]}_ss = {value:.7f}' in text

    def test_elasticities_before_eval(self, linear1, capsys):
        text = _call(linear1, 'showEvar', 'file', capsys)
        assert 'run EvalEvar()' in text
        text = _call(linear1, 'showEpar', 'file', capsys)
        assert 'run EvalEpar()' in text

    @pytest.mark.xfail(
        raises=AttributeError,
        strict=True,
        reason='showCC/showEigen raise AttributeError instead of printing a hint',
    )
    @pytest.mark.parametrize('target', ['screen', 'file'])
    @pytest.mark.parametrize(
        'method, hints',
        [('showCC', ('EvalCC()', 'doMca()')), ('showEigen', ('EvalEigen()',))],
    )
    def test_before_analysis_gives_hint(self, linear1, method, hints, target, capsys):
        # like showEvar/showEpar: tell the user which analysis to run first
        text = _call(linear1, method, target, capsys)
        assert any(h in text for h in hints)


class TestShowModifiers:
    @pytest.mark.parametrize('target', ['screen', 'file'])
    def test_some_modified(self, string_model, target, capsys):
        mod = string_model(SOME_MODIFIED)
        text = _call(mod, 'showModifiers', target, capsys)
        assert 'R1 has modifier: S2' in text
        assert 'R2' in text and 'R3' in text

    def test_all_modified_screen(self, string_model, capsys):
        mod = string_model(ALL_MODIFIED)
        text = _call(mod, 'showModifiers', 'screen', capsys)
        for r in ['R1', 'R2', 'R3']:
            assert f'{r} has modifier' in text

    @pytest.mark.xfail(
        strict=True, reason='file output is only written if a reaction has no modifiers'
    )
    def test_all_modified_file(self, string_model, capsys):
        mod = string_model(ALL_MODIFIED)
        text = _call(mod, 'showModifiers', 'file', capsys)
        for r in ['R1', 'R2', 'R3']:
            assert f'{r} has modifier' in text


class TestShowModel:
    def test_screen(self, analysed, capsys):
        capsys.readouterr()
        analysed.showModel()
        text = capsys.readouterr().out
        for r in analysed.reactions:
            assert r in text
        for p in analysed.parameters:
            assert p in text

    def test_buffer(self, analysed, capsys):
        buf = io.StringIO()
        analysed.showModel(filename=buf)
        text = buf.getvalue()
        assert text.startswith('# PySCeS')
        if analysed.fixed_species:
            assert 'FIX: ' in text
        assert not buf.closed

    def test_file_roundtrip(self, analysed, tmp_path):
        analysed.showModel(filename='shown', filepath=str(tmp_path))
        assert (tmp_path / 'shown.psc').exists()
        reloaded = pysces.model('shown.psc', dir=str(tmp_path))
        # the reloaded model may order species/reactions differently
        _assert_same_model(analysed, reloaded)
        _assert_same_steady_state(analysed, reloaded)

    @pytest.mark.parametrize('answer', ['y', ''])
    def test_overwrite_prompt(self, linear1, tmp_path, monkeypatch, answer):
        target = tmp_path / 'shown.psc'
        target.write_text('old')
        monkeypatch.setattr(builtins, 'input', lambda prompt='': answer)
        linear1.showModel(filename='shown', filepath=str(tmp_path))
        assert target.read_text().startswith('# PySCeS')

    def test_overwrite_prompt_new_name(self, linear1, tmp_path, monkeypatch):
        target = tmp_path / 'shown.psc'
        target.write_text('old')
        answers = iter(['n', 'other'])
        monkeypatch.setattr(builtins, 'input', lambda prompt='': next(answers))
        linear1.showModel(filename='shown', filepath=str(tmp_path))
        assert target.read_text() == 'old'
        assert (tmp_path / 'other.psc').read_text().startswith('# PySCeS')

    @pytest.mark.xfail(
        raises=UnboundLocalError, strict=True, reason='filex is never set'
    )
    def test_skipcheck(self, linear1, tmp_path):
        linear1.showModel(filename='shown', filepath=str(tmp_path), skipcheck=1)
        assert (tmp_path / 'shown.psc').exists()


ARRAY = np.array([[0.5, -1.25, 2.0], [3.0, 4.5, -5.75]])
ROWS = ['a', 'b']
COLS = ['x', 'y', 'z']
WRITERS = ['Write_array', 'Write_array_latex', 'Write_array_html']


class TestWriteArray:
    @pytest.mark.parametrize('writer', WRITERS)
    def test_labels_and_values(self, linear1, writer):
        buf = io.StringIO()
        getattr(linear1, writer)(ARRAY, File=buf, Row=ROWS, Col=COLS)
        text = buf.getvalue()
        for label in ROWS + COLS:
            assert label in text
        assert '5.75' in text and '1.25' in text

    @pytest.mark.parametrize('writer', WRITERS)
    def test_no_labels(self, linear1, writer):
        buf = io.StringIO()
        getattr(linear1, writer)(ARRAY, File=buf)
        assert '5.75' in buf.getvalue()

    @pytest.mark.parametrize('writer', WRITERS)
    def test_list_input(self, linear1, writer):
        buf = io.StringIO()
        getattr(linear1, writer)(ARRAY.tolist(), File=buf)
        assert '5.75' in buf.getvalue()

    @pytest.mark.parametrize('writer', WRITERS)
    def test_vector(self, linear1, writer):
        buf = io.StringIO()
        getattr(linear1, writer)(np.array([1.5, 2.5]), File=buf)
        text = buf.getvalue()
        assert '1.5' in text and '2.5' in text

    @pytest.mark.parametrize('writer', WRITERS)
    def test_no_file_writes_nothing(self, linear1, writer, tmp_path, capsys):
        before = sorted(p.name for p in tmp_path.rglob('*'))
        getattr(linear1, writer)(ARRAY)
        assert sorted(p.name for p in tmp_path.rglob('*')) == before

    @pytest.mark.parametrize('writer', WRITERS)
    @pytest.mark.parametrize('bad', ['Row', 'Col'])
    def test_label_length_mismatch(self, linear1, writer, bad):
        kwargs = {'Row': ROWS, 'Col': COLS}
        kwargs[bad] = kwargs[bad][:-1]
        with pytest.raises(AssertionError):
            getattr(linear1, writer)(ARRAY, File=io.StringIO(), **kwargs)

    @pytest.mark.parametrize('writer', WRITERS)
    def test_close_file(self, linear1, writer):
        buf = io.StringIO()
        getattr(linear1, writer)(ARRAY, File=buf, close_file=1)
        assert buf.closed

    def test_csv_separator(self, linear1):
        buf = io.StringIO()
        linear1.Write_array(ARRAY, File=buf, separator=',')
        rows = [l for l in buf.getvalue().splitlines() if l and not l.startswith('#')]
        assert len(rows) == 2
        values = [[float(v) for v in r.split(',')] for r in rows]
        np.testing.assert_allclose(values, ARRAY)

    @pytest.mark.parametrize('header', [1, 0])
    def test_header_setting(self, linear1, header):
        linear1.__settings__['write_array_header'] = header
        linear1.__settings__['write_array_spacer'] = header
        buf = io.StringIO()
        linear1.Write_array(ARRAY, File=buf)
        assert ('## Write_array_' in buf.getvalue()) is bool(header)

    def test_latex_environment(self, linear1):
        buf = io.StringIO()
        linear1.Write_array_latex(ARRAY, File=buf, Row=ROWS, Col=COLS)
        text = buf.getvalue()
        assert '\\begin{array}' in text and '\\end{array}' in text

    @pytest.mark.parametrize('header', [1, 0])
    @pytest.mark.parametrize('footer', [1, 0])
    def test_html_header_footer(self, linear1, header, footer):
        linear1.__settings__['write_array_html_header'] = header
        linear1.__settings__['write_array_html_footer'] = footer
        buf = io.StringIO()
        linear1.Write_array_html(ARRAY, File=buf, Row=ROWS, Col=COLS, name='tbl')
        text = buf.getvalue()
        assert '<table' in text and '</table>' in text
        assert 'tbl' in text
        assert ('<html>' in text) is bool(header)
        assert ('</html>' in text) is bool(footer)
