"""
The PSC parser in ``PyscesParse.py`` (``PySCeSParser``).

Most tests call ``PySCeSParser.ParsePSC`` directly on a small PSC file in
``tmp_path`` and check the dictionaries and lists it builds (``nDict``,
``sDict``, ``pDict``, ``uDict``, ``KeyWords``, ``compartments``, rules,
functions, the CBM blocks). Where a parser result only matters once the model
is built, the test loads a ``PysMod``. Event parsing is tested in
``test_model_events.py``; general loading in ``test_model_load.py``.

Function names in expressions follow MathML: ``ln`` is the natural log and
``log`` the base-10 log (MathML ``<log/>`` without ``<logbase>``).
``numpy.*`` and ``operator.*`` names are passed through unchanged; SBML import
writes ``numpy.log`` for ``<ln/>``. (``docs/source/inputfile_doc.rst`` wrongly
says ``log`` is the natural log.)

Not tested: ``p_nameinname`` and ``p_inequalities_symb`` (no input reaches
them) and ``PySCeSParser.SymbolReplacements`` (nothing sets it).

Known bugs (strict xfails until fixed), user decisions 2026-12-08:

1. ``KeywordCheck(inputarr, bad=[])`` has a mutable default argument. After
   one model with a reserved name (e.g. ``sim_end = 3``) every later model
   load in the session fails with the same keyword error. Each load should be
   checked on its own.
2. A ``Compartment:`` line with four fields raises ``UnboundLocalError``. The
   docs only describe three fields; it should be a clear error.
3. ``Species_In_Conc``/``Output_In_Conc``: ``FALSE`` is ignored (typo in
   ``BOOLEANFALSE``) and any invalid value silently falls back to ``True``.
   ``FALSE`` should work and an invalid value should be a clear error.
4. An illegal character is dropped silently when the rest still parses
   (``LexOK`` is never checked), and every lexer error is recorded twice.
   Loading should fail with ``Input File Error``.
5. The constants ``notanumber``, ``exponentiale``, ``infinity`` and
   ``numpy.e``/``numpy.inf``/``numpy.nan`` are taken for uninitialised
   parameters (only ``pi`` works). ``infinity`` maps to ``numpy.Infinity``,
   which NumPy 2 removed. They should work as constants.
6. ``root(<degree>, <expr>)`` with a degree that is not a number raises a bare
   ``ValueError`` from the parser; it should be a clear error.
7. Leftover debug output: a stray ``<`` prints ``t LexToken(...)`` and an
   ``ObjectiveFunctions`` block prints its raw lines.
8. ``_TIME_`` in a rate equation is also taken for an uninitialised
   parameter (load warning, listed in ``mod.parameters``), although
   simulations are correct. User decision 2026-12-09 (replaces the earlier
   "clear load error"): time in rate equations is supported, as in SBML.
   ``State()`` on such a model raises ``TypeError`` before any simulation,
   and after one silently uses the last simulation time; it should raise a
   clear error (no steady state for time-dependent rates).
9. A parameter initialised with an expression of other symbols
   (``k3 = k1*2``) prints ``Initialisation error`` and becomes ``None``. It
   should be a clear load error pointing to initial assignments (``!I``).
   Numeric expressions (``k3 = 2*3.0 + 1``) are fine.

Not a bug (user decision): ``fixed_species`` lists the ``FIX:`` names in
reverse order (the grammar is right-recursive); the order does not matter.
"""

import os
import textwrap

import numpy as np
import pytest

from pysces.PyscesParse import PySCeSParser

pytestmark = pytest.mark.basic

# X0 -> S1 -> (sink), with v1 = k1*X0 and v2 = k2*S1.
BASE = '''
FIX: X0
R1:
    X0 > S1
    k1*X0
R2:
    S1 > $pool
    k2*S1
X0 = 1.0
S1 = 1.0
k1 = 1.0
k2 = 2.0
'''


@pytest.fixture
def parse(tmp_path):
    """Parse a PSC string with a new ``PySCeSParser``; returns the parser."""

    def _parse(text, name='model.psc', **kwargs):
        (tmp_path / name).write_text(textwrap.dedent(text))
        p = PySCeSParser(**kwargs)
        p.ParsePSC(name, str(tmp_path), str(tmp_path))
        return p

    return _parse


@pytest.fixture
def fresh_keyword_default(monkeypatch):
    """Give ``KeywordCheck`` a new default list for this test only.

    Works around bug 1 so that loading a model with a reserved name does not
    break every later model load in the test session.
    """
    monkeypatch.setattr(PySCeSParser.KeywordCheck, '__defaults__', ([],))


def base_with(old, new):
    assert old in BASE
    return BASE.replace(old, new)


# ---------------------------------------------------------------------------
# Reactions, species and parameters
# ---------------------------------------------------------------------------


class TestNetwork:
    def test_lists(self, parse):
        p = parse(BASE)
        assert p.reactions == ['R1', 'R2']
        assert p.species == ['S1']
        assert p.fixed_species == ['X0']
        # fixed species count as parameters
        assert p.parameters == ['X0', 'k1', 'k2']

    def test_reaction_dict(self, parse):
        r1 = parse(BASE).nDict['R1']
        assert r1['name'] == 'R1'
        assert r1['Reagents'] == {'self.X0': -1.0, 'self.S1': 1.0}
        assert r1['Type'] == 'Irrev'
        assert r1['RateEq'] == 'self.k1*self.X0'
        assert r1['Params'] == ['self.k1', 'self.X0']
        assert r1['Modifiers'] == []
        assert r1['compartment'] is None

    def test_species_and_parameter_dicts(self, parse):
        p = parse(BASE)
        assert p.sDict == {
            'X0': {'name': 'X0', 'initial': 1.0, 'compartment': None,
                   'fixed': True, 'isamount': False},
            'S1': {'name': 'S1', 'initial': 1.0, 'compartment': None,
                   'fixed': False, 'isamount': False},
        }  # fmt: skip
        assert p.pDict == {
            'k1': {'name': 'k1', 'initial': 1.0},
            'k2': {'name': 'k2', 'initial': 2.0},
        }

    def test_reversible(self, parse):
        p = parse(base_with('X0 > S1', 'X0 = S1'))
        assert p.nDict['R1']['Type'] == 'Rever'

    def test_several_fixed_species(self, parse):
        p = parse(base_with('FIX: X0', 'FIX: X0 Xb').replace('k1*X0', 'k1*X0*Xb'))
        # the order is not meaningful (currently the reverse of the FIX: line)
        assert set(p.fixed_species) == {'X0', 'Xb'}

    @pytest.mark.parametrize(
        'eq, reagents',
        [
            pytest.param('X0 > {2}S1', {'self.X0': -1.0, 'self.S1': 2.0}, id='int'),
            pytest.param('X0 > {0.5}S1', {'self.X0': -1.0, 'self.S1': 0.5}, id='dec'),
            pytest.param(
                'X0 > {1.5e-1}S1', {'self.X0': -1.0, 'self.S1': 0.15}, id='exp'
            ),
            pytest.param(
                'X0 + X0 > S1', {'self.X0': -2.0, 'self.S1': 1.0}, id='summed'
            ),
            pytest.param(
                'X0 + S1 > {3}S1', {'self.X0': -1.0, 'self.S1': 2.0}, id='net'
            ),
        ],
    )
    def test_stoichiometric_coefficients(self, parse, eq, reagents):
        assert parse(base_with('X0 > S1', eq)).nDict['R1']['Reagents'] == reagents

    def test_net_zero_reagent_dropped(self, parse):
        p = parse(base_with('X0 > S1', 'X0 + S1 > S1 + S2') + 'S2 = 0.0\n')
        r1 = p.nDict['R1']
        assert r1['Reagents'] == {'self.X0': -1.0, 'self.S2': 1.0}
        # the reaction as written is kept
        assert r1['AllReagents'] == [
            ('self.X0', -1.0), ('self.S1', -1.0), ('self.S1', 1.0), ('self.S2', 1.0),
        ]  # fmt: skip

    def test_source_pool(self, parse):
        p = parse(base_with('X0 > S1', '$pool > S1').replace('FIX: X0\n', ''))
        assert p.nDict['R1']['Reagents'] == {'self.S1': 1.0}
        assert p.species == ['S1']

    def test_modifiers(self, parse):
        text = base_with('k2*S1', 'k2*S1*X0/(1 + S2)') + (
            'R3:\n    S1 > S2\n    k1*S1\nS2 = 0.0\n'
        )
        p = parse(text)
        r2 = p.nDict['R2']
        assert r2['Modifiers'] == ['self.S2', 'self.X0']  # variable, then fixed
        assert r2['Params'] == ['self.k2', 'self.X0']  # species removed
        assert p.modifiers == [('R1', ()), ('R2', ('S2', 'X0')), ('R3', ())]

    def test_numeric_expression_initialisation(self, parse):
        p = parse(BASE + 'k3 = 2*3.0 + 1\n')
        assert p.pDict['k3']['initial'] == 7.0

    def test_reuse_starts_fresh(self, tmp_path):
        """ParsePSC clears all results first (PysMod shares one parser)."""
        p = PySCeSParser()
        (tmp_path / 'a.psc').write_text(BASE + 'Modelname: first\nka = 1.0\n')
        (tmp_path / 'b.psc').write_text(base_with('R2:', 'R9:'))
        p.ParsePSC('a.psc', str(tmp_path), str(tmp_path))
        p.ParsePSC('b.psc', str(tmp_path), str(tmp_path))
        assert p.reactions == ['R1', 'R9']
        assert 'ka' not in p.pDict
        assert p.KeyWords['Modelname'] is None


class TestMessages:
    def test_no_fixed_species(self, parse, capsys):
        parse(base_with('FIX: X0\n', '').replace('X0 = 1.0\n', 'k0 = 1.0\n'))
        assert 'Info: No reagents have been fixed' in capsys.readouterr().out

    def test_fixed_species_not_in_reaction(self, parse, capsys):
        parse(base_with('FIX: X0', 'FIX: X0 X9'))
        out = capsys.readouterr().out
        assert 'species "X9" (fixed) does not occur in any reaction' in out
        assert 'species "X9" (fixed) has not been initialised' in out

    def test_uninitialised(self, parse, capsys):
        p = parse(base_with('k2 = 2.0\n', '').replace('S1 = 1.0\n', ''))
        out = capsys.readouterr().out
        assert 'R2 parameter "k2"  has not been initialised' in out
        assert 'species "S1" has not been initialised' in out
        assert p.pDict['k2'] == {'name': 'k2', 'initial': None}
        assert p.sDict['S1']['initial'] is None

    def test_unused_parameter(self, parse, capsys):
        parse(BASE + 'k9 = 1.0\n')
        out = capsys.readouterr().out
        assert '"k9" has been initialised but does not occur in a rate equation' in out


# ---------------------------------------------------------------------------
# Keywords, units, compartments
# ---------------------------------------------------------------------------


class TestKeywords:
    def test_defaults(self, parse):
        assert parse(BASE).KeyWords == {
            'Modelname': None,
            'Description': None,
            'Species_In_Conc': None,
            'Output_In_Conc': None,
            'ModelType': None,
        }

    def test_text_keywords(self, parse):
        kw = parse(
            'Modelname: mymodel\nDescription: a test model (v2)\n'
            'ModelType: Stochastic, Deterministic\n' + BASE
        ).KeyWords
        assert kw['Modelname'] == 'mymodel'
        assert kw['Description'] == 'a test model (v2)'
        assert kw['ModelType'] == 'Stochastic, Deterministic'

    @pytest.mark.parametrize(
        'value, expected',
        [
            ('True', True),
            ('true', True),
            ('TRUE', True),
            ('False', False),
            ('false', False),
            pytest.param(
                'FALSE',
                False,
                marks=pytest.mark.xfail(
                    strict=True, reason='bug 3: FALSE missing from BOOLEANFALSE'
                ),
            ),
        ],
    )
    @pytest.mark.parametrize('keyword', ['Species_In_Conc', 'Output_In_Conc'])
    def test_boolean_keywords(self, parse, keyword, value, expected):
        kw = parse(f'{keyword}: {value}\n' + BASE).KeyWords
        assert kw[keyword] is expected

    @pytest.mark.model
    @pytest.mark.xfail(
        strict=True, reason='bug 3: invalid value silently becomes the default'
    )
    def test_invalid_boolean_keyword_raises(self, string_model):
        with pytest.raises((ValueError, AssertionError), match='Species_In_Conc'):
            string_model('Species_In_Conc: maybe\n' + BASE, name='bad_bool')

    def test_multiline_and_hash_comments(self, parse):
        p = parse('"""\nR9: X0 > S9\n"""\n# R8: X0 > S8\n' + BASE)
        assert p.reactions == ['R1', 'R2']


class TestUnits:
    def test_defaults(self, parse):
        u = parse(BASE).uDict
        assert u['volume'] == {
            'exponent': 1,
            'multiplier': 1.0,
            'scale': 0,
            'kind': 'litre',
        }
        assert u['area']['exponent'] == 2
        assert set(u) == {'substance', 'volume', 'time', 'length', 'area'}

    def test_definitions(self, parse):
        u = parse(
            'UnitVolume: litre, 1.0, -3, 1\nUnitTime: second, 60, 0, 1\n'
            'UnitArea: metre, 1, -6, 2\n' + BASE
        ).uDict
        assert u['volume'] == {
            'multiplier': 1.0,
            'scale': -3.0,
            'exponent': 1.0,
            'kind': 'litre',
        }
        assert u['time'] == {
            'multiplier': 60.0,
            'scale': 0.0,
            'exponent': 1.0,
            'kind': 'second',
        }
        assert u['area'] == {
            'multiplier': 1.0,
            'scale': -6.0,
            'exponent': 2.0,
            'kind': 'metre',
        }
        assert u['substance']['kind'] == 'mole'  # untouched


class TestCompartments:
    def test_definition(self, parse):
        p = parse('Compartment: Cell, 2.0, 3\nCompartment: Memb, 1.5, 2\n' + BASE)
        assert p.compartments == {
            'Cell': {'name': 'Cell', 'size': 2.0, 'dimensions': 3,
                     'compartment': None, 'area': None},
            'Memb': {'name': 'Memb', 'size': 1.5, 'dimensions': 2,
                     'compartment': None, 'area': None},
        }  # fmt: skip

    def test_locations(self, parse):
        text = 'Compartment: Cell, 2.0, 3\n' + base_with('R1:', 'R1@Cell:').replace(
            'S1 = 1.0', 'S1@Cell = 1.0'
        )
        p = parse(text)
        assert p.InDict == {'R1': 'Cell', 'S1': 'Cell'}
        assert p.nDict['R1']['compartment'] == 'Cell'
        assert p.nDict['R2']['compartment'] is None
        assert p.sDict['S1']['compartment'] == 'Cell'
        assert p.sDict['X0']['compartment'] is None
        # the compartment size is not an uninitialised parameter
        assert 'Cell' not in p.pDict

    @pytest.mark.xfail(
        raises=UnboundLocalError,
        strict=True,
        reason='bug 2: four-field Compartment line',
    )
    def test_four_fields_raise_clear_error(self, parse):
        with pytest.raises((ValueError, AssertionError), match='Compartment'):
            parse('Compartment: Memb, 2.0, 2, 1.5\n' + BASE)


# ---------------------------------------------------------------------------
# Functions, rules and other blocks
# ---------------------------------------------------------------------------


class TestBlocks:
    def test_function(self, parse):
        p = parse(BASE + 'Function: mm, V, s, K {\nV*s/(K + s)\n}\n')
        assert p.Functions == {
            'mm': {'name': 'mm', 'args': ['V', 's', 'K'], 'formula': 'V*s/(K + s)'}
        }

    def test_rate_rule(self, parse):
        p = parse(BASE + 'RateRule: k1 {\n  k2*0.1\n}\n')
        assert p.AssignmentRules == {
            'k1': {'name': 'k1', 'formula': 'k2*0.1', 'type': 'rate'}
        }

    def test_bang_lines(self, parse, capsys):
        p = parse(
            BASE + 'k3 = 0.0\n!F k3 = k1*2\n!U k4 = k1 + 1\n!I k5 = "abc"\n!T k6 = 1\n'
        )
        assert p.AssignmentRules == {
            'k3': {'name': 'k3', 'formula': 'k1*2', 'type': 'assignment'}
        }
        assert p.ForceFunc == 'k3 = k1*2\n'
        assert p.UserFuncs == {
            'k4': {'name': 'k4', 'formula': 'k1 + 1', 'type': 'userfuncs'}
        }
        assert p.UserFunc == 'k4 = k1 + 1\n'
        assert p.ModelInit == {'k5': 'abc'}  # quotes removed
        assert p.InitFunc == 'k5 = "abc"\n'
        # !T (time functions) is deprecated but still accepted
        assert p.TimeFunc == 'k6 = 1\n'
        assert p.ParseOK and p.LexOK

    def test_crlf_line_endings(self, tmp_path):
        text = (BASE + '!F k3 = k1*2\nk3 = 0.0\n').replace('\n', '\r\n')
        (tmp_path / 'crlf.psc').write_bytes(text.encode())
        p = PySCeSParser()
        p.ParsePSC('crlf.psc', str(tmp_path), str(tmp_path))
        assert p.species == ['S1']
        assert p.nDict['R1']['RateEq'] == 'self.k1*self.X0'
        if os.sys.platform != 'win32':
            assert p.ForceFunc == 'k3 = k1*2\n'


OBJFUNC = '''
ObjectiveFunctions: obj1 {
obj1 : maximize : R1
obj2 : minimize : R2
}
'''


class TestCBMBlocks:
    def test_objective_functions(self, parse):
        p = parse(BASE + OBJFUNC)
        assert p.cbm_ObjectiveFunctions == {
            'obj1': {
                'id': 'obj1',
                'active': True,
                'osense': 'maximize',
                'fluxes': 'R1',
            },
            'obj2': {
                'id': 'obj2',
                'active': False,
                'osense': 'minimize',
                'fluxes': 'R2',
            },
        }

    @pytest.mark.xfail(strict=True, reason='bug 7: debug output')
    def test_objective_functions_quiet(self, parse, capsys):
        parse(BASE + OBJFUNC)
        assert 'maximize' not in capsys.readouterr().out

    def test_flux_bounds(self, parse):
        p = parse(BASE + 'FluxBounds: {\nR1 >= 0.0\nR1 <= 10\nR2 > -1.5\nR2 = 1\n}\n')
        assert p.cbm_FluxBounds == {
            'fbnd_0': {'id': 'fbnd_0', 'flux': 'R1', 'rhs': 0.0, 'operator': '>='},
            'fbnd_1': {'id': 'fbnd_1', 'flux': 'R1', 'rhs': 10.0, 'operator': '<='},
            'fbnd_2': {'id': 'fbnd_2', 'flux': 'R2', 'rhs': -1.5, 'operator': '>'},
            'fbnd_3': {'id': 'fbnd_3', 'flux': 'R2', 'rhs': 1.0, 'operator': '='},
        }

    def test_user_flux_constraints(self, parse):
        p = parse(
            BASE + 'UserFluxConstraints: {\nc1 : R1, -2 R2 >= 0\nc2 : R1 = 1\n}\n'
        )
        assert p.cbm_UserFluxConstraints == {
            'c1': {'id': 'c1', 'constraint': ((1.0, 'R1'), (-2.0, 'R2')),
                   'rhs': 0.0, 'operator': '>='},
            'c2': {'id': 'c2', 'constraint': ((1.0, 'R1'),), 'rhs': 1.0,
                   'operator': '='},
        }  # fmt: skip


# ---------------------------------------------------------------------------
# Expressions: functions and constants
# ---------------------------------------------------------------------------


def rate_eq(parse, expr):
    p = parse(base_with('k2*S1', expr))
    return p, p.nDict['R2']['RateEq']


class TestExpressions:
    @pytest.mark.parametrize(
        'expr, code',
        [
            ('k2*ln(S1)', 'self.k2*numpy.log(self.S1)'),
            ('k2*log(S1)', 'self.k2*numpy.log10(self.S1)'),  # MathML log
            ('k2*numpy.log(S1)', 'self.k2*numpy.log(self.S1)'),
            ('k2*numpy.log10(S1)', 'self.k2*numpy.log10(self.S1)'),
            ('k2*exp(S1)', 'self.k2*numpy.exp(self.S1)'),
            ('k2*ceiling(S1)', 'self.k2*numpy.ceil(self.S1)'),
            ('k2*abs(S1)', 'self.k2*abs(self.S1)'),
            ('k2*S1**2', 'self.k2*pow(self.S1,2.0)'),
            ('k2*pow(S1, 2)', 'self.k2*pow(self.S1,2.0)'),
            ('k2*root(3, S1)', 'self.k2*pow(self.S1, 0.3333333333333333)'),
            ('k2*numpy.maximum(S1, 3)', 'self.k2*numpy.maximum(self.S1,3.0)'),
            ('k2*(S1/(1 + S1))', 'self.k2*(self.S1/(1.0+self.S1))'),
            ('-k2*S1', '-self.k2*self.S1'),
        ],
    )
    def test_translation(self, parse, expr, code):
        p, req = rate_eq(parse, expr)
        assert req == code
        assert p.parameters == ['X0', 'k1', 'k2']

    @pytest.mark.model
    @pytest.mark.parametrize(
        'expr, value',
        [
            ('k2*ln(S1 + 9)', 2.0 * np.log(10.0)),
            ('k2*log(S1 + 9)', 2.0),
            ('k2*root(3, S1 + 7)', 4.0),
        ],
        ids=['ln', 'log', 'root'],
    )
    def test_evaluation(self, string_model, expr, value):
        mod = string_model(base_with('k2*S1', expr), name='expr_model')
        assert mod.R2() == pytest.approx(value)

    def test_unsupported_function(self, parse, capsys):
        p, req = rate_eq(parse, 'k2*sec(S1)')
        assert req == 'self.k2*unknown_function_sec(self.S1)'
        assert p.SymbolErrors == ['sec']
        assert 'Function "sec" not supported by PySCeS' in capsys.readouterr().out

    @pytest.mark.xfail(strict=True, reason='bug 6: bare ValueError from the parser')
    def test_root_with_expression_degree(self, parse):
        with pytest.raises(Exception, match='root'):
            rate_eq(parse, 'k2*root(k1 + 2, S1)')

    @pytest.mark.parametrize(
        'symbol',
        [
            'pi',
            *[
                pytest.param(
                    s,
                    marks=pytest.mark.xfail(
                        strict=True, reason='bug 5: constant taken for a parameter'
                    ),
                )
                for s in [
                    'notanumber', 'exponentiale', 'infinity',
                    'numpy.e', 'numpy.inf', 'numpy.nan',
                ]  # fmt: skip
            ],
        ],
    )
    def test_constant_is_not_a_parameter(self, parse, capsys, symbol):
        p, _ = rate_eq(parse, f'k2*S1*{symbol}')
        assert p.parameters == ['X0', 'k1', 'k2']
        assert 'has not been initialised' not in capsys.readouterr().out

    @pytest.mark.model
    @pytest.mark.parametrize(
        'expr, value',
        [
            ('k2*S1*pi', 2.0 * np.pi),
            *[
                pytest.param(
                    e,
                    v,
                    id=e,
                    marks=pytest.mark.xfail(
                        strict=True, reason='bug 5: constant taken for a parameter'
                    ),
                )
                for e, v in [
                    ('k2*S1*exponentiale', 2.0 * np.e),
                    ('k2*S1*numpy.e', 2.0 * np.e),
                    ('k2/(1 + 1/infinity)', 2.0),
                    ('k2/(1 + 1/numpy.inf)', 2.0),
                ]
            ],
        ],
    )
    def test_constant_evaluation(self, string_model, expr, value):
        mod = string_model(base_with('k2*S1', expr), name='const_model')
        assert mod.R2() == pytest.approx(value)

    @pytest.mark.model
    @pytest.mark.xfail(strict=True, reason='bug 5: constant taken for a parameter')
    @pytest.mark.parametrize('symbol', ['notanumber', 'numpy.nan'])
    def test_nan_constant_evaluation(self, string_model, symbol):
        mod = string_model(base_with('k2*S1', f'k2*S1 + {symbol}'), name='nan_model')
        assert np.isnan(mod.R2())

    @pytest.mark.model
    def test_time_in_rate_equation(self, string_model):
        # dS1/dt = t - 2*S1, S1(0) = 1
        mod = string_model(base_with('k1*X0', 'k1*X0*_TIME_'), name='time_req')
        mod.sim_end = 4
        mod.sim_points = 9
        mod.Simulate()
        t = mod.data_sim.getTime()
        expected = t / 2 - 0.25 + 1.25 * np.exp(-2 * t)
        assert mod.data_sim.getSimData('S1')[:, 1] == pytest.approx(expected, rel=1e-5)

    @pytest.mark.model
    @pytest.mark.xfail(strict=True, reason='bug 8: _TIME_ taken for a parameter')
    def test_time_is_not_a_parameter(self, string_model, capsys):
        mod = string_model(base_with('k1*X0', 'k1*X0*_TIME_'), name='time_req')
        assert '_TIME_' not in capsys.readouterr().out
        assert '_TIME_' not in mod.parameters

    @pytest.mark.model
    @pytest.mark.xfail(strict=True, reason='bug 8: State() with time-dependent rates')
    @pytest.mark.parametrize('simulated', [False, True])
    def test_time_steady_state_raises(self, string_model, simulated):
        mod = string_model(base_with('k1*X0', 'k1*X0*_TIME_'), name='time_req')
        if simulated:
            mod.doSim(4, 9)
        with pytest.raises((ValueError, RuntimeError), match='_TIME_|time'):
            mod.State()

    @pytest.mark.model
    @pytest.mark.xfail(strict=True, reason='bug 9: becomes None')
    def test_symbolic_initialisation_raises(self, string_model):
        with pytest.raises((ValueError, AssertionError), match='!I'):
            string_model(BASE + 'k3 = k1*2\n', name='sym_init')


# ---------------------------------------------------------------------------
# Lexer and parser errors
# ---------------------------------------------------------------------------


class TestErrors:
    def test_syntax_error_recorded(self, parse):
        p = parse(base_with('X0 > S1', 'X0 >> S1'))
        assert not p.ParseOK
        assert len(p.ParseErrors) > 0

    def test_illegal_character_recorded(self, parse, capsys):
        p = parse(base_with('k1*X0', 'k1*X0 ;'))
        assert not p.LexOK
        assert "Illegal character ';'" in capsys.readouterr().out

    @pytest.mark.xfail(strict=True, reason='bug 4: each lexer error recorded twice')
    def test_illegal_character_recorded_once(self, parse):
        assert parse(base_with('k1*X0', 'k1*X0 ;')).LexErrors == [';']

    @pytest.mark.model
    @pytest.mark.xfail(strict=True, reason='bug 4: LexOK is not checked on load')
    def test_illegal_character_fails_load(self, string_model):
        with pytest.raises(AssertionError, match='Input File Error'):
            string_model(base_with('k1*X0', 'k1*X0 ;'), name='illegal')

    def test_stray_symbol_is_a_parse_error(self, parse):
        assert not parse(BASE + 'k3 = 1 < 2\n').ParseOK

    @pytest.mark.xfail(strict=True, reason='bug 7: debug output')
    def test_stray_symbol_quiet(self, parse, capsys):
        parse(BASE + 'k3 = 1 < 2\n')
        assert 'LexToken' not in capsys.readouterr().out


class TestKeywordCheck:
    def test_reports_reserved_names(self, capsys):
        bad = PySCeSParser().KeywordCheck(['self.species', 'self.k1', 'sim_end'], [])
        assert bad == ['species', 'sim_end']
        assert 'species \t\tERROR: keyword' in capsys.readouterr().out

    def test_appends_to_given_list(self):
        assert PySCeSParser().KeywordCheck(['nmatrix'], ['species']) == [
            'species',
            'nmatrix',
        ]

    @pytest.mark.xfail(strict=True, reason='bug 1: mutable default argument')
    def test_default_list_not_shared(self, fresh_keyword_default):
        PySCeSParser().KeywordCheck(['species'])
        assert PySCeSParser().KeywordCheck(['k1']) == []

    @pytest.mark.model
    def test_reserved_name_fails_load(
        self, string_model, fresh_keyword_default, capsys
    ):
        with pytest.raises(AssertionError, match='parsing could not complete'):
            string_model(BASE + 'sim_end = 3.0\n', name='reserved')
        assert 'PSC input file contains PySCeS keywords' in capsys.readouterr().out

    @pytest.mark.model
    @pytest.mark.xfail(
        raises=AssertionError, strict=True, reason='bug 1: mutable default argument'
    )
    def test_next_load_after_reserved_name(self, string_model, fresh_keyword_default):
        with pytest.raises(AssertionError):
            string_model(BASE + 'sim_end = 3.0\n', name='reserved')
        mod = string_model(BASE, name='good_after_reserved')
        assert mod.reactions == ('R1', 'R2')


# ---------------------------------------------------------------------------
# Files and directories
# ---------------------------------------------------------------------------


class TestFiles:
    def test_adds_missing_final_newline(self, parse, tmp_path, capsys):
        p = parse(BASE.rstrip())
        assert (tmp_path / 'model.psc').read_text().endswith('k2 = 2.0\n')
        assert 'Adding \\n to input file' in capsys.readouterr().out
        assert p.pDict['k2']['initial'] == 2.0

    def test_final_newline_kept(self, parse, tmp_path, capsys):
        parse(BASE)
        assert (tmp_path / 'model.psc').read_text() == textwrap.dedent(BASE)
        assert 'Adding' not in capsys.readouterr().out

    def test_non_alphanumeric_filename(self, parse):
        p = parse(BASE, name='my-model.v2.psc')
        assert p.tabmodule == '_pysmymodelv2_parsetab'
        assert p.debugfile == '_pysmymodelv2.dbg'
        assert p.reactions == ['R1', 'R2']

    def test_tables_written_to_tmp(self, parse, tmp_path, monkeypatch):
        tmp = tmp_path / 'tmpdir'
        tmp.mkdir()
        monkeypatch.setenv('TMP', str(tmp))
        parse(BASE)
        assert os.listdir(tmp) == ['_pysmodel_parsetab.py']
        assert os.getcwd() == str(tmp_path)  # back in the output directory

    def test_without_tmp_variables(self, parse, tmp_path, monkeypatch):
        monkeypatch.delenv('TMP', raising=False)
        monkeypatch.delenv('TEMP', raising=False)
        p = parse(BASE)
        assert p.reactions == ['R1', 'R2']
        assert os.getcwd() == str(tmp_path)

    def test_debug_output(self, parse, capsys):
        p = parse(BASE, debug=1)
        out = capsys.readouterr().out
        assert '_pysmodel_parsetab' in out
        assert 'Debugging Part 1' in out
        assert p.reactions == ['R1', 'R2']
