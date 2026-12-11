"""
The infix expression parser in ``core2/InfixParser.py`` (``MyInfixParser``).

PySCeS translates every rule, event, function and piecewise expression (and
SBML math on import) with this parser; ``PyscesModel``, ``PyscesCore2`` and
``PyscesCore2Interfaces`` each hold their own instance. The tests use a fresh
instance with the tables written to a temporary directory.

The parser accepts Python infix, NumPy names and MathML/libSBML prefix forms
(``gt(a, b)``, ``and(a, b, c)``, ``piecewise(...)``). Function names follow
MathML: ``ln`` is the natural log, ``log`` the base-10 log. Each name is
written as ``<prefix><name><suffix>`` (``setNameStr``) and collected in
``names``; calls to unknown functions are collected in ``functions``.

Known bugs (strict xfails until fixed), user decisions 2026-12-08:

1. Parse errors pass silently: ``p_error`` never sets ``ParseOK``, so
   ``parse('a +* b')`` returns ``output = None`` instead of raising like a
   lexer error does.
2. ``parse`` resets its run counter with ``self._runCount == 0`` (a
   comparison), so after the 20th parse ``lex`` and ``yacc`` are reloaded on
   every parse (about 600 times slower) instead of once every 20 parses.
3. The documented functions ``log10``, ``max`` and ``min`` are taken for user
   functions (``self.log10(...)``); they should map to ``numpy.log10`` and the
   builtins ``max``/``min``.
4. ``infinity`` becomes ``inf`` (``float('infinity')`` succeeds), which is
   undefined when evaluated, and ``numpy.e``/``numpy.inf``/``numpy.nan``
   become model attributes (``self.numpy.e``). They should work as constants.
5. ``root(<degree>, <expr>)`` with a degree that is not a number raises a bare
   ``ValueError``; it should be a clear error.
6. ``xor``: infix ``a xor b`` is passed through unchanged, which is not
   valid Python, and ``xor(a > 1, c > 1)`` becomes
   ``(self.a > 1.0 != self.c > 1.0)``, a chained comparison in Python, so
   the result is wrong whenever the arguments are comparisons. Both forms
   should give the exclusive or of their (parenthesised) operands.
"""

import math
import operator
import os
import types

import numpy as np
import pytest

from pysces.core2 import InfixParser as _InfixParser
from pysces.core2.InfixParser import MyInfixParser

pytestmark = pytest.mark.basic

# values for evaluating translated expressions
VALUES = dict(a=2.0, b=3.0, c=0.5, d=4.0, x=100.0, n=2.0, k1=1.0, K=1.0, S1=1.0)


def build_parser(directory):
    cwd = os.getcwd()
    try:
        p = MyInfixParser()
        p.buildlexer()
        p.buildparser(
            debug=0, debugfile='infix.dbg', tabmodule='infix_test_tab',
            outputdir=str(directory),
        )  # fmt: skip
    finally:
        os.chdir(cwd)  # buildlexer changes to TMP
    p.setNameStr('self.', '')
    return p


@pytest.fixture(scope='module')
def parser(tmp_path_factory):
    return build_parser(tmp_path_factory.mktemp('infix'))


@pytest.fixture
def infix(parser):
    """Parse an expression with the shared parser; returns the parser."""

    def _infix(expr):
        parser.parse(expr)
        return parser

    yield _infix
    parser.setNameStr('self.', '')


def evaluate(code, **values):
    ns = types.SimpleNamespace(**{**VALUES, **values})
    return eval(code, {'numpy': np, 'operator': operator, 'self': ns})


# ---------------------------------------------------------------------------
# Translation
# ---------------------------------------------------------------------------


TRANSLATIONS = [
    ('a + b*c', 'self.a+self.b*self.c'),
    ('k1*S1/(K + S1)', 'self.k1*self.S1/(self.K+self.S1)'),
    ('a**2', 'pow(self.a,2.0)'),
    ('-a', '-self.a'),
    ('2.5e-3*a', '0.0025*self.a'),
    ('1e3', '1000.0'),
    ('self.a + b', 'self.a+self.b'),  # existing prefix removed first
    ('ln(x)', 'numpy.log(self.x)'),
    ('log(x)', 'numpy.log10(self.x)'),
    ('exp(a)', 'numpy.exp(self.a)'),
    ('sqrt(x)', 'numpy.sqrt(self.x)'),
    ('ceiling(c)', 'numpy.ceil(self.c)'),
    ('abs(-a)', 'abs(-self.a)'),
    ('pow(a, 3)', 'pow(self.a,3.0)'),
    ('root(2, x)', 'pow(self.x, 0.5)'),
    ('numpy.maximum(a, b)', 'numpy.maximum(self.a,self.b)'),
    ('pi', 'numpy.pi'),
    ('numpy.pi', 'numpy.pi'),
    ('exponentiale', 'numpy.e'),
    ('notanumber', 'numpy.nan'),
    ('true', 'True'),
    ('False', 'False'),
    ('a > b', 'self.a > self.b'),
    ('a >= b', 'self.a >= self.b'),
    ('a != b', 'self.a != self.b'),
    ('a == b', 'self.a == self.b'),
    ('gt(a, b)', 'operator.gt(self.a,self.b)'),
    ('geq(a, b)', 'operator.ge(self.a,self.b)'),
    ('lt(a, b)', 'operator.lt(self.a,self.b)'),
    ('eq(a, b)', 'operator.eq(self.a,self.b)'),
    ('neq(a, b)', 'operator.ne(self.a,self.b)'),
    ('greater_equal(a, b)', 'operator.ge(self.a,self.b)'),
    ('a and b', 'self.a and self.b'),
    ('a or b', 'self.a or self.b'),
    ('and(a, b, c)', '(self.a and self.b and self.c)'),
    ('or(a, b)', '(self.a or self.b)'),
    ('xor(a, b)', '(self.a != self.b)'),
    ('not(a)', 'operator.not_(self.a)'),
]


@pytest.mark.parametrize('expr, code', TRANSLATIONS, ids=[t[0] for t in TRANSLATIONS])
def test_translation(infix, expr, code):
    assert infix(expr).output == code


@pytest.mark.parametrize(
    'expr, value',
    [
        ('ln(x)', math.log(100.0)),
        ('log(x)', 2.0),
        ('root(2, x)', 10.0),
        ('a**2 + 1', 5.0),
        ('pi', math.pi),
        ('exponentiale', math.e),
        ('gt(a, b)', False),
        ('and(a > 1, b > 1, c > 1)', False),
        ('or(a > 1, c > 1)', True),
        ('xor(true, false)', True),
        ('xor(true, true)', False),
        ('not(a > b)', True),
        *[
            pytest.param(
                e,
                v,
                marks=pytest.mark.xfail(strict=True, reason='bug 3: user function'),
            )
            for e, v in [('log10(x)', 2.0), ('max(a, b)', 3.0), ('min(a, b)', 2.0)]
        ],
        *[
            pytest.param(
                e,
                v,
                marks=pytest.mark.xfail(
                    strict=True, reason='bug 4: constant not translated'
                ),
            )
            for e, v in [
                ('1/infinity', 0.0),
                ('numpy.e', math.e),
                ('1/numpy.inf', 0.0),
            ]
        ],
        *[
            pytest.param(
                e, v, marks=pytest.mark.xfail(strict=True, reason='bug 6: xor')
            )
            for e, v in [
                ('xor(a > 1, c > 1)', True),
                ('xor(a > 1, b > 1)', False),
                ('(a > 1) xor (c > 1)', True),
            ]
        ],
    ],
)
def test_evaluation(infix, expr, value):
    assert evaluate(infix(expr).output) == pytest.approx(value)


@pytest.mark.parametrize(
    'expr',
    [
        'notanumber',
        pytest.param(
            'numpy.nan',
            marks=pytest.mark.xfail(
                strict=True, reason='bug 4: constant not translated'
            ),
        ),
    ],
)
def test_nan_constant(infix, expr):
    p = infix(expr)
    assert p.names == []
    assert np.isnan(evaluate(p.output))


@pytest.mark.xfail(strict=True, reason='bug 3: user function')
@pytest.mark.parametrize('func', ['log10', 'max', 'min'])
def test_documented_function_is_not_a_user_function(infix, func):
    assert infix(f'{func}(a, b)').functions == []


@pytest.mark.parametrize('func', ['sec', 'factorial', 'arccot'])
def test_unsupported_function(infix, capsys, func):
    p = infix(f'{func}(x)')
    assert p.output == f'unknown_function_{func}(self.x)'
    assert p.SymbolErrors == [func]
    assert f'Function "{func}" not supported by PySCeS' in capsys.readouterr().out


@pytest.mark.xfail(strict=True, reason='bug 5: bare ValueError')
def test_root_with_symbolic_degree(infix):
    with pytest.raises(Exception, match='root'):
        infix('root(n, x)')


# ---------------------------------------------------------------------------
# Names, functions, piecewise, delay
# ---------------------------------------------------------------------------


class TestCollected:
    def test_names_in_order_without_duplicates(self, infix):
        p = infix('k1*S1/(K + S1) + pi')
        assert p.names == ['k1', 'S1', 'K']
        assert p.functions == []

    def test_user_functions(self, infix):
        p = infix('g(f(a), b) + f(c)')
        assert p.output == 'self.g(self.f(self.a),self.b)+self.f(self.c)'
        assert p.functions == ['f', 'g']
        assert p.names == ['a', 'b', 'c']

    def test_call_without_arguments(self, infix):
        p = infix('f()')
        assert p.output == 'self.f()'
        assert p.functions == []

    def test_results_reset_per_parse(self, infix):
        p = infix('f(a) + sec(b)')
        assert (p.names, p.functions, p.SymbolErrors) == (['a', 'b'], ['f'], ['sec'])
        p = infix('c')
        assert (p.names, p.functions, p.SymbolErrors) == (['c'], [], [])

    def test_piecewise_one_condition(self, infix):
        p = infix('piecewise(1, a > b, 2)')
        name = list(p.piecewises)[0]
        assert p.output == f'self.{name}'
        assert p.piecewises[name] == {0: ['self.a > self.b', '1.0'], 'other': '2.0'}
        assert p.names == ['a', 'b']

    def test_piecewise_two_conditions(self, infix):
        p = infix('piecewise(1, a > b, 2, c < d, 3)')
        assert list(p.piecewises.values()) == [
            {
                0: ['self.a > self.b', '1.0'],
                2: ['self.c < self.d', '2.0'],
                'other': '3.0',
            }
        ]

    def test_piecewise_without_otherwise(self, infix):
        p = infix('piecewise(1, a > b, 2, c < d)')
        assert list(p.piecewises.values())[0]['other'] is None

    def test_piecewise_names_are_unique(self, infix):
        first = list(infix('piecewise(1, a > b, 2)').piecewises)
        second = list(infix('piecewise(1, a > b, 2)').piecewises)
        assert first != second

    def test_delay(self, infix):
        p = infix('delay(a, 2.0)')
        assert p.output == '__delayFunc__(self.a, 2.0)'
        assert p.DelayRemoved
        assert not infix('a').DelayRemoved


class TestNameStrings:
    def test_prefix_and_suffix(self, parser, infix):
        parser.setNameStr('self.', '()')
        p = infix('a + f(b)')
        assert p.output == 'self.a()+self.f(self.b())'

    def test_symbol_replacements(self, parser, infix):
        parser.SymbolReplacements = {'_TIME_': 'mod._TIME_'}
        p = infix('a*_TIME_')
        assert p.output == 'self.a*self.mod._TIME_'
        assert p.names == ['a', 'mod._TIME_']
        # replacements only apply to one parse
        assert parser.SymbolReplacements is None
        assert infix('a*_TIME_').output == 'self.a*self._TIME_'

    def test_function_replacements(self, parser, infix):
        parser.FunctionReplacements = {'f': 'b + c'}
        p = infix('a*f')
        assert p.output == 'self.a*(b + c)'
        assert p.names == ['a']
        assert parser.FunctionReplacements is None


# ---------------------------------------------------------------------------
# Errors and lexer/parser management
# ---------------------------------------------------------------------------


class TestErrors:
    @pytest.mark.parametrize('expr', ['a $ b', 'a; b'])
    def test_lexer_error_raises(self, infix, capsys, expr):
        with pytest.raises(AssertionError, match='Lexer Failure'):
            infix(expr)
        assert 'Illegal character' in capsys.readouterr().out

    def test_parse_error_recorded(self, infix):
        p = infix('a +* b')
        assert len(p.ParseErrors) == 1

    @pytest.mark.xfail(strict=True, reason='bug 1: parse errors pass silently')
    @pytest.mark.parametrize('expr', ['a +* b', 'a + ', '(a + b', ''])
    def test_parse_error_raises(self, infix, expr):
        with pytest.raises(AssertionError, match='Parser Failure'):
            infix(expr)

    def test_parser_recovers_after_error(self, infix):
        with pytest.raises(AssertionError):
            infix('a $ b')
        assert infix('a + b').output == 'self.a+self.b'


class TestManagement:
    def test_testlexer_prints_tokens(self, parser, capsys):
        parser.testlexer('a + 2')
        out = capsys.readouterr().out
        assert "LexToken(NAME,'a'" in out
        assert "LexToken(PLUS,'+'" in out
        assert "LexToken(INT,'2'" in out

    @pytest.mark.parametrize('var', ['TMP', 'TEMP', None])
    def test_buildlexer_directory(self, tmp_path, monkeypatch, var):
        monkeypatch.delenv('TMP', raising=False)
        monkeypatch.delenv('TEMP', raising=False)
        target = tmp_path / 'lexdir'
        target.mkdir()
        if var is None:
            monkeypatch.chdir(target)
        else:
            monkeypatch.setenv(var, str(target))
        MyInfixParser().buildlexer()
        assert os.getcwd() == str(target)

    @pytest.mark.xfail(strict=True, reason='bug 2: run counter is never reset')
    def test_reload_once_every_20_parses(self, tmp_path, monkeypatch):
        p = build_parser(tmp_path)
        reloads = []
        monkeypatch.setattr(_InfixParser, 'reload', reloads.append)
        for _ in range(41):
            p.parse('a')
        assert len(reloads) == 2  # lex and yacc once, after the 21st parse
