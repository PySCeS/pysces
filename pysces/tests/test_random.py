"""
Tests for ``PyscesRandom``, the random-number module that PSC expressions call
as ``random.X(...)`` and that the event code uses to order simultaneous events.
``PyscesModel`` imports it as ``random``; ``PysMod.random`` is the same module.

Background, options and the decisions are in the section "PyscesRandom" of the
migration plan. Intended behaviour (user decisions 2026-12-10):

- ``PyscesRandom`` becomes a small module around a private stdlib
  ``random.Random()`` instance, separate from the user's own ``random``. All
  models share it; ``mod.random.seed(n)`` makes model results and the order of
  simultaneous events reproducible, with the standard stdlib streams.
- PSC expressions see only the distributions (``triangular`` included) and
  ``seed``; ``randint``, ``sample``, ``getrandbits`` and ``random`` are no
  longer published (the event code uses the private instance), and
  ``getstate``/``setstate`` stay unpublished. From Python, the stdlib
  ``random`` module stays complete and untouched by PySCeS.
- The parser rejects private names (``random._x``, ``random.__x__``).
- ``random.X`` is allowed only in discrete contexts, as in Antimony and SBML
  distrib: ``!I`` initial assignments (a new draw on each load) and event
  assignments (a new draw on each firing).
- ``random.random()`` cannot be written in PSC (the parser rejects an empty
  argument list); accepted, ``random.uniform(0, 1)`` is the documented way.
  Not tested here.

Known bugs (strict xfails until fixed):

1. ``seed`` raises ``NameError`` since 2017: ``PyscesModel`` deletes
   ``random.Random`` from the copied Python 2 module, whose methods call
   ``super(Random, self)``. Nothing can be reproduced.
2. ``triangular`` is deleted although it is a distribution.
3. ``randint``, ``sample``, ``getrandbits`` and ``random`` are visible to PSC
   expressions (``sample``/``randint`` left in only because the event code
   needs them).
4. ``exportSBML`` of a model that uses ``random.X`` raises
   ``AttributeError: 'NewCore' object has no attribute 'random.gauss'``; it
   should raise a clear error that random functions can't be exported to SBML.
5. ``random.X`` in a rate equation or ``!F`` rule loads silently, but the
   results are wrong: ``State()`` never converges (no steady state for a
   right-hand side that changes on every evaluation), and simulations break
   physical bounds (S1 <= 0.75 below; LSODA reaches ~1.2, CVODE silently ~10).
   It should be a load error with a clear message.
6. Private names pass the parser: ``!I k1 = random._inst`` sets ``k1`` to the
   generator object, ``random.__name__`` to a string. They should be a load
   error.
"""

import contextlib
import io
import random as std_random
import textwrap
import types

import pytest
from numpy.testing import assert_allclose

import pysces
from pysces import PyscesModel

PRANDOM = PyscesModel.random

SEED_BUG = pytest.mark.xfail(
    strict=True, reason='bug 1: seed raises NameError (random.Random deleted)'
)

# distribution, arguments, support check
DISTRIBUTIONS = [
    ('uniform', (0.5, 1.5), lambda x: 0.5 <= x <= 1.5),
    ('normalvariate', (1.0, 0.1), lambda x: True),
    ('gauss', (1.0, 0.1), lambda x: True),
    ('lognormvariate', (0.0, 0.5), lambda x: x > 0),
    ('expovariate', (2.0,), lambda x: x >= 0),
    ('vonmisesvariate', (1.0, 4.0), lambda x: 0 <= x <= 2 * 3.141592653589793),
    ('gammavariate', (2.0, 1.0), lambda x: x > 0),
    ('betavariate', (2.0, 3.0), lambda x: 0 <= x <= 1),
    ('paretovariate', (3.0,), lambda x: x >= 1),
    ('weibullvariate', (1.0, 1.5), lambda x: x >= 0),
]

# R1 rate is multiplied by {factor}; S1 steady state = k1*X0*factor/k2.
# The !I cases set the plain k1 outside the draw range, so that a failed
# initial assignment (only a warning, see test_model_rules.py) can't pass.
MODEL = '''
FIX: X0 X1
R1:
    X0 > S1
    k1*X0*{factor}
R2:
    S1 > X1
    k2*S1
X0 = 1.0
X1 = 0.0
k1 = {k1}
k2 = 2.0
S1 = 0.0
{extra}
'''

# intended: load error (bug 5)
RATE_UNIFORM = {'factor': 'random.uniform(0.5, 1.5)', 'extra': ''}
RULE_GAUSS = {
    'factor': 'noise',
    'extra': 'noise = 1.0\n!F noise = random.gauss(1.0, 0.1)',
}
# supported: discrete contexts
INIT_UNIFORM = {
    'factor': '1.0',
    'k1': '7.0',
    'extra': '!I k1 = random.uniform(0.5, 1.5)',
}
INIT_TRIANGULAR = {
    'factor': '1.0',
    'k1': '7.0',
    'extra': '!I k1 = random.triangular(0.5, 1.5, 1.0)',
}
EVENT_UNIFORM = {
    'factor': '1.0',
    'extra': 'Event: ev1, _TIME_ > 2.0, 0 {\nk1 = random.uniform(5.0, 6.0)\n}',
}


def quiet(func, *args, **kwargs):
    with contextlib.redirect_stdout(io.StringIO()):
        return func(*args, **kwargs)


def load(parts, name='random_model'):
    parts = {'k1': '1.0', **parts}
    psc = textwrap.dedent(MODEL.format(**parts))
    return quiet(pysces.model, name, loader='string', fString=psc)


def flux(mod):
    quiet(mod.State)
    assert mod.__StateOK__
    return mod.J_R1


# ---------------------------------------------------------------------------
# The module
# ---------------------------------------------------------------------------


@pytest.mark.basic
class TestModule:
    @pytest.mark.parametrize(
        'name, args, in_support', DISTRIBUTIONS, ids=[d[0] for d in DISTRIBUTIONS]
    )
    def test_distribution(self, name, args, in_support):
        draws = [getattr(PRANDOM, name)(*args) for _ in range(50)]
        assert all(isinstance(x, float) for x in draws)
        assert all(in_support(x) for x in draws)
        assert len(set(draws)) > 1

    def test_separate_from_user_random(self):
        # drawing from PySCeS's generator leaves the user's stream alone
        std_random.seed(1)
        expected = [std_random.random() for _ in range(3)]
        std_random.seed(1)
        PRANDOM.gauss(0.0, 1.0)
        PRANDOM.uniform(0.0, 1.0)
        assert [std_random.random() for _ in range(3)] == expected

    @SEED_BUG
    def test_seed_reproducible(self):
        PRANDOM.seed(42)
        first = [PRANDOM.gauss(0.0, 1.0) for _ in range(5)]
        PRANDOM.seed(42)
        assert [PRANDOM.gauss(0.0, 1.0) for _ in range(5)] == first

    @SEED_BUG
    def test_seed_gives_stdlib_streams(self):
        PRANDOM.seed(42)
        ours = [
            PRANDOM.gauss(0.0, 1.0),
            PRANDOM.uniform(0.0, 2.0),
            PRANDOM.expovariate(1.5),
            PRANDOM.normalvariate(1.0, 0.5),
        ]
        ref = std_random.Random(42)
        expected = [
            ref.gauss(0.0, 1.0),
            ref.uniform(0.0, 2.0),
            ref.expovariate(1.5),
            ref.normalvariate(1.0, 0.5),
        ]
        assert ours == expected

    @SEED_BUG
    def test_seed_does_not_touch_user_random(self):
        std_random.seed(1)
        expected = [std_random.random() for _ in range(3)]
        std_random.seed(1)
        PRANDOM.seed(99)
        assert [std_random.random() for _ in range(3)] == expected

    @pytest.mark.xfail(strict=True, reason='bug 2: triangular is deleted')
    def test_triangular(self):
        draws = [PRANDOM.triangular(0.5, 1.5, 1.0) for _ in range(50)]
        assert all(0.5 <= x <= 1.5 for x in draws)

    @pytest.mark.parametrize('name', ['randint', 'sample', 'getrandbits', 'random'])
    @pytest.mark.xfail(strict=True, reason='bug 3: published to PSC expressions')
    def test_not_published(self, name):
        assert not hasattr(PRANDOM, name)

    @pytest.mark.parametrize('name', ['getstate', 'setstate'])
    def test_state_not_published(self, name):
        assert not hasattr(PRANDOM, name)

    def test_stdlib_random_untouched(self):
        # PySCeS must not mask anything in the user's stdlib random (2016 bug)
        for name in [
            'Random',
            'SystemRandom',
            'seed',
            'getstate',
            'setstate',
            'random',
            'choice',
            'shuffle',
            'randrange',
            'randint',
            'sample',
            'triangular',
        ]:
            assert hasattr(std_random, name), name
        state = std_random.getstate()
        first = std_random.random()
        std_random.setstate(state)
        assert std_random.random() == first


# ---------------------------------------------------------------------------
# random.X in PSC expressions
# ---------------------------------------------------------------------------


@pytest.mark.model
class TestInModels:
    def test_models_share_the_module(self):
        m1 = load(INIT_UNIFORM, name='random_m1')
        m2 = load(INIT_UNIFORM, name='random_m2')
        assert m1.random is PRANDOM
        assert m2.random is PRANDOM

    def test_initial_assignment(self):
        k1 = [load(INIT_UNIFORM).k1 for _ in range(5)]
        assert all(0.5 <= k <= 1.5 for k in k1)
        assert len(set(k1)) > 1  # a new draw on each load

    def test_initial_assignment_steady_state(self):
        mod = load(INIT_UNIFORM)
        assert_allclose(flux(mod), mod.k1 * mod.X0, rtol=1e-8)

    @pytest.mark.cvode
    def test_event_assignment(self):
        mod = load(EVENT_UNIFORM)
        mod.mode_integrator = 'CVODE'
        mod.sim_end = 5.0
        quiet(mod.doSim)
        assert 5.0 <= mod.k1 <= 6.0

    @SEED_BUG
    def test_seeded_initial_assignment_reproducible(self):
        PRANDOM.seed(7)
        first = load(INIT_UNIFORM).k1
        PRANDOM.seed(7)
        assert load(INIT_UNIFORM).k1 == first

    @pytest.mark.xfail(strict=True, reason='bug 2: triangular is deleted')
    def test_triangular_initial_assignment(self):
        assert 0.5 <= load(INIT_TRIANGULAR).k1 <= 1.5

    @pytest.mark.parametrize('expr', ['random._inst', 'random.__name__'])
    @pytest.mark.xfail(strict=True, reason='bug 6: private names pass the parser')
    def test_private_name_is_load_error(self, expr):
        parts = {'factor': '1.0', 'k1': '7.0', 'extra': '!I k1 = ' + expr}
        with pytest.raises(Exception, match='random'):
            load(parts)

    @pytest.mark.parametrize('parts', [RATE_UNIFORM, RULE_GAUSS], ids=['rate', 'rule'])
    @pytest.mark.xfail(strict=True, reason='bug 5: loads silently, wrong results')
    def test_rate_or_rule_is_load_error(self, parts):
        with pytest.raises(Exception, match='random'):
            load(parts)

    @pytest.mark.sbml
    @pytest.mark.parametrize(
        'parts', [INIT_UNIFORM, RULE_GAUSS], ids=['initial_assignment', 'rule']
    )
    @pytest.mark.xfail(strict=True, reason='bug 4: AttributeError, no clear error')
    def test_export_sbml_clear_error(self, parts, tmp_path):
        mod = load(parts)
        with pytest.raises(Exception, match=r'(?i)random.*SBML|SBML.*random'):
            quiet(mod.exportSBML, 'random.xml', directory=str(tmp_path))


# ---------------------------------------------------------------------------
# Ordering of simultaneous events (EventsProblem.setSequence)
# ---------------------------------------------------------------------------


def events(priorities):
    return [
        types.SimpleNamespace(name='ev%d' % i, priority=p)
        for i, p in enumerate(priorities)
    ]


def set_sequence(evs):
    # setSequence does not use self
    return PyscesModel.EventsProblem.setSequence(None, evs)


@pytest.mark.model
@pytest.mark.cvode
class TestEventSequence:
    def test_priorities_descending(self):
        evs = events([1, 5, 3, 2])
        seq = set_sequence(evs)
        assert [e.priority for e in seq] == [5, 3, 2, 1]

    def test_no_priority_events_inserted(self):
        evs = events([2, None, 1, None])
        seq = set_sequence(evs)
        assert sorted(e.name for e in seq) == sorted(e.name for e in evs)
        prio = [e.priority for e in seq if e.priority is not None]
        assert prio == [2, 1]

    def test_order_without_priority_varies(self):
        evs = events([None] * 8)
        orders = {tuple(e.name for e in set_sequence(evs)) for _ in range(20)}
        assert len(orders) > 1

    @SEED_BUG
    def test_seeded_order_reproducible(self):
        evs = events([None, 3, None, None, 1, None, 3])
        PRANDOM.seed(11)
        first = [e.name for e in set_sequence(evs)]
        PRANDOM.seed(11)
        assert [e.name for e in set_sequence(evs)] == first
