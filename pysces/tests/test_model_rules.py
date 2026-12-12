"""
Assignment rules (``!F``), rate rules (``RateRule:``) and functions
(``Function:``) in ``PysMod``.

Settings that change behaviour, and are therefore set explicitly here:

- ``__settings__['mode_substitute_assignment_rules']``: False (default) runs the
  rules as code before every rate evaluation (``Forcing_Function``); True
  substitutes the rule formulas into the rate equations at load time instead.
  It must be set before ``ModelLoad()``, so models are built with
  ``autoload=False``.
- ``mode_integrator``: models with rules switch to CVODE on load when assimulo
  is installed; the simulation tests set CVODE explicitly.

Not supported (so not tested):

- Rate rules with LSODA: rate rules currently need assimulo/CVODE. (With
  LSODA, ``_EvalODE`` writes the rate-rule derivatives into its input array,
  so the output for a rate-rule variable is its derivative.)
- ``State()`` on a model with rate rules.

Known bugs (strict xfails until fixed):

- An assignment rule that fails to evaluate on load (e.g. an unknown function)
  only prints ``Assignment rule error (disabling all rules)``; the targets
  keep their initial values and ``State()`` converges to a wrong steady state.
  User decision 2026-12-08: it should be a load error naming the problem.
- An assignment rule on a variable species that a reaction changes loads
  without complaint, although the species is then set both by the rule and
  by its ODE. User decision 2026-12-09: a load error naming the species (a
  rule on a fixed/boundary species is fine; SBML has the same restriction).
- Initial assignments (``!I``) run in file order, not by dependency
  (``topolgical_sort`` in ``ReloadInitFunc`` is unfinished): with
  ``!I k5 = k3*2`` before ``!I k3 = k2 + 5``, ``k5`` uses the old ``k3``
  (user decision 2026-12-08: should be sorted).
- An initial assignment that fails to evaluate (e.g. an unknown function)
  only prints ``WARNING: Init function error``, and every initial assignment
  is skipped (targets keep their plain initial values). Should be a load error naming the problem, like a failing
  assignment rule (found 2026-12-10).
"""

import textwrap

import numpy as np
import pytest
from numpy.testing import assert_allclose

import pysces

pytestmark = pytest.mark.model

SUBSTITUTE = pytest.mark.parametrize(
    'substitute', [False, True], ids=['rules-exec', 'rules-substituted']
)


def load(fstring, name='rules_model', substitute=False):
    """Load a string model with an explicit assignment-rule mode."""
    mod = pysces.model(
        name, loader='string', fString=textwrap.dedent(fstring), autoload=False
    )
    mod.__settings__['mode_substitute_assignment_rules'] = substitute
    mod.ModelLoad()
    return mod


# ---------------------------------------------------------------------------
# Assignment rules
# ---------------------------------------------------------------------------

# Linear chain X0 -> S1 -> X2 with v1 = k1*X0*a, v2 = k2*S1 and the rule
# a = 2*k3, so S1_ss = k1*X0*2*k3/k2.
SINGLE_RULE = '''
FIX: X0 X2
R1:
    X0 = S1
    k1*X0*a
R2:
    S1 = X2
    k2*S1

!F a = 2*k3

X0 = 1.0
X2 = 0.0
S1 = 1.0
k1 = 1.0
k2 = 2.0
k3 = 1.5
a = 0.0
'''

# Same chain with nested rules a = b*2, b = c + 1, c = k3*3 (declared
# top-down), so a = 2*(3*k3 + 1) and S1_ss = k1*X0*a/k2.
NESTED_RULES = '''
FIX: X0 X2
R1:
    X0 = S1
    k1*X0*a
R2:
    S1 = X2
    k2*S1

!F a = b*2
!F b = c + 1
!F c = k3*3

X0 = 1.0
X2 = 0.0
S1 = 1.0
k1 = 1.0
k2 = 2.0
k3 = 1.0
a = 0.0
b = 0.0
c = 0.0
'''


def nested_a(k3):
    return 2 * (3 * k3 + 1)


class TestAssignmentRules:
    @SUBSTITUTE
    def test_rule_detected(self, substitute):
        mod = load(SINGLE_RULE, substitute=substitute)
        assert mod.__HAS_FORCED_FUNCS__
        assert not mod.__HAS_RATE_RULES__
        assert mod.__rules__['a']['type'] == 'assignment'

    @SUBSTITUTE
    def test_steady_state(self, substitute):
        mod = load(SINGLE_RULE, substitute=substitute)
        mod.doState()
        assert mod.__StateOK__
        assert_allclose(mod.S1_ss, 1.0 * 1.0 * 2 * 1.5 / 2.0, rtol=1e-8)

    @SUBSTITUTE
    def test_parameter_change_propagates(self, substitute):
        mod = load(SINGLE_RULE, substitute=substitute)
        mod.k3 = 3.0
        mod.doState()
        assert_allclose(mod.S1_ss, 2 * 3.0 / 2.0, rtol=1e-8)

    def test_rule_value_set_on_load(self):
        # Only in exec mode: substitute mode does not evaluate the rule
        # target as a model attribute.
        mod = load(SINGLE_RULE)
        assert_allclose(mod.a, 3.0)

    @pytest.mark.xfail(
        strict=True,
        reason='a failing rule only warns (disabling all rules), '
        'the model then runs on with wrong values',
    )
    def test_failing_rule_is_a_load_error(self):
        with pytest.raises((ValueError, RuntimeError, AssertionError), match='foo'):
            load(SINGLE_RULE.replace('!F a = 2*k3', '!F a = foo(k3)'))

    @pytest.mark.xfail(
        strict=True, reason='a rule on a variable species in a reaction loads'
    )
    def test_rule_on_reacting_variable_species_is_a_load_error(self):
        fstring = SINGLE_RULE.replace('!F a = 2*k3', '!F S1 = 2*k3')
        with pytest.raises((ValueError, RuntimeError, AssertionError), match='S1'):
            load(fstring)

    def test_rule_on_reacting_fixed_species(self):
        """Allowed: a boundary species may be set by a rule."""
        fstring = SINGLE_RULE.replace('!F a = 2*k3', '!F X0 = 2*k3')
        mod = load(fstring.replace('a = 0.0', 'a = 1.0'))
        mod.doState()
        assert mod.__StateOK__
        assert_allclose(mod.X0, 3.0)
        assert_allclose(mod.S1_ss, 3.0 / 2.0, rtol=1e-8)

    def test_substitute_mode_leaves_target_alone(self):
        mod = load(SINGLE_RULE, substitute=True)
        assert mod.a == 0.0
        assert 'k3' in mod.R1.formula

    @SUBSTITUTE
    @pytest.mark.parametrize('k3', [1.0, 2.0])
    def test_nested_rules_steady_state(self, substitute, k3):
        mod = load(NESTED_RULES, substitute=substitute)
        mod.k3 = k3
        mod.doState()
        assert mod.__StateOK__
        assert_allclose(mod.S1_ss, nested_a(k3) / 2.0, rtol=1e-8)

    def test_nested_rules_substituted_all_the_way(self):
        mod = load(NESTED_RULES, substitute=True)
        assert 'k3' in mod.R1.symbols
        assert not {'a', 'b', 'c'} & set(mod.R1.symbols)
        assert mod.__rules__['a']['code_string'] == '((self.k3*3.0)+1.0)*2.0'

    def test_nested_rules_on_load(self):
        mod = load(NESTED_RULES)
        assert_allclose([mod.a, mod.b, mod.c], [8.0, 4.0, 3.0])

    def test_nested_rules_single_evaluation(self):
        mod = load(NESTED_RULES)
        mod.k3 = 2.0
        mod.Forcing_Function()  # runs the rules once, as before each v(s)
        assert_allclose([mod.c, mod.b, mod.a], [6.0, 7.0, nested_a(2.0)])

    def test_nested_rules_code_order(self):
        mod = load(NESTED_RULES)
        assert list(mod._NewRuleXCode) == ['c', 'b', 'a']

    def test_nested_rules_single_evaluation_bottom_up(self):
        # Declared in dependency order the rules are evaluated correctly.
        lines = NESTED_RULES.splitlines()
        rules = [ln for ln in lines if ln.startswith('!F')]
        others = [ln for ln in lines if not ln.startswith('!F')]
        mod = load('\n'.join(others + rules[::-1]))
        mod.k3 = 2.0
        mod.Forcing_Function()
        assert_allclose([mod.c, mod.b, mod.a], [6.0, 7.0, nested_a(2.0)])

    @pytest.mark.cvode
    def test_cvode_tracks_rule(self):
        # cvode_track_assignment_rules (default True) adds the rule targets to
        # the simulation's extra output.
        mod = load(SINGLE_RULE)
        assert mod.__settings__['cvode_track_assignment_rules']
        mod.mode_integrator = 'CVODE'
        mod.sim_end, mod.sim_points = 2.0, 5
        mod.Simulate()
        xdata, labels = mod.data_sim.getXData(lbls=True)
        assert labels[1:] == mod._CVODE_extra_output == ['a']
        assert_allclose(xdata[:, 1], 3.0)

    @pytest.mark.cvode
    def test_cvode_tracks_nested_rules(self):
        # The extra output of a rule that uses other rules is computed from
        # their already computed columns, so it relies on the rule order.
        mod = load(NESTED_RULES)
        mod.k3 = 2.0
        mod.mode_integrator = 'CVODE'
        mod.sim_end, mod.sim_points = 2.0, 5
        mod.Simulate()
        xdata, labels = mod.data_sim.getXData(lbls=True)
        assert labels[1:] == ['c', 'b', 'a']
        assert_allclose(xdata[:, 1:], [[6.0, 7.0, nested_a(2.0)]] * 5)


@SUBSTITUTE
class TestCyclicRules:
    """A rule that uses itself, directly or through other rules, is a load error."""

    def error(self, fstring, substitute):
        with pytest.raises(ValueError, match='cyclic dependency') as err:
            load(fstring, substitute=substitute)
        return str(err.value)

    def test_cycle_through_other_rules(self, substitute):
        fstring = NESTED_RULES.replace('!F c = k3*3', '!F c = a*3')
        msg = self.error(fstring, substitute)
        for rule in ['a = b*2', 'b = c + 1', 'c = a*3']:
            assert '    {}\n'.format(rule) in msg + '\n'

    def test_self_reference(self, substitute):
        msg = self.error(SINGLE_RULE.replace('!F a = 2*k3', '!F a = 2*a'), substitute)
        assert msg.endswith('\n    a = 2*a')

    def test_rule_using_a_cycle_is_not_listed(self, substitute):
        fstring = NESTED_RULES.replace('!F c = k3*3', '!F c = b*3') + '\n!F d = a\n'
        msg = self.error(fstring.replace('c = 0.0', 'c = 0.0\nd = 0.0'), substitute)
        assert '    b = c + 1' in msg
        assert '    c = b*3' in msg
        assert 'a = b*2' not in msg
        assert 'd = a' not in msg


class TestDependencyOrder:
    """``PyscesModel._dependency_order``, used to order the assignment rules."""

    def order(self, depends_on):
        return pysces.PyscesModel._dependency_order(depends_on)

    def test_chain(self):
        assert self.order({'a': ['b'], 'b': ['c'], 'c': ['k3']}) == (
            ['c', 'b', 'a'],
            [],
        )

    def test_independent_names_keep_input_order(self):
        depends_on = {'x': ['k1'], 'a': ['b'], 'y': [], 'b': ['k2']}
        assert self.order(depends_on) == (['x', 'y', 'b', 'a'], [])

    def test_shared_dependency(self):
        depends_on = {'a': ['b', 'c'], 'b': ['c'], 'c': []}
        assert self.order(depends_on) == (['c', 'b', 'a'], [])

    def test_cycle(self):
        # d is behind the cycle a <-> b; e is independent
        depends_on = {'d': ['a'], 'a': ['b'], 'e': [], 'b': ['a']}
        assert self.order(depends_on) == (['e'], ['d', 'a', 'b'])

    def test_self_reference_is_a_cycle(self):
        assert self.order({'a': ['a', 'k1']}) == ([], ['a'])

    def test_empty(self):
        assert self.order({}) == ([], [])


# ---------------------------------------------------------------------------
# Rate rules
# ---------------------------------------------------------------------------

# X0 -> S1 -> X2 with v1 = k1*X0, v2 = k2*S1, plus
#   dp/dt = -kp*p        -> p(t) = p0*exp(-kp*t)
#   dq/dt = R1()         -> q(t) = q0 + k1*X0*t (rate rules can use reactions)
#   !F tot = S1 + p      (assignment rule using a rate-rule variable)
RATE_RULES = '''
FIX: X0 X2
R1:
    X0 = S1
    k1*X0
R2:
    S1 = X2
    k2*S1

RateRule: p {-kp*p}
RateRule: q {R1()}

!F tot = S1 + p

X0 = 1.0
X2 = 0.0
S1 = 0.0
k1 = 1.0
k2 = 0.5
p = 2.0
q = 1.0
kp = 0.3
tot = 0.0
'''

T_END, T_POINTS = 5.0, 11


def rate_rule_expected(t):
    s1 = (1.0 / 0.5) * (1 - np.exp(-0.5 * t))
    p = 2.0 * np.exp(-0.3 * t)
    q = 1.0 + 1.0 * t
    return s1, p, q


def simulate(mod):
    mod.mode_integrator = 'CVODE'
    mod.sim_start, mod.sim_end, mod.sim_points = 0.0, T_END, T_POINTS
    mod.Simulate()
    return mod.data_sim


class TestRateRules:
    """Rate rules are supported with CVODE (assimulo) only."""

    def test_rate_rules_detected(self):
        mod = load(RATE_RULES)
        assert mod.__HAS_RATE_RULES__
        assert sorted(mod.__rate_rules__) == ['p', 'q']
        assert mod.p_init == 2.0 and mod.q_init == 1.0

    @pytest.mark.cvode
    def test_switches_to_cvode(self):
        assert load(RATE_RULES).mode_integrator == 'CVODE'

    @pytest.mark.cvode
    def test_species(self):
        data = simulate(load(RATE_RULES))
        t = data.getTime()
        assert_allclose(
            data.getSpecies()[:, 1], rate_rule_expected(t)[0], rtol=1e-5, atol=1e-8
        )

    @pytest.mark.cvode
    def test_rate_rule_values(self):
        data = simulate(load(RATE_RULES))
        t = data.getTime()
        rules, labels = data.getRules(lbls=True)
        _, p, q = rate_rule_expected(t)
        assert_allclose(rules[:, labels.index('p')], p, rtol=1e-5)
        assert_allclose(rules[:, labels.index('q')], q, rtol=1e-5)

    @pytest.mark.cvode
    def test_rate_rules_in_sim_labels(self):
        data = simulate(load(RATE_RULES))
        labels = data.getAllSimData(lbls=True)[1]
        assert {'p', 'q'} <= set(labels)

    def test_cvode_rhs_derivatives(self):
        # _EvalODE_CVODE is the right-hand side CVODE integrates (full N, no
        # moiety reduction), with the rate-rule variables appended.
        mod = load(RATE_RULES)
        s = np.array([1.0, 2.0, 1.0])  # S1, p, q
        sdot = mod._EvalODE_CVODE(s.copy(), np.zeros(len(mod.reactions)))
        # dS1/dt = k1*X0 - k2*S1, dp/dt = -kp*p, dq/dt = v1
        assert_allclose(sdot, [1.0 - 0.5, -0.3 * 2.0, 1.0])

    @pytest.mark.cvode
    def test_cvode_tracks_rule_of_rate_rule(self):
        data = simulate(load(RATE_RULES))
        t = data.getTime()
        s1, p, _ = rate_rule_expected(t)
        xdata, labels = data.getXData(lbls=True)
        assert_allclose(xdata[:, labels.index('tot')], s1 + p, rtol=1e-5, atol=1e-8)


# ---------------------------------------------------------------------------
# Functions (basic use in a rate equation is covered in test_model_load.py)
# ---------------------------------------------------------------------------

# v2 = twice_mm(V2, S1, K2) = 2*V2*S1/(K2 + S1); with v1 = 1 the steady state
# solves 1 = 8*S1/(1 + S1), i.e. S1 = 1/7.
FUNCTIONS = '''
FIX: X0 X2
Function: mm, V, s, K {
V*s/(K + s)
}
Function: twice_mm, V, s, K {
2*mm(V, s, K)
}
R1:
    X0 = S1
    k1*X0
R2:
    S1 = X2
    twice_mm(V2, S1, K2)

!F f_rule = mm(V2, S1, K2)

X0 = 1.0
X2 = 0.0
S1 = 1.0
k1 = 1.0
V2 = 4.0
K2 = 1.0
f_rule = 0.0
'''


class TestFunctions:
    def test_functions_are_callable(self):
        mod = load(FUNCTIONS)
        assert_allclose(mod.mm(4.0, 1.0, 1.0), 2.0)
        assert_allclose(mod.mm(1.0, 3.0, 1.0), 0.75)

    def test_nested_function(self):
        mod = load(FUNCTIONS)
        assert mod.twice_mm.functions == ['mm']
        assert mod.twice_mm.mm is mod.mm
        assert_allclose(mod.twice_mm(4.0, 1.0, 1.0), 4.0)

    @SUBSTITUTE
    def test_steady_state(self, substitute):
        mod = load(FUNCTIONS, substitute=substitute)
        assert_allclose(mod.R2(), 4.0)  # at S1 = 1
        mod.doState()
        assert mod.__StateOK__
        assert_allclose(mod.S1_ss, 1.0 / 7.0, rtol=1e-8)

    def test_function_in_assignment_rule(self):
        mod = load(FUNCTIONS)
        mod.doState()
        mod.S1 = mod.S1_ss
        mod.Forcing_Function()
        assert_allclose(mod.f_rule, 4.0 * (1 / 7) / (1 + 1 / 7), rtol=1e-8)


# ---------------------------------------------------------------------------
# Piecewise
# ---------------------------------------------------------------------------

# v1 = k1*X0*pw = pw and v2 = k2*S1 = S1, so S1_ss = pw: the steady state
# equals the piece whose condition holds at the steady state itself.
PIECEWISE = '''
FIX: X0 X2
R1:
    X0 = S1
    {rate}
R2:
    S1 = X2
    k2*S1
{rule}
X0 = 1.0
X2 = 0.0
S1 = 0.1
k1 = 1.0
k2 = 1.0
thr = 1.0
pw = 1.0
'''


def piecewise_model(rule, substitute=False):
    fstring = PIECEWISE.format(rate='k1*X0*pw', rule=f'!F pw = {rule}')
    return load(fstring, substitute=substitute)


class TestPiecewise:
    """``piecewise(<value>, <condition>, ..., [<otherwise>])`` in rules.

    Known bugs (strict xfails), user decisions 2026-12-09:

    - P1: a piecewise in a rate equation never works: the PSC parser renames
      it to ``_piecewise_``, which the infix parser takes for an unknown
      function, so every rate evaluation fails and ``State()`` reports a
      steady state with zero fluxes.
    - P2: conditions in prefix form (``gt``, ``lt``, ..., as libSBML writes
      them) become ``operator.gt(...)``, but ``PyscesModel`` does not import
      ``operator``: the rule fails and all rules are disabled.
    - P3: with ``mode_substitute_assignment_rules`` the substituted rate
      equation calls the next piecewise name (``__pw1__`` for ``__pw0__``),
      so every rate evaluation fails and ``State()`` keeps the initial values.
    - P4: without an otherwise value, when no condition holds the piecewise
      is None and ``State()`` raises a TypeError. It should be a clear error
      naming the piecewise.
    """

    @pytest.mark.parametrize(
        'rule, value',
        [
            ('piecewise(2, S1 > thr, 3)', 2.0),
            ('piecewise(2, S1 < thr, 3)', 3.0),
            ('piecewise(0.5, S1 > 5, 2, S1 > thr, 3)', 2.0),
            ('piecewise(2, and(S1 > thr, k1 > 0), 3)', 2.0),
            ('piecewise(2, S1 > 0.05)', 2.0),
        ],
        ids=['first', 'otherwise', 'second-condition', 'and', 'no-otherwise'],
    )
    def test_steady_state(self, rule, value):
        mod = piecewise_model(rule)
        assert len(mod.piecewise_functions) == 1
        mod.doState()
        assert mod.__StateOK__
        assert_allclose([mod.S1_ss, mod.pw], value, rtol=1e-8)

    def test_piecewise_object(self):
        mod = piecewise_model('piecewise(2, S1 > thr, 3)')
        (pw,) = mod.piecewise_functions
        assert pw() == 3.0  # S1 = 0.1
        mod.S1 = 1.5
        assert pw() == 2.0

    @pytest.mark.xfail(strict=True, reason='P1: piecewise in a rate equation')
    def test_rate_equation(self):
        fstring = PIECEWISE.format(rate='k1*X0*piecewise(2, gt(S1, thr), 3)', rule='')
        mod = load(fstring)
        mod.doState()
        assert mod.__StateOK__
        assert_allclose(mod.S1_ss, 2.0, rtol=1e-8)

    @pytest.mark.xfail(strict=True, reason='P2: operator not imported')
    @pytest.mark.parametrize(
        'rule, value',
        [('piecewise(2, gt(S1, thr), 3)', 2.0), ('piecewise(2, lt(S1, thr), 3)', 3.0)],
        ids=['gt', 'lt'],
    )
    def test_prefix_condition(self, rule, value):
        mod = piecewise_model(rule)
        mod.doState()
        assert_allclose([mod.S1_ss, mod.pw], value, rtol=1e-8)

    @pytest.mark.xfail(strict=True, reason='P3: substituted piecewise name')
    def test_substituted(self):
        mod = piecewise_model('piecewise(2, S1 > thr, 3)', substitute=True)
        mod.doState()
        assert mod.__StateOK__
        assert_allclose(mod.S1_ss, 2.0, rtol=1e-8)

    @pytest.mark.xfail(strict=True, reason='P4: no otherwise gives None')
    def test_no_condition_true(self):
        with pytest.raises(Exception, match='otherwise'):
            mod = piecewise_model('piecewise(2, S1 > thr)')
            mod.doState()


# ---------------------------------------------------------------------------
# Initial assignments
# ---------------------------------------------------------------------------

# Initial assignments (``!I``) are evaluated once when the model loads, and
# again by ``ReloadInitFunc()``. The target must also be initialised normally.
INITIAL_ASSIGNMENTS = '''
FIX: X0 X2
R1:
    X0 = S1
    k1*X0
R2:
    S1 = X2
    k3*S1

!I k3 = k2 + 5
!I k4 = k2*2

X0 = 1.0
X2 = 0.0
S1 = 1.0
k1 = 1.0
k2 = 2.0
k3 = 0.0
k4 = 0.0
'''

# k5 uses k3, but is declared first.
CHAINED_INITIAL_ASSIGNMENTS = INITIAL_ASSIGNMENTS.replace(
    '!I k3 = k2 + 5', '!I k5 = k3*2\n!I k3 = k2 + 5'
).replace('k4 = 0.0', 'k4 = 0.0\nk5 = 0.0')


class TestInitialAssignments:
    def test_evaluated_on_load(self):
        mod = load(INITIAL_ASSIGNMENTS)
        assert mod.k3 == 7.0
        assert mod.k4 == 4.0
        assert_allclose(mod.R2(), 7.0)

    def test_reload_init_func(self):
        mod = load(INITIAL_ASSIGNMENTS)
        mod.k2 = 10.0
        assert mod.k3 == 7.0  # not a rule: no automatic update
        mod.ReloadInitFunc()
        assert mod.k3 == 15.0
        assert mod.k4 == 20.0

    def test_failing_init_func_keeps_value(self):
        # current behaviour (no load error yet): warning, and ALL initial
        # assignments are skipped, not only the failing one
        mod = load(INITIAL_ASSIGNMENTS.replace('k2 + 5', 'foo(k2)'))
        assert mod.k3 == 0.0
        assert mod.k4 == 0.0

    @pytest.mark.xfail(strict=True, reason='only a warning, plain value kept')
    def test_failing_init_func_is_a_load_error(self):
        with pytest.raises((ValueError, RuntimeError, AssertionError), match='foo'):
            load(INITIAL_ASSIGNMENTS.replace('k2 + 5', 'foo(k2)'))

    @pytest.mark.xfail(
        strict=True,
        reason='initial assignments are not sorted by dependency '
        '(topolgical_sort in ReloadInitFunc is unfinished)',
    )
    def test_chained_in_any_order(self):
        mod = load(CHAINED_INITIAL_ASSIGNMENTS)
        assert mod.k3 == 7.0
        assert mod.k5 == 14.0
