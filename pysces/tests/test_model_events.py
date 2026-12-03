"""
Events (``Event:``) in ``PysMod``: parsing, the ``Event``/``EventAssignment``
classes, and event handling during CVODE simulations.

PSC syntax::

    Event: <name>, <trigger>[, delay=<float>][, priority=<int>]
           [, persistent=<bool>] { <var> = <formula> ... }

Settings that change behaviour, and are therefore set explicitly here:

- Assimulo availability (``PyscesModel._HAVE_ASSIMULO``): with assimulo, a
  model with events switches to CVODE on load; without it, the events are
  dropped and LSODA ignores them.
- ``mode_integrate_all_odes``: with the reduced ODE system (False, default),
  an event assignment to a rate-rule variable raises ``AssertionError``.
  Event assignments to moiety-conserved species are meant to be evaluated
  with all ODEs (see below).
- ``__settings__['cvode_return_event_timepoints']``: set to True by
  ``InitialiseEvents``; the output then contains the event times as extra
  (duplicated) time points. When False, only ``sim_time`` is returned.

Event assignments to species with compartments (``Species_In_Conc``) are
covered in the compartment tests.

Limitations and known bugs (strict xfails until fixed):

- Event times are only accurate when they fall on an output time point.
  ``EventsProblem.state_events`` returns a 0/1 indicator rather than a
  continuous function, so CVODE locates the switch only to within a step
  (``_TIME_ >= 5.5`` fires at about t = 5.6).
- ``EventsProblem.handle_event`` stores a parameter snapshot (``parvals``)
  after *each* executed event instead of once per event time. With two events
  at the same time, the rates (and tracked assignment rules) after that time
  are recomputed with the parameters after the first event, and that value is
  also left in the model.
- ``_TIME_`` in an event assignment formula: ``EventAssignment.setFormula``
  maps it to ``self.mod._TIME_`` and then adds the ``self.mod.`` prefix as
  well, giving ``self.mod.self.mod._TIME_`` (``AttributeError``). (Triggers
  are fine: they read ``mod._TIME_``, which the integrator sets.)
- Event assignments to moiety-conserved species with the reduced ODE
  system: these should warn and fall back to integrating all ODEs. At present
  an assignment to an independent species keeps the moiety total, so the
  dependent species is recomputed from it (and can become negative), and an
  assignment to a dependent species is ignored with a message.

Intended behaviour (tested): parameter changes made by events persist after
``Simulate()``, so a simulation can be continued with the changed parameters
(e.g. ``__settings__['mode_sim_init'] = 3``).
"""

import contextlib
import io
import textwrap

import numpy as np
import pytest
from numpy.testing import assert_allclose

import pysces
import pysces.PyscesModel as _PyscesModel

pytestmark = pytest.mark.model


def load(fstring, name='events_model'):
    """Load a string model, hiding the load-time messages."""
    with contextlib.redirect_stdout(io.StringIO()):
        return pysces.model(name, loader='string', fString=textwrap.dedent(fstring))


def simulate(mod, end=10.0, points=11, all_odes=None):
    """Run a CVODE simulation and return what it printed."""
    mod.mode_integrator = 'CVODE'
    if all_odes is not None:
        mod.mode_integrate_all_odes = all_odes
    mod.sim_start, mod.sim_end, mod.sim_points = 0.0, end, points
    with contextlib.redirect_stdout(io.StringIO()) as out:
        mod.Simulate()
    return out.getvalue()


# X0 -> S1 -> X2 with v1 = k1*X0, v2 = k2*S1, so from S1(t0) = s0 with
# constant k1: S1(t) = k1*X0/k2 + (s0 - k1*X0/k2)*exp(-k2*(t - t0)).
CHAIN = '''
FIX: X0 X2
R1:
    X0 = S1
    k1*X0
R2:
    S1 = X2
    k2*S1

{events}

X0 = 1.0
X2 = 0.0
S1 = 0.0
k1 = 1.0
k2 = 0.5
p = 0.0
'''
K2 = 0.5


def chain(*events):
    return CHAIN.format(events='\n'.join(events))


def s1_exact(t, k1, s0=0.0, t0=0.0):
    ss = k1 / K2
    return ss + (s0 - ss) * np.exp(-K2 * (t - t0))


def split_at(data, t_event):
    """Return (time, S1) before and after the duplicated event time point."""
    t = data.getTime()
    s1 = data.getSpecies()[:, 1]
    after = np.zeros(len(t), dtype=bool)
    after[np.where(t == t_event)[0][-1] :] = True
    return (t[~after], s1[~after]), (t[after], s1[after])


# ---------------------------------------------------------------------------
# Parsing and initialisation
# ---------------------------------------------------------------------------


class TestEventParsing:
    def test_defaults(self):
        mod = load(chain('Event: ev1, _TIME_ >= 5.0 { S1 = 0.0 }'))
        assert mod.__eDict__['ev1'] == {
            'name': 'ev1',
            'trigger': '_TIME_ >= 5.0',
            'delay': 0.0,
            'persistent': True,
            'priority': None,
            'tsymb': None,
            'assignments': {'S1': '0.0'},
        }

    def test_keywords(self):
        mod = load(
            chain(
                'Event: ev1, _TIME_ >= 2.0, delay=3.0, priority=2, persistent=False'
                ' { S1 = 0.0 }'
            )
        )
        ev = mod.__eDict__['ev1']
        assert (ev['delay'], ev['priority'], ev['persistent']) == (3.0, 2, False)
        assert (mod.ev1.delay, mod.ev1.priority, mod.ev1.persistent) == (3.0, 2, False)

    def test_legacy_positional_delay(self, capsys):
        mod = pysces.model(
            'events_model',
            loader='string',
            fString=chain('Event: ev1, _TIME_ >= 2.0, 3.0 { p = 1.0 }'),
        )
        assert mod.ev1.delay == 3.0
        assert 'deprecation warning' in capsys.readouterr().out

    def test_multiple_assignments(self):
        mod = load(
            chain(
                '''Event: ev1, _TIME_ >= 5.0 {
                S1 = 0.0
                k1 = 2*k1
                }'''
            )
        )
        assert mod.__eDict__['ev1']['assignments'] == {'S1': '0.0', 'k1': '2*k1'}
        assert [a.variable for a in mod.ev1.assignments] == ['S1', 'k1']

    def test_invalid_attribute(self):
        with pytest.raises(AssertionError, match='invalid event attribute'):
            load(chain('Event: ev1, _TIME_ >= 2.0, colour=red { p = 1.0 }'))

    def test_too_many_positional_arguments(self):
        with pytest.raises(ValueError, match='invalid event syntax'):
            load(chain('Event: ev1, _TIME_ >= 2.0, 1.0, 2.0 { p = 1.0 }'))

    # without assimulo the events are dropped at load time, see
    # TestIntegratorSelection.test_without_assimulo_events_are_ignored
    @pytest.mark.cvode
    def test_initialise_events(self):
        mod = load(
            chain(
                'Event: ev1, _TIME_ >= 5.0 { S1 = 0.0 }',
                'Event: ev2, S1 > 1.5 { p = 1.0 }',
            )
        )
        assert mod.__HAS_EVENTS__
        assert [ev.name for ev in mod.__events__] == ['ev1', 'ev2']
        assert isinstance(mod.ev1, _PyscesModel.Event)
        assert mod.__settings__['cvode_return_event_timepoints']

    def test_no_events(self):
        mod = load(chain())
        assert not mod.__HAS_EVENTS__
        assert mod.__events__ == []


# ---------------------------------------------------------------------------
# Event and EventAssignment objects (no integrator needed)
# ---------------------------------------------------------------------------


def event(mod, trigger, delay=0.0, persistent=True):
    """A stand-alone event on ``mod`` that sets p = 1 when it fires."""
    ev = _PyscesModel.Event('ev', mod)
    ev.__DEBUG__ = False
    ev.setTrigger(trigger, delay)
    ev.setPersistent(persistent)
    ev.setAssignment('p', '1.0')
    return ev


def at(ev, t):
    """Evaluate ``ev`` at time t.

    The trigger code reads ``mod._TIME_`` (set by the integrator before each
    call), not the ``time`` argument, so set both.
    """
    ev.mod._TIME_ = t
    return ev(t)


class TestEventObject:
    def test_trigger_reads_model_time(self):
        ev = event(load(chain()), '_TIME_ >= 2.0')
        assert ev.code_string == 'self.state=self.mod._TIME_ >= 2.0'

    def test_fires_on_rising_edge_only(self):
        ev = event(load(chain()), '_TIME_ >= 2.0')
        assert not at(ev, 1.0)
        assert at(ev, 2.0) and ev._assign_now
        ev._assign_now = False
        assert not at(ev, 3.0)  # still true, but no new transition
        assert not at(ev, 1.0)  # trigger goes false again
        assert at(ev, 2.5)  # and fires on the next transition

    def test_trigger_on_model_variable(self):
        mod = load(chain())
        ev = event(mod, 'S1 > 1.5')
        mod.S1 = 1.0
        assert not at(ev, 0.0)
        mod.S1 = 2.0
        assert at(ev, 0.0)

    def test_delay(self):
        ev = event(load(chain()), '_TIME_ >= 2.0', delay=3.0)
        assert at(ev, 2.0)  # trigger seen ...
        assert not ev._assign_now  # ... assignment waits for the delay
        assert not at(ev, 4.0)
        assert at(ev, 5.0) and ev._assign_now

    @pytest.mark.parametrize('persistent', [True, False])
    def test_persistent(self, persistent):
        # The trigger is true on [2, 3) only and the delay ends at t = 4.
        ev = event(
            load(chain()),
            '_TIME_ >= 2.0 and _TIME_ < 3.0',
            delay=2.0,
            persistent=persistent,
        )
        at(ev, 2.0)
        at(ev, 3.0)
        assert at(ev, 4.0)
        assert ev._assign_now is persistent

    def test_reset(self):
        ev = event(load(chain()), '_TIME_ >= 2.0')
        at(ev, 2.0)
        ev.reset()
        assert (ev.state, ev.state0, ev._TIME_) == (False, False, 0.0)

    def test_assignment(self):
        mod = load(chain())
        mod.k1 = 2.0
        ass = _PyscesModel.EventAssignment('S1', mod)
        ass.setVariable('S1')
        ass.setFormula('k1*S1 + 1')
        mod.S1 = 4.0
        ass.evaluateAssignment()
        assert ass.value == 9.0
        assert ass()
        assert mod.S1 == 9.0

    @pytest.mark.xfail(
        raises=AttributeError,
        strict=True,
        reason='_TIME_ in an event assignment becomes self.mod.self.mod._TIME_',
    )
    def test_assignment_uses_time(self):
        mod = load(chain())
        mod._TIME_ = 4.0
        ass = _PyscesModel.EventAssignment('S1', mod)
        ass.setFormula('k1*_TIME_ + 1')
        ass.evaluateAssignment()
        assert ass.value == 5.0


# ---------------------------------------------------------------------------
# Integrator selection
# ---------------------------------------------------------------------------

RESET_AT_5 = chain('Event: reset, _TIME_ >= 5.0 { S1 = 0.0 }')


class TestIntegratorSelection:
    @pytest.mark.cvode
    def test_switches_to_cvode(self):
        assert load(RESET_AT_5).mode_integrator == 'CVODE'

    def test_without_assimulo_events_are_ignored(self, monkeypatch):
        monkeypatch.setattr(_PyscesModel, '_HAVE_ASSIMULO', False)
        mod = load(RESET_AT_5)
        assert mod.mode_integrator == 'LSODA'
        assert mod.__events__ == []
        mod.sim_end, mod.sim_points = 10.0, 11
        with contextlib.redirect_stdout(io.StringIO()):
            mod.Simulate()
        t = mod.data_sim.getTime()
        assert_allclose(
            mod.data_sim.getSpecies()[:, 1], s1_exact(t, 1.0), rtol=1e-5, atol=1e-8
        )


# ---------------------------------------------------------------------------
# Simulation with events (CVODE)
# ---------------------------------------------------------------------------


@pytest.mark.cvode
class TestEventSimulation:
    def test_species_assignment(self):
        mod = load(RESET_AT_5)
        simulate(mod)
        assert mod._problem.event_times == [5.0]
        (t1, s1), (t2, s2) = split_at(mod.data_sim, 5.0)
        assert_allclose(s1, s1_exact(t1, 1.0), rtol=1e-5, atol=1e-8)
        assert_allclose(s2, s1_exact(t2, 1.0, t0=5.0), rtol=1e-5, atol=1e-8)

    def test_parameter_assignment_and_rates(self):
        mod = load(chain('Event: ev, _TIME_ >= 5.0 { k1 = 2*k1 }'))
        simulate(mod)
        (t1, s1), (t2, s2) = split_at(mod.data_sim, 5.0)
        assert_allclose(s1, s1_exact(t1, 1.0), rtol=1e-5, atol=1e-8)
        assert_allclose(
            s2, s1_exact(t2, 2.0, s0=s1_exact(5.0, 1.0), t0=5.0), rtol=1e-5
        )
        # v1 = k1*X0 is recomputed with the parameters of each segment
        v1 = mod.data_sim.getRates()[:, 1]
        assert_allclose(v1, np.where(np.arange(len(v1)) < len(t1), 1.0, 2.0))

    @pytest.mark.xfail(
        raises=AttributeError,
        strict=True,
        reason='_TIME_ in an event assignment becomes self.mod.self.mod._TIME_',
    )
    def test_assignment_uses_time(self):
        mod = load(chain('Event: ev, _TIME_ >= 4.0 { S1 = _TIME_ }'))
        simulate(mod)
        (_, _), (t2, s2) = split_at(mod.data_sim, 4.0)
        assert_allclose(s2, s1_exact(t2, 1.0, s0=4.0, t0=4.0), rtol=1e-5)

    def test_delay(self):
        mod = load(chain('Event: ev, _TIME_ >= 2.0, delay=3.0 { S1 = 0.0 }'))
        simulate(mod)
        assert mod._problem.event_times == [2.0, 5.0]
        (_, _), (t2, s2) = split_at(mod.data_sim, 5.0)
        assert_allclose(s2, s1_exact(t2, 1.0, t0=5.0), rtol=1e-5, atol=1e-8)

    @pytest.mark.parametrize('persistent', [True, False])
    def test_persistent(self, persistent):
        mod = load(
            chain(
                'Event: ev, _TIME_ >= 2.0 and _TIME_ < 3.0, delay=2.0,'
                f' persistent={persistent} {{ p = 1.0 }}'
            )
        )
        simulate(mod)
        assert mod.p == (1.0 if persistent else 0.0)

    def test_species_trigger(self):
        # S1 = 2*(1 - exp(-t/2)) reaches 1.5 at t = 2*ln(4); it is then reset
        # and the event fires again. The event time is located only to within
        # a step (see the module docstring), hence the loose tolerance.
        mod = load(chain('Event: ev, S1 > 1.5 { S1 = 0.0 }'))
        simulate(mod)
        assert len(mod._problem.event_times) == 3
        assert_allclose(mod._problem.event_times[0], 2 * np.log(4), rtol=2e-2)
        assert mod.data_sim.getSpecies()[:, 1].max() < 1.55

    def test_event_timepoints_returned(self):
        mod = load(RESET_AT_5)
        simulate(mod)
        t = mod.data_sim.getTime()
        assert len(t) == 12 and list(t).count(5.0) == 2

    def test_event_timepoints_not_returned(self):
        mod = load(chain('Event: ev, _TIME_ >= 5.0 { k1 = 2*k1 }'))
        mod.__settings__['cvode_return_event_timepoints'] = False
        simulate(mod)
        t = mod.data_sim.getTime()
        assert_allclose(t, np.linspace(0, 10, 11))
        # the output point at t = 5 holds the values from before the event
        assert_allclose(mod.data_sim.getRates()[:, 1], np.where(t <= 5.0, 1.0, 2.0))
        expected = np.where(
            t <= 5.0, s1_exact(t, 1.0), s1_exact(t, 2.0, s0=s1_exact(5.0, 1.0), t0=5.0)
        )
        assert_allclose(mod.data_sim.getSpecies()[:, 1], expected, rtol=1e-5)

    def test_priority_order(self):
        mod = load(
            chain(
                'Event: low, _TIME_ >= 4.0, priority=1 { p = 1.0 }',
                'Event: high, _TIME_ >= 4.0, priority=2 { p = 2.0 }',
            )
        )
        out = simulate(mod)
        assert out.index('executing high') < out.index('executing low')

    def test_assignment_rule_follows_event(self):
        mod = load(chain('Event: ev, _TIME_ >= 5.0 { k1 = 3.0 }', '!F a = 2*k1', 'a = 0.0'))
        simulate(mod)
        xdata, labels = mod.data_sim.getXData(lbls=True)
        (t1, _), _ = split_at(mod.data_sim, 5.0)
        expected = np.where(np.arange(len(xdata)) < len(t1), 2.0, 6.0)
        assert_allclose(xdata[:, labels.index('a')], expected)

    @pytest.mark.xfail(
        strict=True, reason='event times are located only to within a CVODE step'
    )
    def test_event_time_off_grid(self):
        mod = load(chain('Event: ev, _TIME_ >= 5.5 { S1 = 0.0 }'))
        simulate(mod)
        assert_allclose(mod._problem.event_times, [5.5], rtol=1e-6)

    @pytest.mark.xfail(
        strict=True,
        reason='handle_event stores parameters once per event, not per event time',
    )
    def test_simultaneous_events_final_parameters(self):
        mod = load(
            chain(
                'Event: first, _TIME_ >= 4.0, priority=2 { k1 = 2.0 }',
                'Event: second, _TIME_ >= 4.0, priority=1 { k1 = 3.0 }',
            )
        )
        simulate(mod)
        assert mod.k1 == 3.0
        assert_allclose(mod.data_sim.getRates()[-1, 1], 3.0)

    def test_continue_with_changed_parameters(self):
        # Parameter changes made by events are kept after Simulate() (intended),
        # so a continued simulation (mode_sim_init = 3: start from the last
        # point of the previous one) uses the new values.
        mod = load(chain('Event: ev, _TIME_ >= 5.0 { k1 = 2*k1 }'))
        simulate(mod)
        assert mod.k1 == 2.0
        s_end = mod.data_sim.getSpecies()[-1, 1]
        mod.__settings__['mode_sim_init'] = 3
        simulate(mod)
        (t1, s1), _ = split_at(mod.data_sim, 5.0)
        assert_allclose(s1, s1_exact(t1, 2.0, s0=s_end), rtol=1e-5)
        assert_allclose(mod.data_sim.getRates()[: len(t1), 1], 2.0)
        assert mod.k1 == 4.0  # the event fired again


# ---------------------------------------------------------------------------
# Events with moiety conservation and rate rules (CVODE)
# ---------------------------------------------------------------------------

# A + X0 -> B -> A + X3, moiety A + B = T (T = 1 initially); A is
# independent, B dependent. With k1 = k2 = X0 = 1, dA/dt = T - 2*A, so from
# A(5) = a5: A(t) = T/2 + (a5 - T/2)*exp(-2*(t - 5)).
MOIETY = '''
FIX: X0 X3
R1:
    X0 + A = B
    k1*X0*A
R2:
    B = A + X3
    k2*B

Event: ev, _TIME_ >= 5.0 {{ {var} = 2.0 }}

X0 = 1.0
X3 = 0.0
A = 1.0
B = 0.0
k1 = 1.0
k2 = 1.0
'''


def a_exact(t, total, a5):
    return total / 2 + (a5 - total / 2) * np.exp(-2 * (t - 5.0))


def values_at_event(mod):
    """(A, B) just before and just after the event at t = 5."""
    t = mod.data_sim.getTime()
    s = mod.data_sim.getSpecies()[:, 1:]
    i = np.where(t == 5.0)[0]
    return s[i[0]], s[i[-1]]


@pytest.mark.cvode
class TestEventsWithMoieties:
    def test_structure(self):
        mod = load(MOIETY.format(var='A'))
        assert mod.L0matrix.getLabels() == (['B'], ['A'])

    @pytest.mark.parametrize(
        'all_odes',
        [
            True,
            pytest.param(
                False,
                marks=pytest.mark.xfail(
                    strict=True,
                    reason='events on moiety species should fall back to all ODEs',
                ),
            ),
        ],
        ids=['all-odes', 'reduced-odes'],
    )
    @pytest.mark.parametrize('var', ['A', 'B'])
    def test_assignment(self, var, all_odes):
        # The assignment changes the moiety total. With the reduced system
        # PySCeS should warn and integrate all ODEs instead.
        mod = load(MOIETY.format(var=var))
        out = simulate(mod, all_odes=all_odes)
        if not all_odes:
            assert 'mode_integrate_all_odes' in out
        before, after = values_at_event(mod)
        expected = before.copy()
        expected['AB'.index(var)] = 2.0
        assert_allclose(after, expected)
        a10 = a_exact(10.0, after.sum(), after[0])
        assert_allclose(
            mod.data_sim.getSpecies()[-1, 1:], [a10, after.sum() - a10], rtol=1e-5
        )

RATE_RULE = '''
FIX: X0 X2
R1:
    X0 = S1
    k1*X0
R2:
    S1 = X2
    k2*S1

RateRule: p {-kp*p}
Event: ev, _TIME_ >= 5.0 { p = 2.0 }

X0 = 1.0
X2 = 0.0
S1 = 0.0
k1 = 1.0
k2 = 0.5
p = 2.0
kp = 0.3
'''


@pytest.mark.cvode
class TestEventsWithRateRules:
    def test_needs_all_odes(self):
        mod = load(RATE_RULE)
        with pytest.raises(AssertionError, match='mode_integrate_all_odes'):
            simulate(mod, all_odes=False)

    def test_rate_rule_assignment(self):
        mod = load(RATE_RULE)
        simulate(mod, all_odes=True)
        t = mod.data_sim.getTime()
        rules, labels = mod.data_sim.getRules(lbls=True)
        p = rules[:, labels.index('p')]
        i = np.where(t == 5.0)[0][-1]
        assert_allclose(p[:i], 2.0 * np.exp(-0.3 * t[:i]), rtol=1e-5)
        assert_allclose(p[i:], 2.0 * np.exp(-0.3 * (t[i:] - 5.0)), rtol=1e-5)
