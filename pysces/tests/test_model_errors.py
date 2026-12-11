"""
Error paths in ``PysMod``: invalid input, failed steady states and
simulations, and invalid arguments to the analysis methods.

Covered elsewhere (not repeated here): PSC syntax errors and the
uninitialised-parameter warning (``test_model_load.py``), the missing-file
prompt (``test_model_load.py``), steady-state solver failure, fallback,
``mode_state_nan_on_fail`` and invalid ``mode_solver`` (``test_model_steadystate.py``),
LSODA failure (``test_model_simulation.py``), ``Write_array`` dimension checks
(``test_model_show.py``).

Intended behaviour (tested as such):

- A ``FIX:`` species that occurs in no reaction is accepted as a fixed species
  (with a load warning).
- A model in which no variable species changes in any reaction (all-zero N,
  e.g. a species that only acts as a catalyst) fails to load with a
  ``ValueError`` that suggests declaring such species fixed.
- ``sim_end < sim_start`` integrates backwards in time.
- ``Scan1`` records invalid steady states in ``__scan_errors_par__``/``_idx__``;
  ``scan1_nan_on_bad`` (default True) replaces their rows with NaN and
  ``scan1_dropbad`` drops them.

Known bugs (strict xfails until fixed), user decisions 2026-12-02:

1. An empty model string raises ``ValueError: negative seek position -1``
   instead of the ``Input File Error`` that a comment-only model gives.
2. Uninitialised parameters (or undefined symbols in a rate equation) are set
   to None with a load warning, but ``State()``/``doSim()`` then raise an
   unclear ``TypeError``. They should raise a clear error naming the symbol.
3. A species without an initial value is set to None with a load warning,
   but ``State()`` then quietly returns NaN. It should raise a clear error
   naming the species.
4. An undefined function in a rate equation loads silently; ``State()`` prints
   ``REq evaluation failure`` but then reports a valid steady state.
5. Two reactions with the same name: one is silently dropped.
6. Cyclic assignment rules load with ``Assignment rule error (disabling all
   rules)``; this should be a load error naming the cycle.
7. ``Scan1`` with an invalid ``scan_in`` raises ``UnboundLocalError``.
8. An invalid ``mode_integrator`` raises ``UnboundLocalError``.
9. A failed CVODE simulation raises assimulo's ``CVodeError``; it should be
   flagged like LSODA (message, ``IS_VALID`` False, NaN).
10. ``Scan1`` with ``scan1_dropbad`` where every point is invalid gives an
    all-zeros ``scan_res`` (looks like data); it should have 0 rows.
11. Backwards integration (``sim_end < sim_start``) works with LSODA, but
    with CVODE it raises ``IndexError`` inside assimulo. This is a PySCeS
    wrapper bug, not a CVODE limitation: assimulo's CVode integrates backwards
    correctly with ``t0`` set and ``solver.backward = True`` (checked
    2026-12-02), but ``PysMod.CVODE`` neither passes ``t0=sim_start`` to
    ``EventsProblem`` nor sets ``backward``. The missing ``t0`` also breaks
    forward CVODE simulations with ``sim_start > 0``
    (``test_model_simulation.py::TestTimeGrid::test_start_time``).
"""

import contextlib
import io
import textwrap

import numpy as np
import pytest
from numpy.testing import assert_allclose

import pysces

pytestmark = pytest.mark.model

# Constant supply k1 into S1, saturable removal with capacity V. A steady state
# (S1 = K*k1/(V - k1)) exists only for k1 < V.
SAT = '''
FIX: X0 X2

R1:
    X0 > S1
    k1

R2:
    S1 > X2
    V*S1/(K + S1)

k1 = 1.0
V = 2.0
K = 1.0
X0 = 1.0
X2 = 0.0
S1 = 1.0
'''


def s1_ss(k1, V=2.0, K=1.0):
    return K * k1 / (V - k1)


def quiet(func, *args, **kwargs):
    """Call func, return (result, printed output)."""
    with contextlib.redirect_stdout(io.StringIO()) as out:
        res = func(*args, **kwargs)
    return res, out.getvalue()


def load(fstring, name='err_model'):
    """Load a string model, return (model, printed output)."""
    return quiet(pysces.model, name, loader='string', fString=textwrap.dedent(fstring))


@pytest.fixture
def sat():
    return load(SAT, name='sat')[0]


@pytest.fixture
def no_ss(sat):
    """The SAT model with supply larger than removal capacity."""
    sat.k1 = 3.0
    return sat


# ---------------------------------------------------------------------------
# Invalid model input
# ---------------------------------------------------------------------------


class TestInvalidInput:
    def test_comment_only(self):
        with pytest.raises(AssertionError, match='Input File Error'):
            load('# nothing here\n', name='comment_only')

    @pytest.mark.xfail(strict=True, reason='ValueError: negative seek position')
    def test_empty_string(self):
        with pytest.raises(AssertionError, match='Input File Error'):
            load('', name='empty')

    def test_no_reactions(self):
        with pytest.raises(AssertionError, match='0 reactions'):
            load('k1 = 1.0\n', name='no_reactions')

    def test_no_species_changes(self):
        # A only acts as a catalyst, so N is all zero
        catalyst_only = '''
        FIX: X0 X1

        R1:
            A + X0 > A + X1
            k1*A*X0

        A = 1.0
        X0 = 1.0
        X1 = 0.0
        k1 = 1.0
        '''
        with pytest.raises(ValueError, match='declared fixed'):
            load(catalyst_only, name='catalyst_only')

    def test_undefined_symbol_warns(self):
        mod, out = load(SAT.replace('(K + S1)', '(Kx + S1)'), name='undef_sym')
        assert 'parameter "Kx"  has not been initialised' in out
        assert mod.Kx is None

    @pytest.mark.parametrize('method', ['State', 'doSim'])
    @pytest.mark.xfail(strict=True, reason='unclear TypeError (NoneType)')
    def test_uninitialised_parameter_clear_error(self, method):
        mod, _ = load(SAT.replace('V = 2.0\n', ''), name='no_V')
        with pytest.raises((ValueError, RuntimeError, AssertionError), match='V'):
            quiet(getattr(mod, method))

    def test_uninitialised_species_warns(self):
        mod, out = load(SAT.replace('S1 = 1.0\n', ''), name='no_S1')
        assert 'species "S1" has not been initialised' in out
        assert mod.S1 is None

    @pytest.mark.xfail(strict=True, reason='State() quietly returns NaN')
    def test_uninitialised_species_clear_error(self):
        mod, _ = load(SAT.replace('S1 = 1.0\n', ''), name='no_S1')
        with pytest.raises((ValueError, RuntimeError, AssertionError), match='S1'):
            quiet(mod.State)

    def test_uninitialised_species_invalid_state(self):
        # current behaviour (no clear error yet): at least the state is invalid
        mod, _ = load(SAT.replace('S1 = 1.0\n', ''), name='no_S1')
        quiet(mod.State)
        assert not mod.__StateOK__

    @pytest.mark.xfail(strict=True, reason='State() reports a valid steady state')
    def test_undefined_function(self):
        mod, _ = load(SAT.replace('V*S1/(K + S1)', 'foo(V, S1)'), name='undef_fn')
        _, out = quiet(mod.State)
        assert 'REq evaluation failure' in out
        assert not mod.__StateOK__

    @pytest.mark.xfail(strict=True, reason='one reaction is silently dropped')
    def test_duplicate_reaction_name(self):
        with pytest.raises((AssertionError, ValueError, RuntimeError)):
            load(SAT.replace('R2:', 'R1:'), name='dup_reaction')

    def test_unused_fixed_species(self):
        # intended: accepted as a fixed species
        mod, out = load(SAT.replace('FIX: X0 X2', 'FIX: X0 X2 X9'), name='fix_x9')
        assert 'species "X9" (fixed) does not occur in any reaction' in out
        assert 'X9' in mod.fixed_species
        assert 'X9' not in mod.species
        quiet(mod.State)
        assert mod.__StateOK__
        assert_allclose(mod.state_species, [s1_ss(1.0)], rtol=1e-8)

    @pytest.mark.xfail(strict=True, reason='rules are disabled with a warning')
    def test_cyclic_assignment_rules(self):
        cyclic = SAT + '\n!F a = b + 1\n!F b = a*2\n'
        with pytest.raises((AssertionError, ValueError, RuntimeError), match='cycl'):
            load(cyclic, name='cyclic_rules')


# ---------------------------------------------------------------------------
# Steady state that does not exist
# ---------------------------------------------------------------------------


class TestNoSteadyState:
    def test_reference_steady_state(self, sat):
        quiet(sat.State)
        assert sat.__StateOK__
        assert_allclose(sat.state_species, [s1_ss(1.0)], rtol=1e-8)

    def test_state_invalid(self, no_ss):
        _, out = quiet(no_ss.State)
        assert not no_ss.__StateOK__
        assert 'STATE calculation failed' in out
        assert 'WARNING: invalid steady state solution' in out

    @pytest.mark.parametrize('method', ['doMca', 'doEigen'])
    def test_analysis_refuses_invalid_state(self, no_ss, method):
        with pytest.raises(AssertionError, match='Invalid steady state'):
            quiet(getattr(no_ss, method))

    def test_simulation_still_runs(self, no_ss):
        # S1 grows without bound (rate k1 - V for large S1), no failure
        quiet(no_ss.doSim, 10.0, 5)
        assert no_ss.IS_VALID
        s1 = no_ss.data_sim.getSpecies()[:, 1]
        assert np.all(np.diff(s1) > 0)


# ---------------------------------------------------------------------------
# Scan1 with invalid steady states and invalid arguments
# ---------------------------------------------------------------------------

SCAN_K1 = np.array([1.0, 1.5, 3.0, 4.0])  # no steady state for k1 >= V = 2


def scan1(mod, scan_in='k1', scan_out=('J_R1', 'S1_ss'), values=SCAN_K1):
    mod.scan_in = scan_in
    mod.scan_out = list(scan_out)
    return quiet(mod.Scan1, values)[1]


class TestScan1Errors:
    def test_invalid_states_recorded(self, sat):
        out = scan1(sat)
        assert sat.__scan_errors_par__ == [3.0, 4.0]
        assert sat.__scan_errors_idx__ == [2, 3]
        assert '2 invalid steady states detected at k1 values' in out

    def test_nan_on_bad_default(self, sat):
        assert sat.__settings__['scan1_nan_on_bad']
        scan1(sat)
        assert sat.scan_res.shape == (4, 3)
        assert_allclose(sat.scan_res[:2, 0], [1.0, 1.5])
        assert_allclose(sat.scan_res[:2, 1], [1.0, 1.5])  # J_R1 = k1
        assert_allclose(sat.scan_res[:2, 2], [s1_ss(1.0), s1_ss(1.5)], rtol=1e-8)
        assert np.all(np.isnan(sat.scan_res[2:]))

    def test_keep_bad_values(self, sat):
        sat.__settings__['scan1_nan_on_bad'] = False
        scan1(sat)
        assert sat.scan_res.shape == (4, 3)
        assert_allclose(sat.scan_res[2:, 0], [3.0, 4.0])  # parameter values kept
        assert np.all(np.isfinite(sat.scan_res))
        assert sat.__scan_errors_idx__ == [2, 3]

    def test_drop_bad(self, sat):
        sat.__settings__['scan1_dropbad'] = 1
        out = scan1(sat)
        assert 'Dropping invalid steady states' in out
        assert sat.scan_res.shape == (2, 3)
        assert_allclose(sat.scan_res[:, 0], [1.0, 1.5])
        assert sat.__scan_errors_par__ is None

    @pytest.mark.xfail(strict=True, reason='all-zeros scan_res of full shape')
    def test_drop_bad_all_invalid(self, sat):
        sat.__settings__['scan1_dropbad'] = 1
        scan1(sat, values=np.array([3.0, 4.0]))
        assert sat.scan_res.shape[0] == 0

    def test_invalid_scan_out(self, sat):
        with pytest.raises(AssertionError, match='mod.scan_out'):
            scan1(sat, scan_out=['J_Rx'])

    def test_invalid_scan_out_dropped(self, sat):
        out = scan1(sat, scan_out=['J_R1', 'J_Rx'], values=SCAN_K1[:2])
        assert 'J_Rx is not a valid attribute' in out
        assert sat.scan_out == ['J_R1']
        assert sat.scan_res.shape == (2, 2)

    def test_scan_in_in_scan_out_dropped(self, sat):
        out = scan1(sat, scan_out=['J_R1', 'k1'], values=SCAN_K1[:2])
        assert 'k1  is mod.scan_in' in out
        assert sat.scan_out == ['J_R1']

    @pytest.mark.xfail(strict=True, reason='UnboundLocalError')
    def test_invalid_scan_in(self, sat):
        with pytest.raises(
            (NameError, ValueError, RuntimeError, AssertionError), match='kxx'
        ):
            scan1(sat, scan_in='kxx')


class TestOtherArguments:
    def test_scan2d_invalid_parameter(self, sat):
        with pytest.raises(RuntimeError, match='"kx" is not a valid model attribute'):
            sat.Scan2D(['kx', 1, 2, 3], ['k1', 1, 2, 3], ['J_R1'])

    @pytest.mark.external
    def test_pitcon_invalid_parameter(self, sat, require_pitcon):
        with pytest.raises(NameError, match="'kx' is not a parameter"):
            sat.PITCON('kx')

    @pytest.mark.external
    def test_pitcon_parameter_not_string(self, sat, require_pitcon):
        with pytest.raises(AssertionError, match='scanpar must be a <string>'):
            sat.PITCON(1)

    @pytest.mark.external
    def test_pitcon_rate_rules(self, require_pitcon):
        mod, _ = load(SAT + '\np = 1.0\nkp = 0.1\nRateRule: p {-kp*p}\n', name='rr')
        with pytest.raises(NotImplementedError, match='RateRules'):
            mod.PITCON('k1')

    def test_serial_decode_missing(self, sat, tmp_path):
        sat.__settings__['serial_dir'] = str(tmp_path)
        with pytest.raises(RuntimeError, match='does not exist'):
            sat.SerialDecode('nothing')

    def test_simplot_invalid_plot(self, sat):
        quiet(sat.doSim, 1.0, 3)
        with pytest.raises(RuntimeError, match='Plot must be one of'):
            sat.SimPlot(plot='foo')


# ---------------------------------------------------------------------------
# Simulation
# ---------------------------------------------------------------------------


class TestSimulationErrors:
    @pytest.mark.xfail(strict=True, reason='UnboundLocalError')
    def test_invalid_integrator(self, sat):
        sat.mode_integrator = 'FOO'
        with pytest.raises((ValueError, RuntimeError, AssertionError), match='FOO'):
            quiet(sat.doSim, 1.0, 3)

    @pytest.mark.parametrize(
        'integrator',
        [
            'LSODA',
            pytest.param(
                'CVODE',
                marks=[
                    pytest.mark.cvode,
                    pytest.mark.xfail(
                        strict=True, reason='CVODE: t0 and backward not set'
                    ),
                ],
            ),
        ],
    )
    def test_backwards_in_time(self, integrator):
        # intended: sim_end < sim_start integrates backwards. With linear
        # removal, dS1/dt = k1 - V*S1, so
        # S1(t) = k1/V + (S1(t0) - k1/V)*exp(-V*(t - t0)), t0 = sim_start.
        mod, _ = load(SAT.replace('V*S1/(K + S1)', 'V*S1'), name='linear_sat')
        mod.mode_integrator = integrator
        mod.sim_start = 2.0
        mod.sim_end = 0.0
        mod.sim_points = 5
        quiet(mod.Simulate)
        assert mod.IS_VALID
        t = mod.data_sim.getTime()
        assert_allclose(t, [2.0, 1.5, 1.0, 0.5, 0.0])
        exact = 0.5 + (1.0 - 0.5) * np.exp(-2.0 * (t - 2.0))
        assert_allclose(mod.data_sim.getSpecies()[:, 1], exact, rtol=1e-5)

    @pytest.mark.cvode
    @pytest.mark.xfail(strict=True, reason='CVodeError is raised')
    def test_cvode_failure_flagged(self):
        # S1 grows without bound: dS1/dt = k1 + V*S1**2 blows up at finite time
        mod, _ = load(SAT.replace('V*S1/(K + S1)', '-V*S1**2'), name='blowup')
        mod.mode_integrator = 'CVODE'
        quiet(mod.doSim, 100.0, 11)
        assert not mod.IS_VALID
        assert np.any(np.isnan(mod.data_sim.getSpecies()[:, 1:]))
