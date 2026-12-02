"""
Time simulation: ``PysMod.Simulate``/``doSim`` with LSODA and CVODE, the time
grid, initialisation modes, LSODA failure handling and the ``data_sim``
(``IntegrationDataObj``) and ``mod.sim`` output.

Settings that change behaviour, and are therefore set explicitly here:

- ``mode_integrator``: LSODA (default) or CVODE (assimulo).
- ``mode_integrate_all_odes``: with CVODE, integrate all ODEs instead of the
  reduced (moiety-independent) system; LSODA ignores it with a note.
- ``__settings__['mode_sim_init']``: 0 initial values, 1 small values,
  2 previous steady state, 3 last point of the previous simulation.
- ``Simulate(userinit=...)``: 0 builds ``sim_time`` from
  ``sim_start``/``sim_end``/``sim_points``; 1 uses a user ``sim_time``;
  2 uses a user ``sim_time`` and the initial values in ``mod.__inspec__``.
- ``custom_datatype`` (``mod.enableDataPandas``): ``mod.sim`` is a pandas
  DataFrame or a numpy recarray.

Events, rules and compartments are tested in their own files.

Known bugs (strict xfails until fixed):

- ``sim_points = 1`` is "corrected" to the float 2.0, and ``numpy.linspace``
  then raises ``TypeError``.
- ``mode_sim_init = 2`` raises ``ValueError`` once a steady state exists
  (``self.state_species != None`` compares a numpy array; same bug as
  ``mode_state_init = 3`` in ``State()``).
"""

import contextlib
import io
import textwrap

import numpy as np
import pytest
from numpy.testing import assert_allclose

import pysces

pytestmark = pytest.mark.model

MODELS = ['linear1', 'branch1', 'moiety1']

INTEGRATORS = pytest.mark.parametrize(
    'integrator', ['LSODA', pytest.param('CVODE', marks=pytest.mark.cvode)]
)


def quiet(func, *args, **kwargs):
    """Call func and return what it printed."""
    with contextlib.redirect_stdout(io.StringIO()) as out:
        func(*args, **kwargs)
    return out.getvalue()


def simulate(mod, end=10.0, points=11, integrator=None, start=0.0):
    if integrator is not None:
        mod.mode_integrator = integrator
    mod.sim_start, mod.sim_end, mod.sim_points = start, end, points
    return quiet(mod.Simulate)


# X0 -> S1 -> X2 with v1 = k1*X0, v2 = k2*S1:
# S1(t) = k1*X0/k2 + (S1(t0) - k1*X0/k2)*exp(-k2*(t - t0)).
CHAIN = '''
FIX: X0 X2
R1:
    X0 = S1
    k1*X0
R2:
    S1 = X2
    k2*S1

X0 = 1.0
X2 = 0.0
S1 = 0.5
k1 = 1.0
k2 = 0.5
'''


def s1_exact(t, s0=0.5, t0=0.0):
    return 2.0 + (s0 - 2.0) * np.exp(-0.5 * (np.asarray(t) - t0))


@pytest.fixture
def chain():
    with contextlib.redirect_stdout(io.StringIO()):
        return pysces.model(
            'simulation_chain', loader='string', fString=textwrap.dedent(CHAIN)
        )


@pytest.fixture(params=MODELS)
def test_model(request):
    return request.getfixturevalue(request.param)


# ---------------------------------------------------------------------------
# Integrators
# ---------------------------------------------------------------------------


class TestIntegrators:
    @INTEGRATORS
    def test_exact_solution(self, chain, integrator):
        simulate(chain, integrator=integrator)
        t = chain.data_sim.getTime()
        assert_allclose(t, np.linspace(0, 10, 11))
        assert_allclose(chain.data_sim.getSpecies()[:, 1], s1_exact(t), rtol=1e-5)
        # rates: v1 = k1*X0 = 1, v2 = k2*S1
        rates = chain.data_sim.getRates()
        assert_allclose(rates[:, 1], 1.0)
        assert_allclose(rates[:, 2], 0.5 * s1_exact(t), rtol=1e-5)

    @INTEGRATORS
    def test_reaches_steady_state(self, test_model, integrator):
        simulate(test_model, end=1000.0, integrator=integrator)
        final = test_model.data_sim.getSpecies()[-1, 1:]
        quiet(test_model.State)
        assert_allclose(final, test_model.state_species, rtol=1e-8)

    @pytest.mark.cvode
    def test_lsoda_and_cvode_agree(self, test_model):
        simulate(test_model, end=5.0, points=21, integrator='LSODA')
        lsoda = test_model.data_sim.getSpecies().copy()
        simulate(test_model, end=5.0, points=21, integrator='CVODE')
        assert_allclose(test_model.data_sim.getSpecies(), lsoda, rtol=1e-5)

    @pytest.mark.cvode
    def test_integrate_all_odes(self, moiety1):
        simulate(moiety1, end=5.0, integrator='CVODE')
        reduced = moiety1.data_sim.getAllSimData().copy()
        moiety1.mode_integrate_all_odes = True
        simulate(moiety1, end=5.0, integrator='CVODE')
        assert_allclose(moiety1.data_sim.getAllSimData(), reduced, rtol=1e-5)

    def test_lsoda_ignores_integrate_all_odes(self, moiety1):
        simulate(moiety1, end=5.0, integrator='LSODA')
        reduced = moiety1.data_sim.getAllSimData().copy()
        moiety1.mode_integrate_all_odes = True
        out = simulate(moiety1, end=5.0, integrator='LSODA')
        assert 'Integration of all ODEs is not supported with LSODA' in out
        assert_allclose(moiety1.data_sim.getAllSimData(), reduced)


# ---------------------------------------------------------------------------
# Time grid
# ---------------------------------------------------------------------------


@INTEGRATORS
class TestTimeGrid:
    """Time grid handling, with both integrators."""

    def test_start_time(self, chain, integrator, request):
        # the initial values apply at sim_start
        if integrator == 'CVODE':
            request.applymarker(
                pytest.mark.xfail(
                    strict=True,
                    reason='CVODE ignores sim_start (EventsProblem t0 not set)',
                )
            )
        simulate(chain, start=2.0, end=6.0, points=5, integrator=integrator)
        t = chain.data_sim.getTime()
        assert_allclose(t, [2.0, 3.0, 4.0, 5.0, 6.0])
        assert_allclose(
            chain.data_sim.getSpecies()[:, 1], s1_exact(t, t0=2.0), rtol=1e-5
        )

    def test_do_sim(self, chain, integrator):
        chain.mode_integrator = integrator
        quiet(chain.doSim, end=3.0, points=7)
        t = chain.data_sim.getTime()
        assert_allclose(t, np.linspace(0, 3, 7))
        assert (chain.sim_end, chain.sim_points) == (3.0, 7)
        assert_allclose(chain.data_sim.getSpecies()[:, 1], s1_exact(t), rtol=1e-5)

    def test_user_time_without_zero(self, chain, integrator):
        # a zero time point is added for the integration and removed again
        chain.mode_integrator = integrator
        chain.sim_time = np.array([1.0, 2.0, 5.0])
        quiet(chain.Simulate, userinit=1)
        t = chain.data_sim.getTime()
        assert_allclose(t, [1.0, 2.0, 5.0])
        assert chain.sim_end == 5.0
        assert_allclose(chain.data_sim.getSpecies()[:, 1], s1_exact(t), rtol=1e-5)
        assert chain.data_sim.getRates().shape == (3, 2 + 1)

    def test_user_time_with_zero(self, chain, integrator):
        chain.mode_integrator = integrator
        chain.sim_time = np.array([0.0, 0.5, 4.0])
        quiet(chain.Simulate, userinit=1)
        t = chain.data_sim.getTime()
        assert_allclose(t, [0.0, 0.5, 4.0])
        assert_allclose(chain.data_sim.getSpecies()[:, 1], s1_exact(t), rtol=1e-5)

    def test_user_initial_values(self, chain, integrator):
        chain.mode_integrator = integrator
        chain.sim_time = np.array([0.0, 1.0, 2.0])
        chain.__inspec__ = np.array([3.0])
        quiet(chain.Simulate, userinit=2)
        t = chain.data_sim.getTime()
        assert_allclose(t, [0.0, 1.0, 2.0])
        assert_allclose(
            chain.data_sim.getSpecies()[:, 1], s1_exact(t, s0=3.0), rtol=1e-5
        )

    def test_user_initial_values_wrong_length(self, chain, integrator):
        chain.mode_integrator = integrator
        chain.sim_time = np.array([0.0, 1.0])
        chain.__inspec__ = np.array([3.0, 4.0])
        out = quiet(chain.Simulate, userinit=2)
        assert 'incorrect length' in out
        assert_allclose(chain.data_sim.getSpecies()[0, 1], 0.5)

    @pytest.mark.xfail(
        raises=TypeError, strict=True, reason='sim_points is reset to a float'
    )
    def test_single_point(self, chain, integrator):
        out = simulate(chain, points=1, integrator=integrator)
        assert 'minimum of 2 points' in out
        assert len(chain.data_sim.getTime()) == 2


# ---------------------------------------------------------------------------
# Initial values (mode_sim_init)
# ---------------------------------------------------------------------------


class TestSimInit:
    def test_initial_values(self, chain):
        chain.__settings__['mode_sim_init'] = 0
        simulate(chain)
        assert chain.data_sim.getSpecies()[0, 1] == 0.5

    def test_small_values(self, chain):
        chain.__settings__['mode_sim_init'] = 1
        simulate(chain)
        small = chain.__settings__['small_concentration']
        t = chain.data_sim.getTime()
        assert chain.data_sim.getSpecies()[0, 1] == small
        assert_allclose(
            chain.data_sim.getSpecies()[:, 1], s1_exact(t, s0=small), rtol=1e-5
        )

    def test_previous_simulation(self, chain):
        simulate(chain, end=1.0)
        last = chain.data_sim.getSpecies()[-1, 1]
        chain.__settings__['mode_sim_init'] = 3
        simulate(chain, end=1.0)
        t = chain.data_sim.getTime()
        assert chain.data_sim.getSpecies()[0, 1] == last
        assert_allclose(
            chain.data_sim.getSpecies()[:, 1], s1_exact(t, s0=last), rtol=1e-5
        )

    def test_previous_simulation_missing(self, chain):
        chain.__settings__['mode_sim_init'] = 3
        simulate(chain)
        assert chain.data_sim.getSpecies()[0, 1] == 0.5

    def test_steady_state_missing(self, chain):
        chain.__settings__['mode_sim_init'] = 2
        simulate(chain)
        assert chain.data_sim.getSpecies()[0, 1] == 0.5

    @pytest.mark.xfail(
        raises=ValueError,
        strict=True,
        reason='state_species != None on an array (use "is not None")',
    )
    def test_steady_state(self, branch1):
        # (a model with one species does not show the bug)
        quiet(branch1.State)
        branch1.__settings__['mode_sim_init'] = 2
        simulate(branch1)
        assert_allclose(
            branch1.data_sim.getSpecies()[:, 1:],
            np.tile(branch1.state_species, (11, 1)),
            rtol=1e-6,
        )


# ---------------------------------------------------------------------------
# LSODA failure handling
# ---------------------------------------------------------------------------


@pytest.mark.filterwarnings('ignore:Excess work done:scipy.integrate.ODEintWarning')
class TestLsodaFailure:
    def test_retries_with_more_steps(self, branch1):
        branch1.__settings__['lsoda_mxstep'] = 2
        out = simulate(branch1, end=100.0, integrator='LSODA')
        assert 'lsoda_mxstep"] = 6 and reSimulating' in out
        assert 'lsoda_mxstep"] = 18 and reSimulating' in out
        assert branch1.__settings__['lsoda_mxstep'] == 2  # restored

    def test_retry_succeeds(self, branch1):
        branch1.__settings__['lsoda_mxstep'] = 2
        branch1.__settings__['mode_sim_max_iter'] = 6
        simulate(branch1, end=100.0, integrator='LSODA')
        assert branch1.IS_VALID
        assert np.all(np.isfinite(branch1.data_sim.getSpecies()))

    @pytest.mark.parametrize('name', ['branch1', 'moiety1'])
    def test_failure(self, request, name):
        mod = request.getfixturevalue(name)
        mod.__settings__['lsoda_mxstep'] = 1
        mod.__settings__['mode_sim_max_iter'] = 0
        out = simulate(mod, end=100.0, integrator='LSODA')
        assert 'going nowhere fast' in out
        assert not mod.IS_VALID
        assert np.all(np.isnan(mod.data_sim.getSpecies()[:, 1:]))
        assert mod.data_sim.getSpecies().shape == (11, 1 + len(mod.species))


# ---------------------------------------------------------------------------
# data_sim (IntegrationDataObj) and mod.sim
# ---------------------------------------------------------------------------


@pytest.fixture
def simulated(branch1):
    simulate(branch1, end=2.0, points=5)
    return branch1


class TestSimData:
    def test_labels(self, simulated):
        data = simulated.data_sim
        _, slabels = data.getSpecies(lbls=True)
        _, rlabels = data.getRates(lbls=True)
        assert slabels == ['Time'] + list(simulated.species)
        assert rlabels == ['Time'] + list(simulated.reactions)

    def test_all_sim_data(self, simulated):
        data = simulated.data_sim
        output, labels = data.getAllSimData(lbls=True)
        assert labels == ['Time'] + list(simulated.species) + list(simulated.reactions)
        assert_allclose(output, np.hstack([data.getSpecies(), data.getRates()[:, 1:]]))

    def test_sim_data_selection(self, simulated):
        data = simulated.data_sim
        output, labels = data.getSimData('s2', 'R3', lbls=True)
        assert labels == ['Time', 's2', 'R3']
        assert_allclose(output[:, 0], data.getTime())
        assert_allclose(output[:, 1], data.getSpecies()[:, 2])
        assert_allclose(output[:, 2], data.getRates()[:, 4])
        assert_allclose(data.getOutput('s2', 'R3'), output)  # old alias

    def test_data_at_time(self, simulated):
        data = simulated.data_sim
        row = data.getDataAtTime(1.0)
        all_data = data.getAllSimData()
        assert_allclose(row, all_data[[2]])
        assert data.getDataAtTime(0.7) is None

    def test_data_in_time_interval(self, simulated):
        # default bounds: one time step (0.5)
        data = simulated.data_sim
        output = quiet_return(data.getDataInTimeInterval, 1.0)
        assert_allclose(output, data.getAllSimData()[1:4])

    @pytest.mark.parametrize('pandas', [True, False], ids=['pandas', 'numpy'])
    def test_sim_property(self, branch1, pandas):
        if pandas:
            pd = pytest.importorskip('pandas')
        quiet(branch1.enableDataPandas, pandas)
        simulate(branch1, end=2.0, points=5)
        sim = branch1.sim
        labels = ['Time'] + list(branch1.species) + list(branch1.reactions)
        if pandas:
            assert isinstance(sim, pd.DataFrame)
            assert list(sim.columns) == labels
            values = sim.to_numpy()
        else:
            assert isinstance(sim, np.recarray)
            assert list(sim.dtype.names) == labels
            values = np.column_stack([sim[n] for n in labels])
        assert_allclose(values, branch1.data_sim.getAllSimData())
        assert_allclose(sim['s1'], branch1.data_sim.getSpecies()[:, 1])

    def test_sim_property_updated(self, branch1):
        quiet(branch1.enableDataPandas, False)
        simulate(branch1, end=2.0, points=5)
        first = branch1.sim
        simulate(branch1, end=4.0, points=3)
        assert branch1.sim is not first
        assert len(branch1.sim) == 3


def quiet_return(func, *args):
    with contextlib.redirect_stdout(io.StringIO()):
        return func(*args)
