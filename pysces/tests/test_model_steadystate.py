"""
Steady states: ``PysMod.State`` with the HYBRD, FINTSLV and NLEQ2 solvers,
solver fallback, initialisation modes and the ``data_sstate`` object.

Invariants, checked for every solver:

- at a steady state the net rate of change is zero: N . v = 0
- the bundled test models have stable steady states, so every eigenvalue of
  the (reduced) Jacobian has a negative real part

Settings that change behaviour, and are therefore set explicitly here:

- ``mode_solver`` (HYBRD default, FINTSLV, NLEQ2; the old integer codes 0/1/2
  are still accepted) with ``mode_solver_fallback = 0``, so that each test
  really uses the selected solver. With fallback (1, default) a failed solver
  hands over to the others: HYBRD, then NLEQ2 (if available), then FINTSLV (if
  ``__settings__['mode_solver_fallback_integration']``), with the selected
  solver moved to the front.
- ``mode_integrator``: FINTSLV (forward integration) uses LSODA or CVODE.
- ``mode_state_init`` (0 initial values, 1 small values, 2 short simulation,
  3 scaled previous steady state).

All three solvers converge to rounding level on the test models (N . v about
1e-14 relative), so one N . v tolerance serves them all.

Known bugs (strict xfails until fixed):

- An invalid ``mode_solver`` raises ``UnboundLocalError`` (without fallback:
  the assertion message uses ``solver`` before it is set) or a bare
  ``ValueError: list.index(x): x not in list`` (with fallback), instead of an
  error that names the solver.
- ``mode_state_init = 3`` (start from 10% of the previous steady state)
  raises ``ValueError`` once a previous steady state exists:
  ``self.state_species != None`` compares a numpy array.
- ``mode_state_init = 3`` should start every model from 10% of the previous
  steady state, but only compartment models with ``Output_In_Conc`` do;
  all others start from the initial values.
- FINTSLV ignores ``__settings__['fintslv_step']``: the final check is
  hard-coded to 5 converged steps.
"""

import contextlib
import io

import numpy as np
import pytest
from numpy.testing import assert_allclose

import pysces
import pysces.PyscesModel as _PyscesModel

pytestmark = pytest.mark.model

MODELS = ['linear1', 'branch1', 'moiety1']

NLEQ2_PARAM = dict(
    marks=[
        pytest.mark.external,
        pytest.mark.skipif(
            not pysces.nleq2_switch, reason='NLEQ2 extension not available'
        ),
    ]
)

# (mode_solver, mode_integrator)
SOLVERS = [
    pytest.param(('HYBRD', 'LSODA'), id='HYBRD'),
    pytest.param(('FINTSLV', 'LSODA'), id='FINTSLV-LSODA'),
    pytest.param(('FINTSLV', 'CVODE'), id='FINTSLV-CVODE', marks=pytest.mark.cvode),
    pytest.param(('NLEQ2', 'LSODA'), id='NLEQ2', **NLEQ2_PARAM),
]


def _idx(src, tgt):
    src = list(src)
    return [src.index(t) for t in tgt]


def state(mod):
    """Run State() and return what it printed."""
    with contextlib.redirect_stdout(io.StringIO()) as out:
        mod.State()
    return out.getvalue()


def use_solver(mod, solver, integrator='LSODA'):
    mod.mode_solver = solver
    mod.mode_solver_fallback = 0
    mod.mode_integrator = integrator
    return mod


@pytest.fixture(params=MODELS)
def model_name(request):
    return request.param


@pytest.fixture(params=SOLVERS)
def ss_model(request, model_name):
    solver, integrator = request.param
    mod = use_solver(request.getfixturevalue(model_name), solver, integrator)
    state(mod)
    return mod


def load_test_model(name, model_dir):
    return pysces.model(f'pysces_test_{name}.psc', dir=model_dir)


def default_state(name, model_dir):
    """Steady-state species with the default solver, on a separate instance."""
    mod = load_test_model(name, model_dir)
    state(mod)
    return mod.state_species.copy()


@pytest.fixture
def reference(model_name, model_dir):
    return default_state(model_name, model_dir)


@pytest.fixture
def branch1_ref(model_dir):
    return default_state('branch1', model_dir)


# ---------------------------------------------------------------------------
# Every solver
# ---------------------------------------------------------------------------


def test_steady_state_found(ss_model):
    assert ss_model.__StateOK__
    assert np.all(np.isfinite(ss_model.state_species))
    assert np.all(np.isfinite(ss_model.state_flux))


def test_net_rates_zero(ss_model):
    """N . v = 0, with v reordered to the N-matrix column order."""
    N = ss_model.Nmatrix
    v = ss_model.state_flux[_idx(ss_model.reactions, N.col)]
    scale = np.abs(v).max()
    assert_allclose(N.array @ v, 0.0, rtol=0, atol=1e-10 * scale)


def test_eigenvalues_stable(ss_model):
    ss_model.EvalEvar()  # EvalEigen builds the Jacobian from elas_var_u
    ss_model.EvalEigen()
    eig = ss_model.eigen_values
    # one eigenvalue per independent species
    assert len(eig) == ss_model.Lmatrix.array.shape[1]
    assert np.all(eig.real < 0)


def test_solvers_agree(ss_model, reference):
    assert_allclose(ss_model.state_species, reference, rtol=1e-8)


# ---------------------------------------------------------------------------
# Solver selection and fallback
# ---------------------------------------------------------------------------


def failing_solvers(mod, monkeypatch, succeed=()):
    """Replace the solvers by stubs that record their calls and fail."""
    calls = []

    def stub(name, real):
        def solve(initial):
            calls.append(name)
            if name in succeed:
                return real(initial)
            return initial, False

        return solve

    for name in ['HYBRD', 'NLEQ2', 'FINTSLV']:
        monkeypatch.setattr(mod, name, stub(name, getattr(mod, name)))
    return calls


class TestSolverSelection:
    @pytest.mark.parametrize(
        'code, name',
        [
            (0, 'HYBRD'),
            (1, 'FINTSLV'),
            pytest.param(2, 'NLEQ2', **NLEQ2_PARAM),
        ],
    )
    def test_integer_codes(self, branch1, code, name):
        use_solver(branch1, code)
        state(branch1)
        assert branch1.mode_solver == name
        assert branch1.__StateOK__

    def test_nleq2_unavailable(self, branch1, monkeypatch, branch1_ref):
        monkeypatch.setattr(_PyscesModel, 'nleq2_switch', False)
        use_solver(branch1, 'NLEQ2')
        out = state(branch1)
        assert 'switching to HYBRD' in out
        assert branch1.mode_solver == 'HYBRD'
        assert_allclose(branch1.state_species, branch1_ref, rtol=1e-8)

    @pytest.mark.parametrize(
        'selected, nleq2, integration, order',
        [
            ('HYBRD', True, True, ['HYBRD', 'NLEQ2', 'FINTSLV']),
            ('HYBRD', False, True, ['HYBRD', 'FINTSLV']),
            ('HYBRD', True, False, ['HYBRD', 'NLEQ2']),
            ('NLEQ2', True, True, ['NLEQ2', 'HYBRD', 'FINTSLV']),
            ('FINTSLV', True, True, ['FINTSLV', 'HYBRD', 'NLEQ2']),
        ],
    )
    def test_fallback_order(
        self, branch1, monkeypatch, selected, nleq2, integration, order
    ):
        monkeypatch.setattr(_PyscesModel, 'nleq2_switch', nleq2)
        branch1.__settings__['mode_solver_fallback_integration'] = int(integration)
        branch1.mode_solver = selected
        calls = failing_solvers(branch1, monkeypatch)
        out = state(branch1)
        assert calls == order
        assert not branch1.__StateOK__
        assert 'STATE calculation failed' in out

    def test_fallback_stops_at_first_success(self, branch1, monkeypatch, branch1_ref):
        monkeypatch.setattr(_PyscesModel, 'nleq2_switch', True)
        calls = failing_solvers(branch1, monkeypatch, succeed=['FINTSLV'])
        # NLEQ2 is a failing stub here, so this does not need the extension
        out = state(branch1)
        assert calls == ['HYBRD', 'NLEQ2', 'FINTSLV']
        assert 'switching to NLEQ2' in out and 'switching to FINTSLV' in out
        assert branch1.__StateOK__
        assert_allclose(branch1.state_species, branch1_ref, rtol=1e-8)

    def test_hybrd_failure_falls_back(self, branch1, branch1_ref):
        branch1.__settings__['hybrd_maxfev'] = 2  # HYBRD gives up
        out = state(branch1)
        assert 'Invalid steady state' in out and 'is switching to' in out
        assert branch1.__StateOK__
        assert_allclose(branch1.state_species, branch1_ref, rtol=1e-8)

    def test_no_fallback(self, branch1):
        branch1.__settings__['hybrd_maxfev'] = 2
        use_solver(branch1, 'HYBRD')
        out = state(branch1)
        assert not branch1.__StateOK__
        assert 'invalid steady state solution' in out
        assert np.all(np.isfinite(branch1.state_species))  # last best solution

    def test_nan_on_fail(self, branch1):
        branch1.__settings__['hybrd_maxfev'] = 2
        branch1.__settings__['mode_state_nan_on_fail'] = True
        use_solver(branch1, 'HYBRD')
        state(branch1)
        assert not branch1.__StateOK__
        assert np.all(np.isnan(branch1.state_species))
        assert np.all(np.isnan(branch1.state_flux))

    def test_negative_concentrations_rejected(self, branch1, monkeypatch, branch1_ref):
        # A "converged" solution with negative concentrations is not accepted,
        # and the next solver is tried.
        monkeypatch.setattr(_PyscesModel, 'nleq2_switch', False)
        monkeypatch.setattr(branch1, 'HYBRD', lambda s: (-np.abs(s), True))
        out = state(branch1)
        assert 'Negative concentrations detected' in out
        assert 'switching to FINTSLV' in out
        assert branch1.__StateOK__
        assert_allclose(branch1.state_species, branch1_ref, rtol=1e-8)

    @pytest.mark.xfail(strict=True, reason='UnboundLocalError instead of a clear error')
    def test_invalid_solver_without_fallback(self, branch1):
        use_solver(branch1, 'FOO')
        with pytest.raises((AssertionError, ValueError), match='FOO'):
            state(branch1)

    @pytest.mark.xfail(strict=True, reason='bare list.index ValueError')
    def test_invalid_solver_with_fallback(self, branch1):
        branch1.mode_solver = 'FOO'
        # match the message of the no-fallback path; Python < 3.14 also puts
        # 'FOO' into the bare list.index ValueError
        with pytest.raises((AssertionError, ValueError), match='FOO is not a valid'):
            state(branch1)


# ---------------------------------------------------------------------------
# FINTSLV settings
# ---------------------------------------------------------------------------


class TestFintslv:
    @pytest.mark.parametrize(
        'integrator', ['LSODA', pytest.param('CVODE', marks=pytest.mark.cvode)]
    )
    def test_tolerance_not_met(self, branch1, integrator):
        # the first time points are far from steady, so a negative tolerance
        # can never be met
        use_solver(branch1, 'FINTSLV', integrator)
        branch1.__settings__['fintslv_tol'] = -1.0
        state(branch1)
        assert not branch1.__StateOK__

    @pytest.mark.xfail(strict=True, reason="FINTSLV ignores 'fintslv_step'")
    def test_step_setting(self, branch1):
        # 19 time points give at most 18 converged steps
        use_solver(branch1, 'FINTSLV')
        branch1.__settings__['fintslv_step'] = 50
        state(branch1)
        assert not branch1.__StateOK__


# ---------------------------------------------------------------------------
# Initialisation modes
# ---------------------------------------------------------------------------


@pytest.mark.parametrize('init', [0, 1, 2, 3])
def test_state_init(model_name, model_dir, reference, init):
    # mode 3 without a previous steady state starts from the initial values
    mod = load_test_model(model_name, model_dir)
    mod.mode_state_init = init
    state(mod)
    assert mod.__StateOK__
    assert_allclose(mod.state_species, reference, rtol=1e-8)


@pytest.mark.xfail(
    raises=ValueError,
    strict=True,
    reason='state_species != None on an array (use "is not None")',
)
def test_state_init_from_previous_state(model_name, model_dir, reference):
    mod = load_test_model(model_name, model_dir)
    state(mod)
    mod.mode_state_init = 3
    state(mod)
    assert mod.__StateOK__
    assert_allclose(mod.state_species, reference, rtol=1e-8)


@pytest.mark.xfail(
    strict=True,
    reason='mode_state_init 3 uses the previous state only with compartments',
)
def test_state_init_starts_from_scaled_previous_state(branch1, monkeypatch):
    # The solver should start from mode_state_init3_factor (0.1) times the
    # previous steady state, for every model.
    state(branch1)
    previous = branch1.state_species.copy()
    starts = []
    hybrd = branch1.HYBRD

    def spy(initial):
        starts.append(initial.copy())
        return hybrd(initial)

    monkeypatch.setattr(branch1, 'HYBRD', spy)
    branch1.mode_state_init = 3
    state(branch1)
    assert_allclose(np.sort(starts[0]), np.sort(0.1 * previous), rtol=1e-12)


# ---------------------------------------------------------------------------
# data_sstate (StateDataObj)
# ---------------------------------------------------------------------------


class TestStateData:
    def test_contents(self, branch1):
        state(branch1)
        data = branch1.data_sstate
        assert data.IS_VALID
        species, slabels = data.getSpecies(lbls=True)
        fluxes, flabels = data.getFluxes(lbls=True)
        assert slabels == list(branch1.species)
        assert flabels == list(branch1.reactions)
        assert_allclose(species, branch1.state_species)
        assert_allclose(fluxes, branch1.state_flux)
        assert data.s1 == branch1.s1_ss and data.R1 == branch1.J_R1

    def test_all_state_data(self, branch1):
        state(branch1)
        output, labels = branch1.data_sstate.getAllStateData(lbls=True)
        assert labels == list(branch1.species) + list(branch1.reactions)
        assert_allclose(output, np.hstack([branch1.state_species, branch1.state_flux]))

    def test_state_data_selection(self, branch1):
        state(branch1)
        output, labels = branch1.data_sstate.getStateData('s2', 'R3', lbls=True)
        assert labels == ['s2', 'R3']
        assert_allclose(output, [branch1.s2_ss, branch1.J_R3])

    def test_extra_output(self, branch1):
        branch1.STATE_extra_output = ['Vf0', 's1']  # species are not allowed
        out = state(branch1)
        assert 'ignoring extra data (s1)' in out
        xdata, labels = branch1.data_sstate.getXData(lbls=True)
        assert labels == ['Vf0']
        assert_allclose(xdata, [10.0])

    def test_invalid_state(self, branch1):
        branch1.__settings__['hybrd_maxfev'] = 2
        use_solver(branch1, 'HYBRD')
        state(branch1)
        assert not branch1.data_sstate.IS_VALID
