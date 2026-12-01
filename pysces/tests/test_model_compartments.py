"""
Compartments (``Compartment: <name>, <size>, <dimensions>``) in ``PysMod``.

With compartments, the ODEs describe amounts per time, so rate equations
are written in amount per time (usually ``<compartment>*f(conc)``). Species
and reactions are located with ``@``: ``S1@c1 = 1.0``, ``R1@c1:``.

Transport between compartments: a rate in concentration per time is not
uniquely defined for a transport reaction (d[S1]/dt and d[S2]/dt differ when
the compartment sizes differ), so transport rates must be written in amount
per time. With mass action this is ``c1*kf*S1 - c2*kr*S2`` with species in
concentrations, or ``kf*S1 - kr*S2`` with species in amounts, where kf and kr
are first-order rate constants (1/time) with the same meaning in both. A
concentration law such as ``k2*(S1 - S2)`` is bad practice: k2 then
implicitly contains the compartment sizes.

Settings that change behaviour, and are therefore set explicitly here:

- ``Species_In_Conc`` (default True): whether species symbols in rate
  equations and initial values are concentrations or amounts. The test models
  are written both ways so that they describe the same system.
- ``Output_In_Conc`` (defaults to the value of ``Species_In_Conc``): whether
  steady-state and simulation results are concentrations or amounts.
- ``mode_integrator`` (LSODA/CVODE) and ``mode_integrate_all_odes`` for
  simulations and events.

Known bugs (strict xfails until fixed):

- Compartments smaller than 1e-8 are rescaled internally
  (``compartment_fudge_factor`` in ``InitialiseCompartments``). This should
  be invisible to the user, but:

  - with ``Species_In_Conc: False`` the species amounts come out too large by
    a factor of 1/fudge factor;
  - fluxes are reported in the rescaled units, and the compartment sizes
    (``mod.c1``, ``mod.c1_init``) are left at their rescaled values;
  - a rate law that is not proportional to a compartment size (e.g. the
    transport law ``k2*(S1 - S2)`` in concentrations) is changed by the
    rescaling without a warning; it should warn.
"""

import contextlib
import io
import itertools

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.linalg import expm

import pysces

pytestmark = pytest.mark.model


def load(fstring, name='compartment_model'):
    """Load a string model, hiding the load-time messages."""
    with contextlib.redirect_stdout(io.StringIO()):
        return pysces.model(name, loader='string', fString=fstring)


def quiet(func, *args):
    with contextlib.redirect_stdout(io.StringIO()):
        return func(*args)


def keywords(species_in_conc, output_in_conc):
    lines = [f'Species_In_Conc: {species_in_conc}']
    if output_in_conc is not None:
        lines.append(f'Output_In_Conc: {output_in_conc}')
    return '\n'.join(lines)


# Two compartments c1 (V1 = 2) and c2 (V2 = 0.5) with transport between them;
# all rates in amount per time:
#   X0 -> S1 (in c1), v1 = V1*k1*X0
#   S1 -> S2 (c1 to c2), v2 = V1*kf*[S1] - V2*kr*[S2]
#   S2 -> X3 (in c2), v3 = V2*k3*[S2]
# In concentrations: d[S1]/dt = (v1 - v2)/V1, d[S2]/dt = (v2 - v3)/V2.
# Steady state (all k = 1): J = V1*k1*X0 = 2, [S2] = J/(V2*k3) = 4,
# [S1] = (J + V2*kr*[S2])/(V1*kf) = 2. The concentrations do not depend on the
# overall scale of V1 and V2. The initial concentrations are [S1] = [S2] = 1.
TRANSPORT = '''
{keywords}
Compartment: c1, {v1}, 3
Compartment: c2, {v2}, 3
FIX: X0 X3
R1@c1:
    X0 = S1
    c1*k1*X0
R2@c1:
    S1 = S2
    {r2}
R3@c2:
    S2 = X3
    c2*k3*{s2}

S1@c1 = {s1_init}
S2@c2 = {s2_init}
X0@c1 = 1.0
X3@c2 = 0.0
k1 = 1.0
kf = 1.0
kr = 1.0
k2 = 1.0
k3 = 1.0
'''
V = np.array([2.0, 0.5])
CONC_SS = np.array([2.0, 4.0])
CONC_INIT = np.array([1.0, 1.0])
J_SS = 2.0


def transport_string(
    species_in_conc=True, output_in_conc=None, scale=1.0, r2=None, kw=True
):
    v = V * scale
    if species_in_conc:
        symbols = dict(r2='c1*kf*S1 - c2*kr*S2', s2='S2', s1_init=1.0, s2_init=1.0)
    else:
        amounts = CONC_INIT * v
        symbols = dict(
            r2='kf*S1 - kr*S2', s2='S2/c2', s1_init=amounts[0], s2_init=amounts[1]
        )
    if r2 is not None:
        symbols['r2'] = r2
    return TRANSPORT.format(
        keywords=keywords(species_in_conc, output_in_conc) if kw else '',
        v1=v[0],
        v2=v[1],
        **symbols,
    )


def transport(species_in_conc=True, output_in_conc=None, scale=1.0):
    return load(transport_string(species_in_conc, output_in_conc, scale))


def transport_exact(t, v2=0.5):
    """Exact concentrations of the transport model (V1 = 2, all k = 1)."""
    v1, k1, kf, kr, k3 = 2.0, 1.0, 1.0, 1.0, 1.0
    a = np.array([[-kf, kr * v2 / v1], [kf * v1 / v2, -(kr + k3)]])
    ss = np.linalg.solve(a, [-k1, 0.0])
    return np.array([ss + expm(a * ti) @ (CONC_INIT - ss) for ti in np.atleast_1d(t)])


def in_output_units(conc, output_in_conc):
    return conc if output_in_conc else conc * V


UNITS = pytest.mark.parametrize(
    'species_in_conc, output_in_conc',
    list(itertools.product([True, False], [True, False])),
    ids=lambda v: 'conc' if v else 'amount',
)


# ---------------------------------------------------------------------------
# Parsing and initialisation
# ---------------------------------------------------------------------------


class TestCompartmentParsing:
    def test_compartments(self):
        mod = transport()
        assert mod.__HAS_COMPARTMENTS__
        assert mod.__compartments__['c1'] == {
            'name': 'c1',
            'size': 2.0,
            'dimensions': 3,
            'compartment': None,
            'area': None,
        }
        assert (mod.c1, mod.c1_init, mod.c2, mod.c2_init) == (2.0, 2.0, 0.5, 0.5)

    def test_locations(self):
        mod = transport()
        assert mod.__sDict__['S1']['compartment'] == 'c1'
        assert mod.__sDict__['S2']['compartment'] == 'c2'
        assert mod.__nDict__['R3']['compartment'] == 'c2'
        assert mod.__CsizeAllIdx__ == ['c1', 'c2']

    def test_no_compartments(self):
        mod = load('''
            FIX: X0
            R1:
                X0 = S1
                k1*X0
            R2:
                S1 = X0
                k2*S1
            S1 = 1.0
            X0 = 1.0
            k1 = 1.0
            k2 = 1.0
            '''.replace('\n            ', '\n'))
        assert not mod.__HAS_COMPARTMENTS__
        assert mod.__CsizeAllIdx__ == ['__null_compartment__']

    @pytest.mark.parametrize('species_in_conc', [True, False])
    def test_output_in_conc_default(self, species_in_conc):
        mod = transport(species_in_conc, output_in_conc=None)
        assert mod.__KeyWords__['Species_In_Conc'] is species_in_conc
        assert mod.__KeyWords__['Output_In_Conc'] is species_in_conc
        assert mod.__sDict__['S1']['isamount'] is not species_in_conc

    def test_keyword_defaults(self):
        mod = load(transport_string(kw=False))
        assert mod.__KeyWords__['Species_In_Conc'] is True
        assert mod.__KeyWords__['Output_In_Conc'] is True

    def test_unlocated_species_single_compartment(self, capsys):
        fstring = transport_string(kw=False)
        fstring = fstring.replace('Compartment: c2, 0.5, 3\n', '').replace('@c2', '@c1')
        fstring = fstring.replace('c2*', 'c1*').replace('S1@c1 =', 'S1 =')
        mod = pysces.model('compartment_model', loader='string', fString=fstring)
        assert mod.__sDict__['S1']['compartment'] == 'c1'
        assert 'COMPARTMENT WARNING' in capsys.readouterr().out

    def test_unlocated_species_multiple_compartments(self):
        fstring = transport_string(kw=False).replace('S1@c1 =', 'S1 =')
        with pytest.raises(AssertionError, match='multiple compartments'):
            load(fstring)


# ---------------------------------------------------------------------------
# Steady state and simulation in concentrations and amounts
# ---------------------------------------------------------------------------


class TestUnits:
    @UNITS
    def test_initial_values(self, species_in_conc, output_in_conc):
        mod = transport(species_in_conc, output_in_conc)
        expected = CONC_INIT if species_in_conc else CONC_INIT * V
        assert_allclose([mod.S1_init, mod.S2_init], expected)

    @UNITS
    def test_steady_state(self, species_in_conc, output_in_conc):
        mod = transport(species_in_conc, output_in_conc)
        quiet(mod.doState)
        assert mod.__StateOK__
        expected = in_output_units(CONC_SS, output_in_conc)
        assert_allclose(mod.state_species, expected, rtol=1e-8)
        assert_allclose([mod.S1_ss, mod.S2_ss], expected, rtol=1e-8)
        assert_allclose(mod.state_flux, J_SS, rtol=1e-8)

    @UNITS
    @pytest.mark.parametrize(
        'integrator', ['LSODA', pytest.param('CVODE', marks=pytest.mark.cvode)]
    )
    def test_simulation(self, species_in_conc, output_in_conc, integrator):
        mod = transport(species_in_conc, output_in_conc)
        mod.mode_integrator = integrator
        mod.sim_start, mod.sim_end, mod.sim_points = 0.0, 5.0, 11
        quiet(mod.Simulate)
        t = mod.data_sim.getTime()
        expected = in_output_units(transport_exact(t), output_in_conc)
        assert_allclose(mod.data_sim.getSpecies()[:, 1:], expected, rtol=1e-5)
        # v3 = V2*k3*[S2]
        assert_allclose(
            mod.data_sim.getRates()[:, 3], 0.5 * transport_exact(t)[:, 1], rtol=1e-5
        )

    @pytest.mark.parametrize('species_in_conc', [True, False])
    def test_compartment_size_change(self, species_in_conc):
        # Like species, compartments are reset to <name>_init by State() and
        # Simulate(), so a size is changed through c2_init.
        # With V2 = 1: [S2] = J/(V2*k3) = 2, [S1] = (J + V2*kr*[S2])/(V1*kf) = 2.
        mod = transport(species_in_conc, output_in_conc=True)
        mod.c2_init = 1.0
        quiet(mod.doState)
        assert mod.c2 == 1.0
        assert_allclose(mod.state_species, [2.0, 2.0], rtol=1e-8)
        assert_allclose(mod.state_flux, J_SS, rtol=1e-8)

    def test_compartment_reset_to_init(self):
        mod = transport()
        mod.c2 = 1.0
        quiet(mod.doState)
        assert mod.c2 == 0.5
        assert_allclose(mod.state_species, CONC_SS, rtol=1e-8)

    @pytest.mark.parametrize(
        'integrator', ['LSODA', pytest.param('CVODE', marks=pytest.mark.cvode)]
    )
    def test_compartment_size_change_simulation(self, integrator):
        mod = transport()
        mod.c2_init = 1.0
        mod.mode_integrator = integrator
        mod.sim_start, mod.sim_end, mod.sim_points = 0.0, 5.0, 11
        quiet(mod.Simulate)
        t = mod.data_sim.getTime()
        assert_allclose(
            mod.data_sim.getSpecies()[:, 1:], transport_exact(t, v2=1.0), rtol=1e-5
        )


# ---------------------------------------------------------------------------
# Moiety conservation across compartments
# ---------------------------------------------------------------------------

# A (in c1, V1 = 2) <-> B (in c2, V2 = 0.5), v = V1*kf*[A] - V2*kr*[B] (in
# amounts: kf*a - kr*b). The total amount a + b = 2 is conserved; with
# kf = kr = 1, a(t) = 1 + exp(-2*t), so at steady state a = b = 1, i.e.
# [A] = 0.5 and [B] = 2.
MOIETY = '''
Species_In_Conc: {sic}
Compartment: c1, 2.0, 3
Compartment: c2, 0.5, 3
R1@c1:
    A = B
    {rate}
A@c1 = {a_init}
B@c2 = 0.0
kf = 1.0
kr = 1.0
'''


def moiety(species_in_conc):
    if species_in_conc:
        return load(MOIETY.format(sic=True, rate='c1*kf*A - c2*kr*B', a_init=1.0))
    return load(MOIETY.format(sic=False, rate='kf*A - kr*B', a_init=2.0))


class TestMoietyAcrossCompartments:
    @pytest.mark.parametrize('species_in_conc', [True, False])
    def test_steady_state(self, species_in_conc):
        mod = moiety(species_in_conc)
        assert mod.__HAS_MOIETY_CONSERVATION__
        quiet(mod.doState)
        assert_allclose(
            mod.state_species, in_output_units(np.array([0.5, 2.0]), species_in_conc)
        )

    @pytest.mark.parametrize('species_in_conc', [True, False])
    @pytest.mark.parametrize(
        'integrator', ['LSODA', pytest.param('CVODE', marks=pytest.mark.cvode)]
    )
    def test_simulation(self, species_in_conc, integrator):
        mod = moiety(species_in_conc)
        mod.mode_integrator = integrator
        mod.sim_start, mod.sim_end, mod.sim_points = 0.0, 2.0, 11
        quiet(mod.Simulate)
        t = mod.data_sim.getTime()
        a = 1.0 + np.exp(-2.0 * t)
        conc = np.column_stack([a / 2.0, (2.0 - a) / 0.5])
        expected = in_output_units(conc, species_in_conc)
        assert_allclose(
            mod.data_sim.getSpecies()[:, 1:], expected, rtol=1e-5, atol=1e-8
        )


# ---------------------------------------------------------------------------
# Events in compartmental models (CVODE)
# ---------------------------------------------------------------------------

# X0 -> S1 -> X2 in c1 (V1 = 2), v1 = V1*k1*X0, v2 = V1*k2*[S1], so
# [S1](t) = 2 + ([S1](t0) - 2)*exp(-k2*(t - t0)). The event sets [S1] = 0.5
# (or the equivalent amount 1.0) at t = 5.
EVENT = '''
Species_In_Conc: {sic}
Compartment: c1, 2.0, 3
FIX: X0 X2
R1@c1:
    X0 = S1
    c1*k1*X0
R2@c1:
    S1 = X2
    c1*k2*{s1}
Event: ev, _TIME_ >= 5.0 {{ S1 = {value} }}
S1@c1 = 0.0
X0@c1 = 1.0
X2@c1 = 0.0
k1 = 1.0
k2 = 0.5
'''


@pytest.mark.cvode
class TestEventsInCompartments:
    @pytest.mark.parametrize('species_in_conc', [True, False])
    @pytest.mark.parametrize(
        'all_odes', [False, True], ids=['reduced-odes', 'all-odes']
    )
    def test_species_assignment(self, species_in_conc, all_odes):
        if species_in_conc:
            mod = load(EVENT.format(sic=True, s1='S1', value=0.5))
        else:
            mod = load(EVENT.format(sic=False, s1='S1/c1', value=1.0))
        mod.mode_integrator = 'CVODE'
        mod.mode_integrate_all_odes = all_odes
        mod.sim_start, mod.sim_end, mod.sim_points = 0.0, 10.0, 11
        quiet(mod.Simulate)
        t = mod.data_sim.getTime()
        i = np.where(t == 5.0)[0][-1]
        conc = np.where(
            np.arange(len(t)) < i,
            2.0 * (1 - np.exp(-0.5 * t)),
            2.0 + (0.5 - 2.0) * np.exp(-0.5 * (t - 5.0)),
        )
        expected = conc if species_in_conc else conc * 2.0
        assert_allclose(mod.data_sim.getSpecies()[:, 1], expected, rtol=1e-5, atol=1e-8)


# ---------------------------------------------------------------------------
# Rescaling of very small compartments
# ---------------------------------------------------------------------------

SCALE = 1e-15


class TestCompartmentRescaling:
    """The transport model with V1 = 2e-15 and V2 = 0.5e-15."""

    def test_fudge_factor(self):
        mod = transport(scale=SCALE)
        assert_allclose(mod.__settings__['compartment_fudge_factor'], 0.5 * SCALE)

    def test_concentrations(self):
        mod = transport(scale=SCALE)
        quiet(mod.doState)
        assert mod.__StateOK__
        assert_allclose(mod.state_species, CONC_SS, rtol=1e-8)

    @pytest.mark.xfail(
        strict=True,
        reason='rescaled amounts are wrong with Species_In_Conc: False',
    )
    def test_amounts(self):
        mod = transport(species_in_conc=False, scale=SCALE)
        quiet(mod.doState)
        # amounts V*[S] in the original units: the rescaling is internal
        assert_allclose(mod.state_species, CONC_SS * V * SCALE, rtol=1e-8)

    @pytest.mark.xfail(strict=True, reason='fluxes are reported in rescaled units')
    def test_flux_in_original_units(self):
        mod = transport(scale=SCALE)
        quiet(mod.doState)
        assert_allclose(mod.state_flux, J_SS * SCALE, rtol=1e-8)

    @pytest.mark.xfail(
        strict=True, reason='compartment sizes are left at their rescaled values'
    )
    def test_compartment_sizes_in_original_units(self):
        mod = transport(scale=SCALE)
        assert_allclose([mod.c1, mod.c2], V * SCALE)
        assert_allclose([mod.c1_init, mod.c2_init], V * SCALE)

    def rescaling_warnings(self, fstring, capsys):
        capsys.readouterr()
        pysces.model('compartment_model', loader='string', fString=fstring)
        out = capsys.readouterr().out
        assert 'Rescaling compartment' in out
        return [ln for ln in out.splitlines() if 'WARNING' in ln.upper()]

    @pytest.mark.xfail(
        strict=True,
        reason='no warning for rate laws that rescaling changes',
    )
    def test_warns_for_rate_law_not_proportional_to_size(self, capsys):
        # Transport written as a concentration law (bad practice): R2 is not
        # proportional to a compartment size, so rescaling changes the model.
        fstring = transport_string(scale=SCALE, r2='k2*(S1 - S2)')
        warnings = self.rescaling_warnings(fstring, capsys)
        assert any('R2' in ln for ln in warnings)

    def test_no_warning_for_proportional_rate_laws(self, capsys):
        assert self.rescaling_warnings(transport_string(scale=SCALE), capsys) == []
