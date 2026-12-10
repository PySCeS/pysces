"""
The core2 model objects in ``core2/PyscesCore2.py`` (``NewCore``).

``NewCore(mod)`` builds an object model from a loaded ``PysMod``: one object
per compartment, species, reaction, parameter, rule, function, event and
piecewise, linked to each other. ``savePSC``/``exportSBML`` and SBML import
write from it, and ``pysces.interface.readMod2Core(mod)`` makes it available
as ``pysces.interface.core``. Its objects can also be evaluated (reaction
rates, rules, ODEs, events), which these tests check against ``PysMod`` and
hand-calculated values. SBML import into the core is tested with the
interfaces (``PyscesCore2Interfaces``).

Known bugs (strict xfails until fixed), user decisions 2026-12-09:

1. ``hasAssignmentRules()`` tests ``hasattr(ar, 'type') == 'assignment'``,
   which is always False, so it returns ``[]`` and the loop that re-links
   nested rules never runs: a rule that uses another rule keeps the original
   ``Parameter`` and its initial value (``a = b*2``, ``b = c + 1``,
   ``c = 3*k3`` gives ``a() == 0``; PysMod has 11).
2. ``MapList.asSet()`` uses Python 2's ``__getslice__`` (AttributeError),
   which also breaks ``findReactionsThatIncludeAllSpecifiedReagents``.
3. ``evalXcode()`` raises NameError: ``exec`` cannot create the local
   ``sdot`` in Python 3. It should return dS/dt like the ODE object.
4. ``NewCore(mod, iValues=False)`` (``readMod2Core``, and ``savePSC`` /
   ``exportSBML`` with ``iValues=False``) writes the current values into the
   model's ``__InitDict__`` and compartment sizes, so a later default export
   writes the current values instead of the initial ones. Building the core
   should not change the model.
5. Debug output: a piecewise in an assignment rule prints its code on every
   core build (so on every ``savePSC``/``exportSBML``), and ``addODEs``
   prints every term.
6. With ``netStoich=False`` (gross stoichiometry, kept in ``multistoich``),
   ``stoichiometry`` holds the first coefficient of a species that is on
   both sides of a reaction instead of the net one, so
   ``setStoichiometricMatrix`` gives a wrong N.
7. ``Compartment.setArea()`` computes the area of a 2D/3D compartment and
   then overwrites it with None.
8. ``StructMatrix``: same bugs as the one in ``PyscesStoich`` (see
   ``test_model_structure.py``): ``getByIdx``/``setByIdx`` use original
   indices as array positions, and an unknown label in
   ``getRowsByName``/``getColsByName`` prints and returns None.
9. ``setGlobalUnits(substance=(multiplier, scale))`` stores the tuple in place
   of the unit's dict (``kind``, ``multiplier``, ``scale``, ``exponent``), so
   the next PSC export fails, and it changes the model's own units (the core
   shares the model's dict). It should update the two fields in the core only.
"""

import math

import numpy as np
import pytest
from numpy.testing import assert_allclose

import pysces
from pysces.core2 import PyscesCore2 as core2

# Compartment, function, modifier, a rule on a fixed species (X4) and one on
# a parameter (A). At the initial values:
#   R1 = cell*(k1*X0 - k2*S1)/(1 + S2/Ki) = 2*(10 - 1)/2 = 9
#   R2 = Vf*S1/(Km + S1) + f1(S2)        = 2*1/2 + 0.01 = 1.01
#   R3 = k4*S2*A, A = 2*k5               = 6
CORE_MODEL = '''
FIX: X0 X4
Compartment: cell, 2.0, 3
Function: f1, x {
x*0.01
}
R1@cell:
    X0 = S1
    cell*(k1*X0 - k2*S1)/(1 + S2/Ki)
R2:
    S1 = S2
    Vf*S1/(Km + S1) + f1(S2)
R3:
    S2 = X4
    k4*S2*A
!F X4 = X0*cell
!F A = k5*2
X0@cell = 10
X4@cell = 0
S1@cell = 1
S2@cell = 1
k1 = 1
k2 = 1
Ki = 1
Vf = 2
Km = 1
k4 = 1
k5 = 3
A = 1
'''
CORE_RATES = {'R1': 9.0, 'R2': 1.01, 'R3': 6.0}

# A rule on a fixed species that a reaction uses (S2; a rule on a variable
# species in a reaction is not allowed, see test_model_rules.py), a piecewise
# in a rule, a rate rule and an event with a delay.
RULES_MODEL = '''
FIX: X0 X2 S2
R1:
    X0 = S1
    k1*X0*pw
R2:
    S1 = X2
    k2*S1
R3:
    S2 = X2
    k3*S2
!F pw = piecewise(1, S1 > thr, 2)
!F S2 = 2*S1
RateRule: p {-kp*p}
Event: ev1, _TIME_ >= 5.0, delay=1.0 {
k1 = 3.0
S1 = k2*2
}
X0 = 1.0
X2 = 0.0
S1 = 1.0
S2 = 2.0
k1 = 1.0
k2 = 2.0
k3 = 1.0
thr = 0.5
pw = 1
p = 1.0
kp = 0.1
'''

# nested rules, declared top-down: a = 2*(3*k3 + 1) = 11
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
k3 = 1.5
a = 0.0
b = 0.0
c = 0.0
'''

# S1 on both sides of R1: gross X0 + S1 -> 2 S1, net X0 -> S1
AUTOCATALYSIS = '''
FIX: X0 X2
R1:
    X0 + S1 = {2}S1
    k1*X0*S1
R2:
    S1 = X2
    k2*S1
X0 = 1.0
X2 = 0.0
S1 = 1.0
k1 = 1.0
k2 = 2.0
'''


def build_core(mod, **kwargs):
    pysces.interface.readMod2Core(mod, **kwargs)
    return pysces.interface.core


@pytest.fixture
def core_mod(string_model):
    return string_model(CORE_MODEL, name='core_model')


@pytest.fixture
def core(core_mod):
    return build_core(core_mod)


@pytest.fixture
def rules_mod(string_model):
    return string_model(RULES_MODEL, name='rules_model')


@pytest.fixture
def rules_core(rules_mod):
    return build_core(rules_mod)


@pytest.fixture(params=['linear1', 'branch1', 'moiety1', 'core_mod'])
def any_mod(request):
    return request.getfixturevalue(request.param)


def _n_entry(mod, species, reaction):
    N = mod.Nmatrix
    return N.array[list(N.row).index(species), list(N.col).index(reaction)]


# ---------------------------------------------------------------------------
# Structure: NewCore mirrors the model
# ---------------------------------------------------------------------------


@pytest.mark.model
class TestStructure:
    def test_components(self, any_mod):
        core = build_core(any_mod)
        # the core keeps the declaration order; PysMod may reorder the species
        assert core.hasReactions() == list(any_mod.reactions)
        assert set(core.hasVariableSpecies()) == set(any_mod.species)
        assert set(core.hasFixedSpecies()) == set(any_mod.fixed_species)
        assert set(core.hasSpecies()) == set(any_mod.species) | set(
            any_mod.fixed_species
        )
        assert set(core.hasGlobalParameters()) == set(any_mod.parameters) - set(
            any_mod.fixed_species
        )
        for name in core.hasReactions() + core.hasSpecies():
            assert core.get(name).getName() == name

    def test_reaction_stoichiometry(self, any_mod):
        core = build_core(any_mod)
        for r in core.reactions:
            for s, coeff in r.stoichiometry.items():
                if s in any_mod.species:
                    assert coeff == _n_entry(any_mod, s, r.name)
            assert all(r.stoichiometry[s] < 0 for s in r.hasSubstrates())
            assert all(r.stoichiometry[s] > 0 for s in r.hasProducts())
            assert set(r.hasReagents()) == set(r.stoichiometry)
            assert r.multistoich == [] and not r.multistoich_enabled

    def test_species_know_their_reactions(self, any_mod):
        core = build_core(any_mod)
        for s in core.species:
            for r in s.isSubstrateOf():
                assert s.name in core.get(r).hasSubstrates()
            for r in s.isProductOf():
                assert s.name in core.get(r).hasProducts()
            assert set(s.isReagentOf()) == {
                r.name for r in core.reactions if s.name in r.stoichiometry
            }

    def test_stoichiometric_matrix(self, any_mod):
        core = build_core(any_mod)
        core.setStoichiometricMatrix()
        N = core.stoichiometric_matrix
        assert N.row == core.hasVariableSpecies()
        assert N.col == core.hasReactions()
        for i, s in enumerate(N.row):
            for j, r in enumerate(N.col):
                assert N()[i, j] == _n_entry(any_mod, s, r)

    def test_name_and_description(self, core):
        assert core.getName() == 'core_model'
        core.setDescription('a test model')
        assert core.getDescription() == 'a test model'

    def test_modifier(self, core):
        assert core.R1.hasModifiers() == ['S2']
        assert core.S2.isModifierOf() == ['R1']
        assert core.R1.S2 is core.S2

    def test_parameters_know_their_reactions(self, core):
        assert core.R1.hasParameters() == ['k1', 'k2', 'Ki', 'cell']
        assert core.k1.isParameterOf() == ['R1']
        assert core.Km.isParameterOf() == ['R2']
        assert core.R1.k1 is core.k1
        # k5 is used by the rule A only
        assert core.k5.isParameterOf() == []

    def test_function(self, core):
        assert core.hasFunctions() == ['f1']
        assert core.f1.args == ['x']
        assert core.f1.formula == 'x*0.01'
        assert core.R2.functions == [core.f1]
        assert core.f1(3.0) == pytest.approx(0.03)

    def test_compartments(self, core):
        cell = core.cell
        assert core.hasCompartments() == ['cell']
        assert (cell(), cell.getDimensions()) == (2.0, 3)
        assert cell.isVolume() and not cell.hasCompartment()
        assert set(cell.hasSpecies()) == {'X0', 'X4', 'S1', 'S2'}
        assert all(core.get(s).getCompartment() is cell for s in cell.hasSpecies())
        assert cell.hasReactions() == ['R1']
        assert core.R1.getCompartment() is cell and core.R1.hasCompartment()
        assert core.R2.getCompartment() is None and not core.R2.hasCompartment()

    def test_species_attributes(self, core):
        assert core.S1.value_initial == 1.0 and not core.S1.fixed
        assert core.X0.fixed and core.X0() == 10.0
        assert not core.S1.isAmount()
        assert core.S1.getAnnotation() == {'sbml_name': None}

    def test_events_rules_absent(self, core):
        assert core.hasEvents() == [] and core.rate_rules == []
        assert core.piecewise_functions == []

    def test_global_units(self, core):
        assert core.getGlobalUnits()['substance'] == {
            'kind': 'mole', 'multiplier': 1.0, 'scale': 0, 'exponent': 1
        }  # fmt: skip

    @pytest.mark.xfail(strict=True, reason='bug 9: setGlobalUnits stores a tuple')
    def test_set_global_units(self, core_mod):
        core = build_core(core_mod)
        core.setGlobalUnits(substance=(2.0, -3))
        assert core.getGlobalUnits()['substance'] == {
            'kind': 'mole', 'multiplier': 2.0, 'scale': -3, 'exponent': 1
        }  # fmt: skip
        psc = pysces.interface.writeCore2PSC(getstrbuf=True).getvalue()
        assert 'UnitSubstance: mole, 2.0, -3, 1' in psc

    @pytest.mark.xfail(strict=True, reason='bug 9: setGlobalUnits changes the model')
    def test_set_global_units_leaves_model_unchanged(self, core_mod):
        build_core(core_mod).setGlobalUnits(substance=(2.0, -3))
        assert core_mod.__uDict__['substance']['scale'] == 0

    @pytest.mark.xfail(strict=True, reason='bug 1: hasAssignmentRules is always []')
    def test_has_assignment_rules(self, core):
        assert set(core.hasAssignmentRules()) == {'X4', 'A'}

    @pytest.mark.xfail(strict=True, reason='bug 2: MapList.asSet uses __getslice__')
    def test_reactions_with_all_reagents(self, core):
        assert core.findReactionsThatIncludeAllSpecifiedReagents('S1', 'S2') == ['R2']

    def test_reactions_with_all_reagents_needs_two(self, core):
        with pytest.raises(AssertionError, match='two or more'):
            core.findReactionsThatIncludeAllSpecifiedReagents('S1')


# ---------------------------------------------------------------------------
# Evaluation: rates, rules and ODEs
# ---------------------------------------------------------------------------


@pytest.mark.model
class TestEvaluation:
    def test_initial_rates(self, core):
        for r, rate in CORE_RATES.items():
            assert core.get(r)() == pytest.approx(rate)

    def test_rates_follow_parameters(self, core):
        core.k2.setValue(3.0)
        assert core.k2.getValue() == 3.0 and core.k2.value_initial == 1.0
        assert core.R1() == pytest.approx(2 * (10 - 3) / 2)
        core.S2.setValue(3.0)
        assert core.R1() == pytest.approx(2 * (10 - 3) / 4)
        assert core.R2() == pytest.approx(1 + 0.03)

    def test_steady_state_rates(self, any_mod):
        """With iValues=False the core holds the steady state: same rates, dS/dt=0."""
        any_mod.State()
        core = build_core(any_mod, iValues=False)
        for r, flux in zip(any_mod.reactions, any_mod.data_sstate.fluxes):
            assert core.get(r)() == pytest.approx(flux, rel=1e-8)
        core.setStoichiometricMatrix()
        core.addODEs()
        assert_allclose(core.evalODEs(core.ODEs), 0.0, atol=1e-8)

    def test_odes(self, core):
        core.setStoichiometricMatrix()
        core.addODEs()
        assert core.hasODEs() == ['ODE_S1', 'ODE_S2']
        ode = core.ODE_S1
        assert ode.sdot is core.S1 and ode.independent
        assert ode.hasReactions() == ['R1', 'R2'] and ode.coefficients == [1.0, -1.0]
        assert ode.formula == '+R1-R2'
        assert ode.getFormula() == 'self.value=+self.R1() -self.R2() '
        expected = [9.0 - 1.01, 1.01 - 6.0]
        assert_allclose(core.evalODEs(core.ODEs), expected)
        assert_allclose([o() for o in core.ODEs], expected)

    def test_ode_coefficients(self, string_model):
        core = build_core(string_model(AUTOCATALYSIS.replace('{2}S1', '{3}S1')))
        core.setStoichiometricMatrix()
        core.addODEs()
        assert core.ODE_S1.formula == '+2*R1-R2'
        core.S1.setValue(0.5)
        assert core.ODE_S1() == pytest.approx(2 * 0.5 - 2 * 0.5)

    @pytest.mark.xfail(strict=True, reason='bug 3: evalXcode NameError sdot')
    def test_eval_xcode(self, core):
        core.setStoichiometricMatrix()
        core.addODEs()
        for ode in core.ODEs:
            assert core.evalXcode(ode) == pytest.approx(ode())

    @pytest.mark.xfail(strict=True, reason='bug 5: addODEs prints every term')
    def test_add_odes_is_silent(self, core, capsys):
        core.setStoichiometricMatrix()
        capsys.readouterr()
        core.addODEs()
        assert capsys.readouterr().out == ''

    def test_parameter_rule(self, core):
        A = core.A
        assert isinstance(A, core2.AssignmentRule)
        assert A.formula == 'k5*2' and A() == 6.0
        assert core.R3.A is A and A.isParameterOf() == ['R3']
        core.k5.setValue(4.0)
        assert A() == 8.0 and core.R3() == pytest.approx(8.0)

    def test_fixed_species_rule(self, core):
        X4 = core.X4
        assert isinstance(X4, core2.SpeciesAssignmentRule)
        assert X4.fixed and X4.getCompartment() is core.cell
        assert X4() == 20.0
        assert core.R3.products == [X4] and X4.isProductOf() == ['R3']

    def test_boundary_species_rule(self, rules_core):
        S2 = rules_core.S2
        assert isinstance(S2, core2.SpeciesAssignmentRule) and S2.fixed
        assert 'S2' in rules_core.hasFixedSpecies()
        assert rules_core.R3.substrates == [S2]
        rules_core.S1.setValue(1.5)
        assert S2() == 3.0 and rules_core.R3() == 3.0

    @pytest.mark.xfail(strict=True, reason='bug 1: nested rules are not re-linked')
    def test_nested_rules(self, string_model):
        mod = string_model(NESTED_RULES)
        core = build_core(mod)
        assert (core.a(), core.b(), core.c()) == (mod.a, mod.b, mod.c) == (11, 5.5, 4.5)
        core.k3.setValue(2.0)
        assert core.a() == 14.0 and core.R1() == 14.0

    def test_piecewise_rule(self, rules_core):
        (pw,) = rules_core.piecewise_functions
        assert pw._names == ['S1', 'thr']
        assert rules_core.pw() == 1.0 and pw() == 1.0
        rules_core.S1.setValue(0.1)
        assert rules_core.pw() == 2.0 and rules_core.R1() == 2.0

    @pytest.mark.xfail(strict=True, reason='bug 5: piecewise rule prints debug code')
    def test_piecewise_rule_is_silent(self, rules_mod, capsys):
        capsys.readouterr()
        build_core(rules_mod)
        assert 'piecewise' not in capsys.readouterr().out

    def test_rate_rule(self, rules_core):
        (rr,) = rules_core.rate_rules
        assert rr.name == 'p' and rr.getFormula() == '-kp*p'
        assert rr() == pytest.approx(-0.1)
        rules_core.kp.setValue(0.5)
        assert rr() == pytest.approx(-0.5)


# ---------------------------------------------------------------------------
# Events
# ---------------------------------------------------------------------------


@pytest.mark.model
class TestEvents:
    def test_attributes(self, rules_core):
        assert rules_core.hasEvents() == ['ev1']
        ev = rules_core.ev1
        assert ev.formula == '_TIME_ >= 5.0' and ev.delay == 1.0
        assert ev.priority is None and ev.persistent
        assert [(a.name, a.formula) for a in ev.assignments] == [
            ('k1', '3.0'),
            ('S1', 'k2*2'),
        ]
        assert ev._TIME_ is rules_core._TIME_

    def test_delayed_assignment(self, rules_core):
        """Values are calculated when the trigger fires and assigned after the delay."""
        ev, k1, S1 = rules_core.ev1, rules_core.k1, rules_core.S1
        for t in (0.0, 4.9):
            ev(t)
            assert not ev.state and (k1(), S1()) == (1.0, 1.0)
        ev(5.0)
        assert ev.state and rules_core._TIME_() == 5.0
        rules_core.k2.setValue(5.0)  # after the trigger: not used
        ev(5.5)
        assert (k1(), S1()) == (1.0, 1.0)
        ev(6.0)
        assert (k1(), S1()) == (3.0, 4.0)

    def test_fires_on_each_rising_edge(self, rules_core):
        ev, S1 = rules_core.ev1, rules_core.S1
        ev(5.0)
        ev(6.0)
        assert S1() == 4.0
        rules_core.k2.setValue(5.0)
        ev(7.0)  # trigger still true: no new assignment
        assert S1() == 4.0
        ev(1.0)  # trigger false
        ev(5.0)
        ev(6.0)
        assert S1() == 10.0


# ---------------------------------------------------------------------------
# iValues and netStoich
# ---------------------------------------------------------------------------


@pytest.mark.model
class TestOptions:
    def test_current_values(self, core_mod):
        core_mod.k1 = 5.0
        core_mod.cell = 3.0
        assert build_core(core_mod).k1() == 1.0
        core = build_core(core_mod, iValues=False)
        assert core.k1() == 5.0 and core.cell() == 3.0

    @pytest.mark.xfail(strict=True, reason='bug 4: iValues=False changes the model')
    def test_current_values_leave_model_unchanged(self, core_mod):
        init = dict(core_mod.__InitDict__)
        core_mod.k1 = 5.0
        core_mod.cell = 3.0
        build_core(core_mod, iValues=False)
        assert core_mod.__compartments__['cell']['size'] == 2.0
        assert core_mod.__InitDict__ == init
        assert build_core(core_mod).k1() == 1.0

    @pytest.mark.xfail(strict=True, reason='bug 4: iValues=False changes the model')
    def test_export_after_current_value_export(self, core_mod, tmp_path):
        core_mod.k1 = 5.0
        core_mod.savePSC(filename='current', directory=str(tmp_path), iValues=False)
        core_mod.savePSC(filename='initial', directory=str(tmp_path))
        reloaded = pysces.model('initial.psc', dir=str(tmp_path))
        assert reloaded.k1 == 1.0

    def test_gross_stoichiometry(self, string_model):
        mod = string_model(AUTOCATALYSIS)
        net = core2.NewCore(mod).R1
        assert net.stoichiometry == {'X0': -1.0, 'S1': 1.0}
        assert (net.hasSubstrates(), net.hasProducts()) == (['X0'], ['S1'])
        gross = core2.NewCore(mod, netStoich=False).R1
        assert gross.multistoich == [('X0', -1.0), ('S1', -1.0), ('S1', 2.0)]
        assert gross.multistoich_enabled
        assert (gross.hasSubstrates(), gross.hasProducts()) == (['X0', 'S1'], ['S1'])

    @pytest.mark.xfail(strict=True, reason='bug 6: gross stoichiometry keeps first')
    def test_gross_stoichiometric_matrix(self, string_model):
        mod = string_model(AUTOCATALYSIS)
        core = core2.NewCore(mod, netStoich=False)
        assert core.R1.stoichiometry == {'X0': -1.0, 'S1': 1.0}
        core.setStoichiometricMatrix()
        assert_allclose(core.stoichiometric_matrix(), [[1.0, -1.0]])


# ---------------------------------------------------------------------------
# Building blocks
# ---------------------------------------------------------------------------


@pytest.mark.basic
class TestBuildingBlocks:
    def test_annotations(self):
        p = core2.Parameter('k', 1.0)
        assert p.getAnnotation() == {}
        p.setAnnotation('sbml_name', 'rate constant')
        notes = p.getAnnotation()
        notes['other'] = 1  # a copy
        assert p.getAnnotation() == {'sbml_name': 'rate constant'}

    def test_number(self):
        p = core2.Parameter('k', 1.0)
        p.setValue(2.0)
        assert (p(), p.getValue(), p.value_initial) == (2.0, 2.0, 1.0)
        p.setName('k2')
        assert p.getName() == p.get('name') == 'k2'

    def test_time(self):
        t = core2.Time()
        assert t() == 0
        t.set(3.5)
        assert t() == 3.5

    def test_function(self):
        f = core2.Function('f')
        f.setArg('x')
        f.setArg('y')
        f.addFormula('x*y + 1')
        assert f(2.0, 3.0) == 7.0 and f(1.0, 1.0) == 2.0

    def test_units(self):
        mole = core2.BaseUnit('mole', 'substance')
        assert (mole(), mole.getType()) == (1.0, 'substance')
        mmole = core2.SimpleUnit(mole, 'mmole', scale=-3)
        assert mmole() == pytest.approx(1e-3) and mmole.getType() == 'substance'
        per_litre = core2.SimpleUnit(core2.BaseUnit('litre', 'volume'), 'pl', exp=-1)
        mM = core2.CompoundUnit()
        mM.addUnit(mmole)
        mM.addUnit(per_litre)
        assert mM() == pytest.approx(1e-3) and mM.name == 'mmolepl'
        assert mM.hasUnits() == ['mmole', 'pl'] and mM.getUnits()[0] is mmole
        named = core2.CompoundUnit('conc')
        named.addUnit(mmole)
        assert named.name == 'conc'
        with pytest.raises(AssertionError, match='Type must be one of'):
            core2.BaseUnit('gram', 'mass')

    @pytest.mark.parametrize(
        'dim, kind', [(0, 'isPoint'), (1, 'isLength'), (2, 'isArea'), (3, 'isVolume')]
    )
    def test_compartment_dimensions(self, dim, kind):
        c = core2.Compartment('c', compartment='outer')
        c.setSize(2.0, dim)
        kinds = ['isPoint', 'isLength', 'isArea', 'isVolume']
        assert [getattr(c, k)() for k in kinds] == [k == kind for k in kinds]
        assert c.hasCompartment() and c.getCompartment() == 'outer'

    def test_compartment_invalid_dimensions(self):
        with pytest.raises(AssertionError, match='4 dimensions'):
            core2.Compartment('c').setSize(1.0, 4)

    def test_compartment_contents(self):
        c = core2.Compartment('c')
        s, r = core2.Species('S1', 1.0), core2.Reaction('R1')
        for _ in range(2):  # no duplicates
            c.addSpecies(s)
            c.addReaction(r)
        assert (c.hasSpecies(), c.hasReactions()) == (['S1'], ['R1'])
        assert c.S1 is s and c.R1 is r

    def test_compartment_given_area(self):
        c = core2.Compartment('c')
        c.setSize(2.0, 3)
        c.setArea(5.0)
        assert c.area == 5.0

    @pytest.mark.xfail(strict=True, reason='bug 7: setArea overwrites the area')
    @pytest.mark.parametrize(
        'dim, area', [(2, 4.0), (3, (36 * math.pi * 4.0**2) ** (1 / 3))]
    )
    def test_compartment_computed_area(self, dim, area):
        c = core2.Compartment('c')
        c.setSize(4.0, dim)
        c.setArea()
        assert c.area == pytest.approx(area)

    @pytest.mark.xfail(strict=True, reason='bug 2: MapList.asSet uses __getslice__')
    def test_maplist_as_set(self):
        assert core2.MapList(['a', 'b', 'a']).asSet() == {'a', 'b'}


# ---------------------------------------------------------------------------
# StructMatrix (rows and columns are a permutation of their sources)
# ---------------------------------------------------------------------------


@pytest.mark.basic
class TestStructMatrix:
    @pytest.fixture
    def sm(self):
        sm = core2.StructMatrix(np.arange(6.0).reshape(3, 2), [2, 0, 1], [1, 0])
        sm.setRow(['a', 'b', 'c'])
        sm.setCol(['x', 'y'])
        return sm

    def test_labels_follow_indexes(self, sm):
        assert sm() is sm.array and sm.shape == (3, 2)
        assert (sm.row, sm.col) == (['c', 'a', 'b'], ['y', 'x'])
        assert sm.getLabels() == (sm.row, sm.col)
        assert (sm.getLabels('row'), sm.getLabels('col')) == (sm.row, sm.col)
        assert sm.getIndexes() == ([2, 0, 1], [1, 0])
        assert (sm.getIndexes('row'), sm.getIndexes('col')) == ([2, 0, 1], [1, 0])

    def test_by_position(self, sm):
        assert_allclose(sm.getRowsByIdx(0, 2), sm.array[[0, 2]])
        assert_allclose(sm.getColsByIdx(1), sm.array[:, [1]])

    def test_by_name(self, sm):
        assert_allclose(sm.getRowsByName('b', 'c'), sm.array[[2, 0]])
        assert_allclose(sm.getColsByName('x'), sm.array[:, [1]])
        assert sm.getByName('a', 'x') == sm.array[1, 1]
        sm.setByName('a', 'x', 42.0)
        assert sm.array[1, 1] == 42.0

    def test_invalid_name_or_index(self, sm):
        with pytest.raises(AssertionError, match='invalid name'):
            sm.getByName('nothing', 'x')
        with pytest.raises(AssertionError, match='invalid name'):
            sm.setByName('a', 'nothing', 1.0)
        with pytest.raises(AssertionError, match='invalid index'):
            sm.getByIdx(3, 0)

    def test_name_lookup_needs_labels(self):
        sm = core2.StructMatrix(np.zeros((2, 2)), [0, 1], [0, 1])
        with pytest.raises(AssertionError, match='row labels'):
            sm.getRowsByName('a')
        with pytest.raises(AssertionError, match='column labels'):
            sm.getColsByName('a')

    @pytest.mark.xfail(strict=True, reason='bug 8: getByIdx uses indices as positions')
    def test_get_by_original_index(self, sm):
        for i, r in enumerate(sm.ridx):
            for j, c in enumerate(sm.cidx):
                assert sm.getByIdx(r, c) == sm.array[i, j]

    @pytest.mark.xfail(strict=True, reason='bug 8: setByIdx uses indices as positions')
    def test_set_by_original_index(self, sm):
        for i, r in enumerate(sm.ridx):
            for j, c in enumerate(sm.cidx):
                sm.setByIdx(r, c, 100.0 + 10 * i + j)
                assert sm.array[i, j] == 100.0 + 10 * i + j

    @pytest.mark.xfail(strict=True, reason='bug 8: unknown labels print, return None')
    @pytest.mark.parametrize('method', ['getRowsByName', 'getColsByName'])
    def test_unknown_label(self, sm, method):
        with pytest.raises((KeyError, ValueError), match='nothing'):
            getattr(sm, method)('nothing')
