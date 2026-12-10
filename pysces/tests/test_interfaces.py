"""
Model import and export through core2 (``PyscesInterfaces`` and
``core2/PyscesCore2Interfaces.py``): ``savePSC``/``exportSBML``,
``pysces.interface`` (``writeMod2PSC``, ``writeMod2SBML``, ``readMod2Core``,
``writeCore2PSC``, ``writeCore2SBML``, ``convertSBML2PSC``) and
``pysces.loadSBML``.

The export tests write a model, load the result again and compare steady
states or simulations. The SBML import tests build small SBML models with
libSBML; they all derive from ``X0 -> S1 -> X2`` (``k1*X0``, ``k2*S1``, one
compartment ``cell`` of size 2, concentrations), so ``S1 = 1`` at steady
state and ``dS1/dt = (k1*X0 - k2*S1)/cell``.

Known bugs (strict xfails until fixed), user decisions 2026-12-09:

1. ``exportSBML`` (SBML L3) does not set ``constant`` on variable species.
   L3 requires it on every species, so every exported model fails libSBML
   validation (error 20623). Variable species, and fixed species that a rule
   changes, should get ``constant=false``.
2. Function definitions are exported without ``lambda``/arguments (invalid
   SBML); the imported PSC has ``Function: f1 {`` and ``State()`` raises
   ``IndexError``.
3. Assignment rules on species are not exported. A rule on a fixed
   (boundary) species (``!F X4 = X0*cell``) should be exported. A rule on a
   variable species that a reaction changes (``!F S2 = 2*S1``) is invalid in
   SBML, and the export should raise a clear error rather than change the
   model (user decision 2026-12-09; loading such a PSC model should fail
   too, see ``test_model_rules.py``).
4. A piecewise assignment rule is exported as ``pw = __pw0__`` (the internal
   name: invalid SBML), and importing it raises ``AttributeError``.
5. Compartments are exported without ``spatialDimensions``; the imported PSC
   has ``Compartment: cell, 2.0, 0``.
6. Initial assignments (``!I``) are lost by ``savePSC`` and ``exportSBML``:
   the parameter is written with its plain initial value.
7. ``pysces.interface.writeCore2SBML`` always raises ``TypeError``
   (``CoreToSBML`` is called without its ``debug`` argument).
8. ``exportSBML`` prints ``INFO: parameter "k1" not initialised ...`` for
   nearly every (initialised) parameter.
9. An SBML ``initialAssignment`` prints ``FATAL: PySCeS does not support
   InitialAssignments`` and is dropped, so the model runs with the wrong
   value. It should be imported as ``!I``.
10. Piecewise in an SBML kinetic law is written into the PSC rate equation as
    ``piecewise(2, S1 > thr, 3)``, which the PSC parser rejects. It should
    import (piecewise in rate equations is to be supported, see ``P1`` in
    ``test_model_rules.py``).
11. ``numpy.log10`` is exported as ``ln`` (wrong maths): the kinetic law is
    set with libSBML's L1 formula parser, which reads ``log`` as ``ln``.
12. ``numpy.maximum``/``numpy.minimum`` are exported without any kinetic law
    maths; importing the file then raises ``AttributeError``.
13. Uninitialised parameters (value ``None``): ``exportSBML`` writes 0.001 and
    also stores 0.001 in the model's ``__InitDict__``. It should write the
    parameter without a value and leave the model alone. On import, an SBML
    parameter without a value prints ``ERROR: NaN detected`` and becomes 0.0;
    it should become an uninitialised parameter (warning, ``None``), as in a
    PSC file.
14. SBML import rescales compartments smaller than 1e-6 and writes the
    rescaled size into the PSC file (``Compartment: cell, 1.0, 3`` for 1e-9).
    Rescaling must be internal and invisible (user decision 2026-12-01, see
    ``TestCompartmentRescaling`` in ``test_model_compartments.py``), so the
    PSC file should keep the original size.
15. ``csymbol time`` in an SBML kinetic law becomes ``_TIME_`` in the PSC rate
    equation. Simulations are correct, but PySCeS also takes ``_TIME_`` for an
    uninitialised parameter (load warning, listed in ``mod.parameters``). Time
    in rate equations is to be supported (see bug 8 in ``test_parse.py``).
16. SBML models that mix species in amounts and in concentrations get one
    global ``Species_In_Conc: False`` with ``nan`` initial values for the
    concentration species, and fail when evaluated. The import should raise a
    clear error.
17. ``writeMod2PSC(getstrbuf=True)`` also writes the file, although the
    docstring says the buffer is returned "instead of writing to disk".
    User decision 2026-12-09: fix the code (return the buffer only).

Not a bug: ``Output_In_Conc`` is not preserved through SBML (SBML has no such
field). Never called, on the removal list and not tested (user decision
2026-12-09): ``PscToCore`` (cannot work), and in ``SbmlToCore``
``removeCompartmentFromKineticLaw`` (Python 2 ElementTree API),
``getSbmlStringFromString`` and ``setReservedTerm``.
"""

import math
import os

import numpy as np
import pytest
from numpy.testing import assert_allclose

import pysces

from .test_core2 import AUTOCATALYSIS, CORE_MODEL, RULES_MODEL

try:
    import libsbml
except ImportError:  # the SBML tests are skipped (sbml marker)
    libsbml = None

pytestmark = pytest.mark.model

# Two compartments, species in amounts (transport rate laws in amount/time).
AMOUNT_MODEL = '''
Species_In_Conc: False
Output_In_Conc: False
FIX: X0
Compartment: c1, 0.5, 3
Compartment: c2, 2.0, 3
R1@c1:
    X0 > S1
    k1*X0
R2@c1:
    S1 = S2
    kf*S1 - kr*S2
R3@c2:
    S2 = $pool
    k3*S2
X0@c1 = 1.0
S1@c1 = 0.0
S2@c2 = 0.0
k1 = 1.0
kf = 2.0
kr = 1.0
k3 = 0.5
'''

# Base for small export cases: R1 is replaced by the test.
LINEAR = '''
FIX: X0 X2
Compartment: cell, 2.0, 3
R1@cell:
    X0 = S1
    {rate}
R2@cell:
    S1 = X2
    k2*S1
{extra}
X0@cell = 1.0
X2@cell = 0.0
S1@cell = 1.0
k1 = 1.0
k2 = 1.0
a = 100.0
b = 2.0
c = 2.0
thr = 1.0
'''


def linear(rate='k1*X0', extra=''):
    return LINEAR.format(rate=rate, extra=extra)


# !I k3 = k2 + 5 (= 6) and an uninitialised parameter kunit
INIT_MODEL = linear(rate='k1*X0*k3', extra='!I k3 = k2 + 5\n') + 'k3 = 0.0\n'
UNINIT_MODEL = linear(rate='k1*X0*kunit')


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def steady_state(mod):
    """Steady-state species and fluxes keyed by name."""
    mod.mode_solver = 'HYBRD'
    mod.State()
    assert mod.__StateOK__
    return (
        dict(zip(mod.species, mod.state_species)),
        dict(zip(mod.reactions, mod.state_flux)),
    )


def assert_same_steady_state(orig, new):
    s_orig, j_orig = steady_state(orig)
    s_new, j_new = steady_state(new)
    assert set(s_new) == set(s_orig)
    assert set(j_new) == set(j_orig)
    for n in s_orig:
        assert s_new[n] == pytest.approx(s_orig[n], rel=1e-8), n
    for n in j_orig:
        assert j_new[n] == pytest.approx(j_orig[n], rel=1e-8), n


def save_and_reload(mod, tmp_path, name='rt'):
    mod.savePSC(filename=name, directory=str(tmp_path))
    return pysces.model(f'{name}.psc', dir=str(tmp_path))


def export_and_reload(mod, tmp_path, name='rt'):
    mod.exportSBML(filename=name, directory=str(tmp_path))
    return pysces.loadSBML(f'{name}.xml', sbmldir=str(tmp_path), pscdir=str(tmp_path))


def export_document(mod, tmp_path, name='doc'):
    """Export ``mod`` to SBML and read the file back with libSBML."""
    mod.exportSBML(filename=name, directory=str(tmp_path))
    return libsbml.readSBMLFromFile(str(tmp_path / f'{name}.xml'))


def sbml_errors(doc):
    """libSBML error ids (severity error or worse) after a consistency check."""
    doc.checkConsistency()
    return sorted(
        {
            doc.getError(i).getErrorId()
            for i in range(doc.getNumErrors())
            if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
        }
    )


def kinetic_law(doc, reaction):
    math_ = doc.getModel().getReaction(reaction).getKineticLaw().getMath()
    return None if math_ is None else libsbml.formulaToL3String(math_)


class SBMLBuilder:
    """A small SBML L3V2 model: ``X0 -> S1 -> X2`` in compartment ``cell``.

    Species are added with ``species``; reactions with ``reaction``. Without
    any reactions, ``build`` adds the default ``R1: k1*X0``, ``R2: k2*S1``.
    """

    def __init__(self, size=2.0, amounts=False):
        self.doc = libsbml.SBMLDocument(3, 2)
        self.model = m = self.doc.createModel()
        m.setId('hand')
        c = m.createCompartment()
        c.setId('cell')
        c.setSize(size)
        c.setSpatialDimensions(3)
        c.setConstant(True)
        self.species('X0', 1.0, boundary=True, amount=amounts)
        self.species('S1', 0.5, amount=amounts)
        self.species('X2', 0.0, boundary=True, amount=amounts)
        self.parameter('k1', 1.0)
        self.parameter('k2', 1.0)

    def species(self, sid, value, boundary=False, amount=False):
        s = self.model.createSpecies()
        s.setId(sid)
        s.setCompartment('cell')
        s.setBoundaryCondition(boundary)
        s.setConstant(False)
        s.setHasOnlySubstanceUnits(amount)
        if amount:
            s.setInitialAmount(value)
        else:
            s.setInitialConcentration(value)
        return s

    def parameter(self, pid, value=None, constant=True):
        p = self.model.createParameter()
        p.setId(pid)
        p.setConstant(constant)
        if value is not None:
            p.setValue(value)
        return p

    def reaction(self, rid, subs, prods, formula, local=None, reversible=True):
        r = self.model.createReaction()
        r.setId(rid)
        r.setReversible(reversible)
        for s in subs:
            ref = r.createReactant()
            ref.setSpecies(s)
            ref.setStoichiometry(1)
            ref.setConstant(True)
        for s in prods:
            ref = r.createProduct()
            ref.setSpecies(s)
            ref.setStoichiometry(1)
            ref.setConstant(True)
        if formula is not None:
            kl = r.createKineticLaw()
            kl.setMath(libsbml.parseL3Formula(formula))
            for k, v in (local or {}).items():
                lp = kl.createLocalParameter()
                lp.setId(k)
                lp.setValue(v)
        return r

    def default_reactions(self, r1='k1*X0', r2='k2*S1'):
        self.reaction('R1', ['X0'], ['S1'], r1)
        self.reaction('R2', ['S1'], ['X2'], r2)

    def assignment_rule(self, variable, formula):
        r = self.model.createAssignmentRule()
        r.setVariable(variable)
        r.setMath(libsbml.parseL3Formula(formula))

    def rate_rule(self, variable, formula):
        r = self.model.createRateRule()
        r.setVariable(variable)
        r.setMath(libsbml.parseL3Formula(formula))

    def build(self):
        if self.model.getNumReactions() == 0:
            self.default_reactions()
        return libsbml.writeSBMLToString(self.doc)

    def load(self, tmp_path, name='hand'):
        (tmp_path / f'{name}.xml').write_text(self.build())
        return pysces.loadSBML(
            f'{name}.xml', sbmldir=str(tmp_path), pscdir=str(tmp_path)
        )


@pytest.fixture
def sbml():
    return SBMLBuilder()


# ---------------------------------------------------------------------------
# PSC export (savePSC, writeMod2PSC, writeCore2PSC)
# ---------------------------------------------------------------------------


class TestPSCExport:
    @pytest.mark.parametrize(
        'fstring',
        [CORE_MODEL, AUTOCATALYSIS, AMOUNT_MODEL],
        ids=['core', 'autocatalysis', 'amounts'],
    )
    def test_roundtrip(self, string_model, tmp_path, fstring):
        mod = string_model(fstring, name='orig')
        reloaded = save_and_reload(mod, tmp_path)
        assert set(reloaded.parameters) == set(mod.parameters)
        for p in mod.parameters:
            assert getattr(reloaded, p) == pytest.approx(getattr(mod, p))
        assert_same_steady_state(mod, reloaded)

    @pytest.mark.cvode
    def test_roundtrip_rules_events(self, string_model, tmp_path):
        """Rules, a piecewise, a rate rule and an event (priority None)."""
        mod = string_model(RULES_MODEL, name='orig')
        reloaded = save_and_reload(mod, tmp_path)
        assert [
            (e.name, e.delay, e.priority, e.persistent) for e in reloaded.__events__
        ] == [('ev1', 1.0, None, True)]
        sims = []
        for m in (mod, reloaded):
            m.sim_end = 10
            m.sim_points = 21
            m.Simulate()
            sims.append(m.data_sim.getSimData('S1', 'S2', 'p', 'pw'))
        assert_allclose(sims[1], sims[0], rtol=1e-6)

    def test_uninitialised_parameter(self, string_model, tmp_path):
        """Written as ``None``, which reloads as an uninitialised parameter."""
        mod = string_model(UNINIT_MODEL, name='orig')
        assert mod.kunit is None
        reloaded = save_and_reload(mod, tmp_path)
        assert 'kunit = None' in (tmp_path / 'rt.psc').read_text()
        assert reloaded.kunit is None

    @pytest.mark.xfail(strict=True, reason='bug 6: !I lost by savePSC')
    def test_initial_assignment(self, string_model, tmp_path):
        mod = string_model(INIT_MODEL, name='orig')
        assert mod.k3 == 6.0
        reloaded = save_and_reload(mod, tmp_path)
        assert reloaded.k3 == 6.0

    def test_strbuf(self, linear1, tmp_path):
        buf = pysces.interface.writeMod2PSC(
            linear1, filename='buf', directory=str(tmp_path), getstrbuf=True
        )
        text = buf.getvalue()
        assert 'FIX: ' in text
        for r in linear1.reactions:
            assert f'\n{r}' in text
        (tmp_path / 'text.psc').write_text(text)
        reloaded = pysces.model('text.psc', dir=str(tmp_path))
        assert_same_steady_state(linear1, reloaded)

    @pytest.mark.xfail(strict=True, reason='bug 17: getstrbuf also writes the file')
    def test_strbuf_writes_no_file(self, linear1, tmp_path):
        pysces.interface.writeMod2PSC(
            linear1, filename='buf', directory=str(tmp_path), getstrbuf=True
        )
        assert not (tmp_path / 'buf.psc').exists()

    def test_default_filename(self, linear1, tmp_path):
        """Without a filename, the model name; ``.psc`` is added."""
        pysces.interface.writeMod2PSC(linear1)
        assert (tmp_path / 'pysces_test_linear1.psc').exists()
        pysces.interface.writeMod2PSC(linear1, filename='other')
        assert (tmp_path / 'other.psc').exists()

    def test_write_core(self, linear1, tmp_path):
        pysces.interface.readMod2Core(linear1)
        pysces.interface.writeCore2PSC(filename='core', directory=str(tmp_path))
        reloaded = pysces.model('core.psc', dir=str(tmp_path))
        assert_same_steady_state(linear1, reloaded)

    def test_missing_directory(self, linear1, tmp_path):
        with pytest.raises(AssertionError, match='does not exist'):
            linear1.savePSC(filename='x', directory=str(tmp_path / 'missing'))


# ---------------------------------------------------------------------------
# SBML export (exportSBML, writeMod2SBML, writeCore2SBML)
# ---------------------------------------------------------------------------


@pytest.fixture(params=['linear1', 'branch1', 'moiety1', 'autocatalysis', 'amounts'])
def valid_model(request, string_model):
    """Models whose SBML export has no other validation errors than bug 1."""
    if request.param == 'autocatalysis':
        return string_model(AUTOCATALYSIS, name='autocat')
    if request.param == 'amounts':
        return string_model(AMOUNT_MODEL, name='amounts')
    return request.getfixturevalue(request.param)


@pytest.mark.sbml
class TestSBMLExport:
    def test_only_species_constant_invalid(self, valid_model, tmp_path):
        """Pins the export: bug 1 is its only validation error."""
        doc = export_document(valid_model, tmp_path)
        assert sbml_errors(doc) == [20623]

    @pytest.mark.xfail(strict=True, reason='bug 1: species without constant')
    def test_validates(self, valid_model, tmp_path):
        doc = export_document(valid_model, tmp_path)
        assert sbml_errors(doc) == []
        for s in doc.getModel().getListOfSpecies():
            assert s.isSetConstant()
            assert s.getConstant() == (s.getId() in valid_model.fixed_species)

    def test_level2(self, linear1, tmp_path, monkeypatch):
        """SBML L2V4 (no ``constant`` on species needed) validates."""
        monkeypatch.setattr(pysces.interface, 'sbml_level', 2)
        monkeypatch.setattr(pysces.interface, 'sbml_version', 4)
        doc = export_document(linear1, tmp_path)
        assert (doc.getLevel(), doc.getVersion()) == (2, 4)
        assert sbml_errors(doc) == []
        reloaded = pysces.loadSBML(
            'doc.xml', sbmldir=str(tmp_path), pscdir=str(tmp_path)
        )
        assert_same_steady_state(linear1, reloaded)

    @pytest.mark.parametrize(
        'fstring',
        [
            AUTOCATALYSIS,
            # Output_In_Conc is not kept (SBML has no such field)
            AMOUNT_MODEL.replace('Output_In_Conc: False', 'Output_In_Conc: True'),
        ],
        ids=['autocatalysis', 'amounts'],
    )
    def test_roundtrip(self, string_model, tmp_path, fstring):
        mod = string_model(fstring, name='orig')
        reloaded = export_and_reload(mod, tmp_path)
        assert_same_steady_state(mod, reloaded)

    def test_compartment_added(self, linear1, tmp_path, capsys):
        """A model without compartments is exported with one called Cell."""
        doc = export_document(linear1, tmp_path)
        assert 'adding one called "Cell"' in capsys.readouterr().out
        comps = doc.getModel().getListOfCompartments()
        assert [(c.getId(), c.getSize()) for c in comps] == [('Cell', 1.0)]
        assert {s.getCompartment() for s in doc.getModel().getListOfSpecies()} == {
            'Cell'
        }

    def test_structure(self, string_model, tmp_path):
        """Reactions, stoichiometry, reversibility, modifiers and boundaries."""
        mod = string_model(CORE_MODEL.replace('X0 = S1', 'X0 > S1'), name='orig')
        doc = export_document(mod, tmp_path)
        model = doc.getModel()
        r1 = model.getReaction('R1')
        assert not r1.getReversible()
        assert model.getReaction('R2').getReversible()
        assert [m.getSpecies() for m in r1.getListOfModifiers()] == ['S2']
        assert [
            (s.getSpecies(), s.getStoichiometry()) for s in r1.getListOfReactants()
        ] == [('X0', 1.0)]
        bc = {s.getId(): s.getBoundaryCondition() for s in model.getListOfSpecies()}
        assert bc == {'X0': True, 'X4': True, 'S1': False, 'S2': False}
        mod = string_model(AUTOCATALYSIS, name='auto')
        doc = export_document(mod, tmp_path, 'auto')
        r1 = doc.getModel().getReaction('R1')
        # net stoichiometry
        assert [
            (s.getSpecies(), s.getStoichiometry()) for s in r1.getListOfReactants()
        ] == [('X0', 1.0)]
        assert [
            (s.getSpecies(), s.getStoichiometry()) for s in r1.getListOfProducts()
        ] == [('S1', 1.0)]

    def test_parameter_rule_and_rate_rule(self, string_model, tmp_path):
        doc = export_document(string_model(RULES_MODEL, name='orig'), tmp_path)
        model = doc.getModel()
        rules = {
            r.getVariable(): (
                r.getElementName(),
                libsbml.formulaToL3String(r.getMath()),
            )
            for r in model.getListOfRules()
        }
        assert rules['p'] == ('rateRule', '-kp * p')
        mod = string_model(CORE_MODEL, name='core')
        doc = export_document(mod, tmp_path, 'core')
        model = doc.getModel()
        rules = {
            r.getVariable(): libsbml.formulaToL3String(r.getMath())
            for r in model.getListOfRules()
        }
        assert rules['A'] == 'k5 * 2'

    def test_event(self, string_model, tmp_path):
        doc = export_document(string_model(RULES_MODEL, name='orig'), tmp_path)
        model = doc.getModel()
        (ev,) = model.getListOfEvents()
        assert ev.getId() == 'ev1'
        trigger = libsbml.writeMathMLToString(ev.getTrigger().getMath())
        assert 'definitionURL="http://www.sbml.org/sbml/symbols/time"' in trigger
        assert ev.getTrigger().getPersistent()
        assert libsbml.formulaToL3String(ev.getDelay().getMath()) == '1'
        assert not ev.isSetPriority()
        assigned = {
            a.getVariable(): libsbml.formulaToL3String(a.getMath())
            for a in ev.getListOfEventAssignments()
        }
        assert assigned == {'k1': '3', 'S1': 'k2 * 2'}

    @pytest.mark.parametrize(
        'expr, expected',
        [
            ('numpy.log(b)', 'ln(b)'),
            ('numpy.exp(c)', 'exp(c)'),
            ('numpy.sqrt(a)', 'sqrt(a)'),
            ('c**2', 'c^2'),
            ('numpy.sin(c)', 'sin(c)'),
            ('numpy.floor(b)', 'floor(b)'),
            ('numpy.pi', 'pi'),
            pytest.param(
                'numpy.log10(a)',
                'log10(a)',
                marks=pytest.mark.xfail(strict=True, reason='bug 11: log10 -> ln'),
            ),
            pytest.param(
                'numpy.maximum(c, 1.0)',
                'max(c, 1)',
                marks=pytest.mark.xfail(strict=True, reason='bug 12: no maths'),
            ),
            pytest.param(
                'numpy.minimum(c, 3.0)',
                'min(c, 3)',
                marks=pytest.mark.xfail(strict=True, reason='bug 12: no maths'),
            ),
        ],
    )
    def test_maths(self, string_model, tmp_path, expr, expected):
        mod = string_model(linear(rate=f'k1*X0*{expr}'), name='orig')
        doc = export_document(mod, tmp_path)
        assert kinetic_law(doc, 'R1') == f'k1 * X0 * {expected}'

    def test_ivalues(self, linear1, tmp_path):
        """iValues=False exports the current values."""
        linear1.State()
        linear1.exportSBML(filename='cur', directory=str(tmp_path), iValues=False)
        doc = libsbml.readSBMLFromFile(str(tmp_path / 'cur.xml'))
        model = doc.getModel()
        for s, v in zip(linear1.species, linear1.state_species):
            assert model.getSpecies(s).getInitialConcentration() == pytest.approx(v)

    def test_strbuf_and_document(self, linear1, tmp_path):
        buf = pysces.interface.writeMod2SBML(linear1, getstrbuf=True)
        text = buf.getvalue()
        assert text.startswith(
            '<?xml version="1.0" encoding="utf-8"?>\n<!-- Created with PySCeS'
        )
        doc = libsbml.readSBMLFromString(text)
        assert doc.getModel().getNumReactions() == 4
        doc = pysces.interface.writeMod2SBML(linear1, getdocument=True)
        assert isinstance(doc, libsbml.SBMLDocument)
        assert doc.getModel().getNumReactions() == 4
        # neither writes a file
        assert list(tmp_path.iterdir()) == [tmp_path / 'output']

    def test_default_filename(self, linear1, tmp_path):
        linear1.exportSBML()
        assert (tmp_path / 'pysces_test_linear1.xml').exists()

    @pytest.mark.xfail(strict=True, reason='bug 2: function without lambda')
    def test_function(self, string_model, tmp_path):
        mod = string_model(
            'Function: mm, V, s {\nV*s/(1 + s)\n}\n' + linear(rate='mm(k1, X0)'),
            name='orig',
        )
        doc = export_document(mod, tmp_path)
        (fd,) = doc.getModel().getListOfFunctionDefinitions()
        assert fd.getMath().isLambda()
        assert fd.getNumArguments() == 2
        reloaded = pysces.loadSBML(
            'doc.xml', sbmldir=str(tmp_path), pscdir=str(tmp_path)
        )
        assert_same_steady_state(mod, reloaded)

    @pytest.mark.xfail(strict=True, reason='bug 3: species rules not exported')
    def test_fixed_species_rule(self, string_model, tmp_path):
        extra = 'R3@cell:\n    S1 = X4\n    k2*S1\n!F X4 = X0*cell\n'
        fstring = linear(extra=extra).replace('FIX: X0 X2', 'FIX: X0 X2 X4')
        mod = string_model(fstring + 'X4@cell = 0.0\n', name='orig')
        doc = export_document(mod, tmp_path)
        assert [r.getVariable() for r in doc.getModel().getListOfRules()] == ['X4']
        assert doc.getModel().getSpecies('X4').getBoundaryCondition()
        reloaded = pysces.loadSBML(
            'doc.xml', sbmldir=str(tmp_path), pscdir=str(tmp_path)
        )
        assert_same_steady_state(mod, reloaded)

    @pytest.mark.xfail(strict=True, reason='bug 3: variable species rule exported')
    def test_variable_species_rule_raises(self, string_model, tmp_path):
        """Not valid in SBML either; the PSC model is not valid (see
        ``test_rule_on_reacting_variable_species_is_a_load_error``): once
        loading rejects it, this test needs another way to build the model."""
        extra = 'R3@cell:\n    S2 = X2\n    k2*S2\n!F S2 = 2*S1\n'
        mod = string_model(linear(extra=extra) + 'S2@cell = 0.0\n', name='orig')
        with pytest.raises((ValueError, RuntimeError), match='S2'):
            mod.exportSBML(filename='x', directory=str(tmp_path))

    @pytest.mark.xfail(strict=True, reason='bug 4: piecewise exported as __pw0__')
    def test_piecewise_rule(self, string_model, tmp_path):
        mod = string_model(
            linear(rate='k1*X0*pw', extra='!F pw = piecewise(2, S1 > thr, 3)\n')
            + 'pw = 1.0\n',
            name='orig',
        )
        doc = export_document(mod, tmp_path)
        (rule,) = doc.getModel().getListOfRules()
        assert rule.getMath().isPiecewise()
        reloaded = pysces.loadSBML(
            'doc.xml', sbmldir=str(tmp_path), pscdir=str(tmp_path)
        )
        assert_same_steady_state(mod, reloaded)

    @pytest.mark.xfail(strict=True, reason='bug 5: spatialDimensions not set')
    def test_compartment_dimensions(self, string_model, tmp_path):
        mod = string_model(linear(), name='orig')
        doc = export_document(mod, tmp_path)
        cell = doc.getModel().getCompartment('cell')
        assert cell.isSetSpatialDimensions()
        assert cell.getSpatialDimensions() == 3
        pysces.loadSBML('doc.xml', sbmldir=str(tmp_path), pscdir=str(tmp_path))
        assert 'Compartment: cell, 2.0, 3' in (tmp_path / 'doc.xml.psc').read_text()

    @pytest.mark.xfail(strict=True, reason='bug 6: !I lost by exportSBML')
    def test_initial_assignment(self, string_model, tmp_path):
        mod = string_model(INIT_MODEL, name='orig')
        doc = export_document(mod, tmp_path)
        (ia,) = doc.getModel().getListOfInitialAssignments()
        assert ia.getSymbol() == 'k3'
        assert libsbml.formulaToL3String(ia.getMath()) == 'k2 + 5'

    @pytest.mark.xfail(strict=True, reason='bug 7: writeCore2SBML TypeError')
    def test_write_core(self, linear1, tmp_path):
        pysces.interface.readMod2Core(linear1)
        pysces.interface.writeCore2SBML(filename='core', directory=str(tmp_path))
        reloaded = pysces.loadSBML(
            'core.xml', sbmldir=str(tmp_path), pscdir=str(tmp_path)
        )
        assert_same_steady_state(linear1, reloaded)

    @pytest.mark.xfail(strict=True, reason='bug 8: INFO for every parameter')
    def test_no_info_for_initialised_parameters(self, linear1, tmp_path, capsys):
        linear1.exportSBML(filename='x', directory=str(tmp_path))
        assert 'not initialised' not in capsys.readouterr().out

    def test_model_unchanged(self, linear1, tmp_path):
        before = dict(linear1.__InitDict__)
        linear1.exportSBML(filename='x', directory=str(tmp_path))
        assert linear1.__InitDict__ == before

    @pytest.mark.xfail(strict=True, reason='bug 13: 0.001 written, model changed')
    def test_uninitialised_parameter(self, string_model, tmp_path):
        mod = string_model(UNINIT_MODEL, name='orig')
        doc = export_document(mod, tmp_path)
        assert not doc.getModel().getParameter('kunit').isSetValue()
        assert mod.__InitDict__['kunit'] is None
        assert mod.kunit is None

    @pytest.mark.xfail(strict=True, reason='bug 13: uninitialised -> 0.001')
    def test_uninitialised_parameter_roundtrip(self, string_model, tmp_path):
        mod = string_model(UNINIT_MODEL, name='orig')
        reloaded = export_and_reload(mod, tmp_path)
        assert reloaded.kunit is None


# ---------------------------------------------------------------------------
# SBML import (loadSBML, convertSBML2PSC)
# ---------------------------------------------------------------------------


@pytest.mark.sbml
class TestSBMLImport:
    def test_base(self, sbml, tmp_path):
        mod = sbml.load(tmp_path)
        assert mod.species == ('S1',) or list(mod.species) == ['S1']
        assert set(mod.fixed_species) == {'X0', 'X2'}
        assert mod.cell == 2.0
        assert mod.__KeyWords__['Species_In_Conc']
        s, j = steady_state(mod)
        assert s['S1'] == pytest.approx(1.0)
        assert j == pytest.approx({'R1': 1.0, 'R2': 1.0})

    def test_simulation_divides_by_volume(self, sbml, tmp_path):
        """Kinetic laws are in amount/time: dS1/dt = (1 - S1)/cell."""
        mod = sbml.load(tmp_path)
        mod.sim_end = 4
        mod.sim_points = 5
        mod.Simulate()
        t = mod.data_sim.getTime()
        assert_allclose(
            mod.data_sim.getSimData('S1')[:, 1], 1 - 0.5 * np.exp(-t / 2), rtol=1e-5
        )

    def test_convert_file_names(self, sbml, tmp_path):
        (tmp_path / 'hand.xml').write_text(sbml.build())
        pysces.interface.convertSBML2PSC(
            'hand.xml', sbmldir=str(tmp_path), pscdir=str(tmp_path)
        )
        assert (tmp_path / 'hand.xml.psc').exists()
        pysces.interface.convertSBML2PSC(
            'hand.xml', sbmldir=str(tmp_path), pscfile='other', pscdir=str(tmp_path)
        )
        assert (tmp_path / 'other.psc').exists()

    def test_missing_file(self, tmp_path):
        with pytest.raises(RuntimeError, match='does not exist'):
            pysces.interface.convertSBML2PSC(
                'nope.xml', sbmldir=str(tmp_path), pscdir=str(tmp_path)
            )

    def test_function_definition(self, sbml, tmp_path):
        fd = sbml.model.createFunctionDefinition()
        fd.setId('mm')
        fd.setMath(libsbml.parseL3Formula('lambda(V, s, K, V*s/(K + s))'))
        # 2*S1/(1 + S1) = 1
        sbml.default_reactions(r2='mm(2*k2, S1, 1)')
        s, _ = steady_state(sbml.load(tmp_path))
        assert s['S1'] == pytest.approx(1.0)

    def test_local_parameters(self, sbml, tmp_path):
        """Local parameters with the same id become R1_ka and R2_ka."""
        sbml.reaction('R1', ['X0'], ['S1'], 'k1*X0*ka', local={'ka': 2.0})
        sbml.reaction('R2', ['S1'], ['X2'], 'ka*S1', local={'ka': 1.0})
        mod = sbml.load(tmp_path)
        assert (mod.R1_ka, mod.R2_ka) == (2.0, 1.0)
        s, _ = steady_state(mod)
        assert s['S1'] == pytest.approx(2.0)

    def test_stoichiometry_and_reversibility(self, sbml, tmp_path):
        sbml.reaction('R1', ['X0'], ['S1'], 'k1*X0', reversible=False)
        r2 = sbml.reaction('R2', ['S1'], ['X2'], 'k2*S1')
        r2.getReactant(0).setStoichiometry(2)
        mod = sbml.load(tmp_path)
        assert mod.__nDict__['R1']['Type'] == 'Irrev'
        assert mod.__nDict__['R2']['Type'] == 'Rever'
        assert mod.__nDict__['R2']['Reagents'] == {'self.S1': -2.0, 'self.X2': 1.0}
        s, _ = steady_state(mod)
        assert s['S1'] == pytest.approx(0.5)

    def test_amounts(self, tmp_path):
        sbml = SBMLBuilder(amounts=True)
        sbml.model.getParameter('k2').setValue(0.5)
        mod = sbml.load(tmp_path)
        assert not mod.__KeyWords__['Species_In_Conc']
        # Output_In_Conc is True: amount 2 in a compartment of size 2
        assert mod.__KeyWords__['Output_In_Conc']
        s, _ = steady_state(mod)
        assert s['S1'] == pytest.approx(1.0)

    def test_units(self, sbml, tmp_path):
        ud = sbml.model.createUnitDefinition()
        ud.setId('substance')
        u = ud.createUnit()
        u.setKind(libsbml.UNIT_KIND_MOLE)
        u.setScale(-3)
        u.setExponent(1)
        u.setMultiplier(1)
        mod = sbml.load(tmp_path)
        assert mod.__uDict__['substance'] == {
            'kind': 'mole',
            'multiplier': 1.0,
            'scale': -3,
            'exponent': 1,
        }

    def test_reserved_name(self, sbml, tmp_path, capsys):
        sbml.parameter('lambda', 2.0)
        sbml.default_reactions(r1='k1*X0*lambda')
        mod = sbml.load(tmp_path)
        assert (
            'lambda is a reserved symbol, replacing with Lambda'
            in capsys.readouterr().out
        )
        assert mod.Lambda == 2.0
        s, _ = steady_state(mod)
        assert s['S1'] == pytest.approx(2.0)

    @pytest.mark.cvode
    def test_assignment_rules(self, sbml, tmp_path):
        """A piecewise rule (S1 = 2 is the only steady state) and a species rule."""
        sbml.parameter('thr', 1.0)
        sbml.parameter('pw', 1.0, constant=False)
        sbml.assignment_rule('pw', 'piecewise(2, S1 > thr, 3)')
        sbml.species('S2', 0.0)
        sbml.assignment_rule('S2', '2*S1')
        sbml.default_reactions(r1='k1*X0*pw')
        mod = sbml.load(tmp_path)
        s, _ = steady_state(mod)
        assert s['S1'] == pytest.approx(2.0)
        assert mod.pw == pytest.approx(2.0)
        assert mod.S2 == pytest.approx(4.0)

    @pytest.mark.cvode
    def test_rate_rules(self, sbml, tmp_path):
        sbml.parameter('p', 1.0, constant=False)
        sbml.rate_rule('p', '-0.5*p')
        sbml.model.getSpecies('X0').setConstant(False)
        sbml.rate_rule('X0', '-0.1*X0')
        mod = sbml.load(tmp_path)
        mod.sim_end = 5
        mod.sim_points = 6
        mod.Simulate()
        t = mod.data_sim.getTime()
        assert_allclose(mod.data_sim.getSimData('p')[:, 1], np.exp(-0.5 * t), rtol=1e-5)
        assert_allclose(
            mod.data_sim.getSimData('X0')[:, 1], np.exp(-0.1 * t), rtol=1e-5
        )

    @pytest.mark.cvode
    def test_event(self, sbml, tmp_path):
        """Trigger on time, delay, priority and persistent=False."""
        ev = sbml.model.createEvent()
        ev.setId('ev')
        ev.setUseValuesFromTriggerTime(True)
        trigger = ev.createTrigger()
        trigger.setMath(libsbml.parseL3Formula('time >= 2'))
        trigger.setPersistent(False)
        trigger.setInitialValue(True)
        ev.createDelay().setMath(libsbml.parseL3Formula('1.5'))
        ev.createPriority().setMath(libsbml.parseL3Formula('3'))
        assignment = ev.createEventAssignment()
        assignment.setVariable('k1')
        assignment.setMath(libsbml.parseL3Formula('2*k1'))
        sbml.model.getParameter('k1').setConstant(False)
        mod = sbml.load(tmp_path)
        (event,) = mod.__events__
        assert (event.name, event.delay, event.priority, event.persistent) == (
            'ev',
            1.5,
            3,
            False,
        )
        mod.sim_end = 5
        mod.sim_points = 11
        mod.Simulate()
        assert mod.k1 == 2.0

    @pytest.mark.parametrize('attribute', ['initial_value', 'use_values'])
    def test_event_unsupported(self, sbml, tmp_path, attribute):
        ev = sbml.model.createEvent()
        ev.setId('ev')
        ev.setUseValuesFromTriggerTime(attribute != 'use_values')
        trigger = ev.createTrigger()
        trigger.setMath(libsbml.parseL3Formula('time >= 2'))
        trigger.setPersistent(True)
        trigger.setInitialValue(attribute != 'initial_value')
        assignment = ev.createEventAssignment()
        assignment.setVariable('k1')
        assignment.setMath(libsbml.parseL3Formula('2'))
        sbml.model.getParameter('k1').setConstant(False)
        with pytest.raises(NotImplementedError, match='not implemented'):
            sbml.load(tmp_path)

    def test_no_kinetic_law(self, sbml, tmp_path, capsys):
        """SBML leaves the rate undefined; PySCeS uses a zero parameter J."""
        sbml.default_reactions(r1=None)
        mod = sbml.load(tmp_path)
        assert 'WARNING: No rate equation for reaction R1' in capsys.readouterr().out
        s, j = steady_state(mod)
        assert s['S1'] == pytest.approx(0.0, abs=1e-12)
        assert j['R1'] == 0.0

    @pytest.mark.parametrize('element', ['algebraic_rule', 'constraint'])
    def test_unsupported_elements(self, sbml, tmp_path, capsys, element):
        """Reported on screen and in a log file; the model loads without them."""
        if element == 'algebraic_rule':
            sbml.parameter('q', 1.0, constant=False)
            sbml.model.createAlgebraicRule().setMath(libsbml.parseL3Formula('q - 2*k1'))
            message = 'FATAL: PySCeS only supports rate and assignment rules.'
        else:
            sbml.model.createConstraint().setMath(libsbml.parseL3Formula('S1 < 10'))
            message = 'FATAL: PySCeS does not support Constraints.'
        mod = sbml.load(tmp_path)
        assert message in capsys.readouterr().out
        # the log file is written to the working directory (tmp_path)
        assert message in (tmp_path / 'hand.xml-sbml_conversion_errors.txt').read_text()
        s, _ = steady_state(mod)
        assert s['S1'] == pytest.approx(1.0)

    @pytest.mark.xfail(strict=True, reason='bug 9: initialAssignment dropped')
    def test_initial_assignment(self, sbml, tmp_path, capsys):
        sbml.parameter('k3', 0.0)
        ia = sbml.model.createInitialAssignment()
        ia.setSymbol('k3')
        ia.setMath(libsbml.parseL3Formula('2*k2'))
        sbml.default_reactions(r1='k1*X0*k3')
        mod = sbml.load(tmp_path)
        assert 'FATAL' not in capsys.readouterr().out
        assert mod.k3 == 2.0
        s, _ = steady_state(mod)
        assert s['S1'] == pytest.approx(2.0)

    @pytest.mark.xfail(strict=True, reason='bug 10: piecewise in a kinetic law')
    def test_piecewise_kinetic_law(self, sbml, tmp_path):
        sbml.parameter('thr', 1.0)
        sbml.default_reactions(r1='k1*X0*piecewise(2, S1 > thr, 3)')
        s, _ = steady_state(sbml.load(tmp_path))
        assert s['S1'] == pytest.approx(2.0)

    @pytest.mark.xfail(strict=True, reason='bug 13: no value -> 0.0')
    def test_parameter_without_value(self, sbml, tmp_path, capsys):
        sbml.parameter('kx')
        sbml.default_reactions(r2='k2*S1*kx')
        mod = sbml.load(tmp_path)
        assert 'NaN detected' not in capsys.readouterr().out
        assert mod.kx is None

    @pytest.mark.xfail(strict=True, reason='bug 14: rescaled size in the PSC')
    def test_tiny_compartment(self, tmp_path):
        mod = SBMLBuilder(size=1e-9).load(tmp_path)
        assert 'Compartment: cell, 1e-09, 3' in (tmp_path / 'hand.xml.psc').read_text()
        s, _ = steady_state(mod)
        assert s['S1'] == pytest.approx(1.0)

    def test_time_in_kinetic_law(self, sbml, tmp_path):
        # dS1/dt = (t - S1)/2, S1(0) = 0.5
        sbml.default_reactions(r1='k1*X0*time')
        mod = sbml.load(tmp_path)
        mod.sim_end = 4
        mod.sim_points = 9
        mod.Simulate()
        t = mod.data_sim.getTime()
        assert_allclose(
            mod.data_sim.getSimData('S1')[:, 1], t - 2 + 2.5 * np.exp(-t / 2), rtol=1e-5
        )

    @pytest.mark.xfail(strict=True, reason='bug 15: _TIME_ taken for a parameter')
    def test_time_is_not_a_parameter(self, sbml, tmp_path, capsys):
        sbml.default_reactions(r1='k1*X0*time')
        mod = sbml.load(tmp_path)
        assert '_TIME_' not in capsys.readouterr().out
        assert '_TIME_' not in mod.parameters

    @pytest.mark.xfail(strict=True, reason='bug 16: mixed amounts/concentrations')
    def test_mixed_amounts_and_concentrations(self, sbml, tmp_path):
        sbml.model.removeSpecies('S1')
        sbml.species('S1', 1.0, amount=True)
        with pytest.raises((ValueError, NotImplementedError, RuntimeError), match='S1'):
            sbml.load(tmp_path)
