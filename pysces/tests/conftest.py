"""
Shared pytest configuration for the PySCeS test suite.

Markers (registered in pyproject.toml, and again below so that they are also
known when the suite runs from an installed wheel via ``pysces.test()``):

- ``basic``    low-level numerical algorithms (old test level 1)
- ``model``    model-based tests: State, MCA, scans, ... (old level 2)
- ``external`` Fortran extensions NLEQ2/PITCON (old level 3)
- ``sbml``     needs python-libsbml (skipped automatically if missing)
- ``cvode``    needs assimulo (skipped automatically if missing)
- ``parscan``  needs ipyparallel and multiprocess for ``ParScanner`` (skipped
  automatically if missing, or on Python 3.15 with dill <= 0.4.1)
- ``slow``     long-running tests

Timeout: with pytest-timeout installed, every test gets a default limit of
``TEST_TIMEOUT`` seconds, so a hung test (e.g. a parallel scan subprocess
or ipcluster that never returns) fails with a traceback instead of blocking
the run. An explicit ``--timeout`` (or a ``timeout`` ini option) overrides it.

Isolation: every test runs with ``pysces`` model/output directories pointed at
temporary directories, so tests do not read or write the user's ``~/Pysces``.
(Note: ``import pysces`` itself still regenerates ``~/Pysces/infix_tabmodule.py``
at import time, before any fixture can run.)
"""

import os
import shutil
import textwrap
import importlib.util

import pytest

import pysces
import pysces.PyscesInterfaces as _PyscesInterfaces
import pysces.PyscesModel as _PyscesModel

MARKERS = {
    'basic': 'low-level numerical algorithm tests (level 1)',
    'model': 'model-based tests: steady state, MCA, scans (level 2)',
    'external': 'tests needing the Fortran NLEQ2/PITCON extensions (level 3)',
    'sbml': 'tests needing python-libsbml (skipped if not installed)',
    'cvode': 'tests needing assimulo/CVODE (skipped if not installed)',
    'parscan': 'tests needing ipyparallel and multiprocess (skipped if not installed)',
    'slow': 'long-running tests',
}

# marker -> (importable modules, reason) for automatic skipping
_OPTIONAL_MODULES = {
    'sbml': (('libsbml',), 'python-libsbml is not installed'),
    'cvode': (('assimulo',), 'assimulo is not installed'),
    'parscan': (
        ('ipyparallel', 'multiprocess'),
        'ipyparallel and/or multiprocess are not installed',
    ),
}


def _dill_too_old():
    """Reason to skip the parscan tests if dill can't pickle the model, else None.

    ParScanner pickles the model with dill. dill <= 0.4.1 reads
    ``code.co_lnotab``, which Python 3.15 removed (fixed in dill's main
    branch, not yet released as of 2026-12). The tests run again on their own
    once a newer dill is installed.
    """
    import sys
    from importlib.metadata import PackageNotFoundError, version

    if sys.version_info < (3, 15):
        return None
    try:
        dill_version = version('dill')
    except PackageNotFoundError:
        return None  # then multiprocess is missing too, and the tests skip anyway
    release = tuple(int(p) for p in dill_version.split('.')[:3] if p.isdigit())
    if release <= (0, 4, 1):
        return f'dill {dill_version} does not support Python 3.15 (co_lnotab removed)'
    return None


# default per-test limit (seconds) when pytest-timeout is installed; generous,
# to allow for slow CI runners (it includes fixture setup, e.g. a cluster start)
TEST_TIMEOUT = 300

TEST_MODEL_SRC = os.path.join(os.path.dirname(pysces.__file__), 'pscmodels')


def pytest_configure(config):
    for name, desc in MARKERS.items():
        config.addinivalue_line('markers', f'{name}: {desc}')


def pytest_collection_modifyitems(config, items):
    """Set the default timeout; skip tests whose optional dependency is missing."""
    if config.pluginmanager.hasplugin('timeout') and not (
        config.getoption('timeout', None) or config.getini('timeout')
    ):
        for item in items:
            item.add_marker(pytest.mark.timeout(TEST_TIMEOUT))
    missing = {
        marker: reason
        for marker, (modules, reason) in _OPTIONAL_MODULES.items()
        if any(importlib.util.find_spec(m) is None for m in modules)
    }
    if 'parscan' not in missing and (reason := _dill_too_old()):
        missing['parscan'] = reason
    if not missing:
        return
    for item in items:
        for marker, reason in missing.items():
            if marker in item.keywords:
                item.add_marker(pytest.mark.skip(reason=reason))


# ---------------------------------------------------------------------------
# Directory isolation
# ---------------------------------------------------------------------------


@pytest.fixture(scope='session')
def model_dir(tmp_path_factory):
    """Session-wide temporary copy of the ``pysces_test_*`` models.

    Replaces the old ``CopyTestModels()``, which copied into ``~/Pysces/psc``.
    """
    dest = tmp_path_factory.mktemp('psc')
    for fname in os.listdir(TEST_MODEL_SRC):
        if fname.startswith('pysces_test_') and fname.endswith(('.psc', '.xml')):
            shutil.copy(os.path.join(TEST_MODEL_SRC, fname), dest / fname)
    return str(dest)


@pytest.fixture(autouse=True)
def isolate_pysces_dirs(tmp_path, monkeypatch, model_dir):
    """Point PySCeS' model and output directories at temporary locations.

    ``PyscesModel`` binds ``MODEL_DIR``/``OUTPUT_DIR`` at import time (they are
    used e.g. by ``LoadFromString`` and for serialisation), so patch those as
    well as the package-level attributes (and ``PyscesInterfaces.model_dir``,
    the default PSC directory of ``convertSBML2PSC``). The working directory
    is moved to a per-test temporary directory so stray output files land
    there too. Loading a model changes the working directory to
    ``PyscesModel.CWD`` (the working directory at import; a known bug, see
    ``test_model_load.py``), so that is patched to the same directory.
    """
    out_dir = tmp_path / 'output'
    out_dir.mkdir()
    monkeypatch.setattr(pysces, 'model_dir', model_dir)
    monkeypatch.setattr(pysces, 'output_dir', str(out_dir))
    monkeypatch.setattr(_PyscesModel, 'MODEL_DIR', model_dir)
    monkeypatch.setattr(_PyscesModel, 'OUTPUT_DIR', str(out_dir))
    monkeypatch.setattr(_PyscesModel, 'CWD', str(tmp_path))
    monkeypatch.setattr(_PyscesInterfaces, 'model_dir', model_dir)
    monkeypatch.chdir(tmp_path)
    return out_dir


# ---------------------------------------------------------------------------
# Model fixtures (function-scoped: models are mutable)
# ---------------------------------------------------------------------------


def _load(name, model_dir):
    return pysces.model(name, dir=model_dir)


@pytest.fixture
def linear1(model_dir):
    return _load('pysces_test_linear1.psc', model_dir)


@pytest.fixture
def branch1(model_dir):
    return _load('pysces_test_branch1.psc', model_dir)


@pytest.fixture
def moiety1(model_dir):
    return _load('pysces_test_moiety1.psc', model_dir)


@pytest.fixture
def string_model():
    """Factory that builds a model from an inline PSC string.

    Usage::

        def test_x(string_model):
            mod = string_model('''
                FIX: X0
                R1:
                    X0 = S1
                    k1*X0
                ...
            ''')

    Note that ``FIX:`` must come before the reactions in PSC syntax.
    """

    def _make(fstring, name='string_model'):
        return pysces.model(name, loader='string', fString=textwrap.dedent(fstring))

    return _make


# ---------------------------------------------------------------------------
# Fortran extension guards
# ---------------------------------------------------------------------------


@pytest.fixture
def require_nleq2():
    if not pysces.nleq2_switch:
        pytest.skip('NLEQ2 Fortran extension not available')


@pytest.fixture
def require_pitcon():
    if not pysces.pitcon_switch:
        pytest.skip('PITCON Fortran extension not available')
