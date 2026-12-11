"""
Parallel parameter scans with ``pysces.ParScanner`` (``PyscesParScan.py``),
with the ``multiproc`` engine (a ``multiprocess`` pool in a subprocess running
``_multicorescan.py``) and the ``ipcluster`` engine (an ipyparallel cluster).

The model and its exact steady state are those of ``test_scan.py`` (SAT:
steady state only for k1 < V). Results are compared with the exact solution,
so they also agree with the serial ``Scanner``.

Cost: a multiproc ``Run`` takes about 1.5 s (subprocess start), so the
multiproc results are computed once per module where possible. These tests
are at level 2 (``model``). The ipcluster tests start one 2-engine cluster
for the module (about 7 s), with ``IPYTHONDIR`` in a temporary directory so
that ``~/.ipython`` is not touched; they are marked ``slow`` and not
``model``, so they run at level 4 only.

Known bugs (strict xfails until fixed), user decisions 2026-12-05. 1-3 are
the ``Scanner`` bugs of ``test_scan.py``, which ``ParScanner`` shares:

1. In elasticity/mca/stability mode a point without a steady state makes the
   scan fail (multiproc: see 5; ipcluster: ``RemoteError``/``CompositeError``).
   It should be recorded and give NaN rows.
2. ``invalid_state_list_idx`` is 1-based; it should hold 0-based row indices.
3. A second ``Run()`` raises ``AttributeError``; it should raise a clear error
   that points to ``RunAgain``.
4. ``nan_on_bad_state`` is ignored (commented out in ``Prepare``): rows for
   points without a steady state hold solver output instead of NaN.
5. When the multiproc worker fails, ``Run`` raises ``TypeError: 'PysMod'
   object is not subscriptable``: the subprocess return code is not checked
   and the parent reads its own input pickle back as results. It should raise
   a clear error that includes the worker's exception.
"""

import contextlib
import os

import numpy as np
import pytest
from numpy.testing import assert_allclose

import pysces
import pysces.PyscesModel as _PyscesModel

from .test_scan import (
    BAD_GRID,
    BAD_POINTS,
    BAD_ROWS,
    ec_ss,
    lambda_ss,
    load_sat,
    quiet,
    s1_ss,
    sat_state,
)

pytestmark = pytest.mark.parscan

multiproc = pytest.mark.model


@contextlib.contextmanager
def isolated(tmp):
    """Like conftest's isolate_pysces_dirs, for module-scoped fixtures.

    Returns the working directory (``tmp/cwd``), where ParScanner writes its
    temporary pickle file.
    """
    psc, cwd = tmp / 'psc', tmp / 'cwd'
    psc.mkdir()
    cwd.mkdir()
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(pysces, 'model_dir', str(psc))
        mp.setattr(pysces, 'output_dir', str(psc))
        mp.setattr(_PyscesModel, 'MODEL_DIR', str(psc))
        mp.setattr(_PyscesModel, 'OUTPUT_DIR', str(psc))
        mp.chdir(cwd)
        yield cwd


def par_scanner(engine='multiproc', mod=None, grid=None, outputs=(), spr=4):
    """A ParScanner on SAT over ``grid`` (default: k1 0.5-1.5, all valid)."""
    scn = quiet(pysces.ParScanner, mod or load_sat(), engine=engine)[0]
    scn.scans_per_run = spr
    for name, (start, end, points) in (grid or {'k1': (0.5, 1.5, 3)}).items():
        scn.addScanParameter(name, start, end, points)
    if outputs:
        quiet(scn.addUserOutput, *outputs)
    return scn


def run(scn, method='Run'):
    return quiet(getattr(scn, method))[1]


def check_good_rows(scn, outputs=('J_R1', 'S1_ss')):
    """Rows with a steady state equal the exact solution."""
    exact_out = {'J_R1': lambda k1, V: k1, 'S1_ss': s1_ss}
    bad = np.zeros(len(scn.ScanSpace), dtype=bool)
    if scn.invalid_state_list:
        bad[BAD_ROWS] = True
    good = scn.ScanSpace[~bad]
    assert_allclose(
        scn.SteadyStateResults[~bad], [sat_state(*p) for p in good], rtol=1e-8
    )
    assert_allclose(
        scn.UserOutputResults[~bad],
        [[exact_out[o](*p) for o in outputs] for p in good],
        rtol=1e-8,
    )


EXPECTED_GRID = [
    (k1, V) for V in (1.75, 2.75, 3.75) for k1 in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0)
]

ANALYSIS_OUTPUTS = {
    'ecR2_S1': ec_ss,
    'ccS1_R1': lambda k1: 1.0 / ec_ss(k1),
    'ccJR1_R1': lambda k1: 1.0,
    'lambda1': lambda_ss,
}


# ---------------------------------------------------------------------------
# Setup only (no parallel run)
# ---------------------------------------------------------------------------


@multiproc
class TestPrepare:
    @pytest.mark.parametrize('spr, sizes', [(4, [4, 4, 4, 4, 2]), (6, [6, 6, 6])])
    def test_partitions(self, spr, sizes):
        scn = par_scanner(grid=BAD_GRID, spr=spr)
        run(scn, 'Prepare')
        assert scn.Tsteps == 18
        assert_allclose(scn.ScanSpace, EXPECTED_GRID)
        assert [len(p) for p in scn.ScanPartition] == sizes
        assert_allclose(np.vstack(scn.ScanPartition), scn.ScanSpace)
        assert_allclose(np.hstack(scn.SeqPartition), np.arange(1, 19))

    def test_invalid_engine(self):
        with pytest.raises(UserWarning, match='foo is not a valid parallel engine'):
            quiet(pysces.ParScanner, load_sat(), engine='foo')

    @pytest.mark.parametrize('mode', ['bogus', 'null'])
    def test_invalid_mode(self, mode):
        scn = par_scanner()
        scn._MODE_ = mode
        with pytest.raises(AssertionError, match='is not a valid analysis mode'):
            run(scn)

    def test_scatter_needs_ipcluster(self):
        scn = par_scanner()
        out = run(scn, 'RunScatter')
        assert 'RunScatter() only supported with ipcluster' in out
        assert len(scn.ScanSpace) == 0

    def test_ipcluster_without_cluster(self, tmp_path, monkeypatch):
        monkeypatch.setenv('IPYTHONDIR', str(tmp_path / 'ipython'))
        with pytest.raises(OSError, match='Requires a running IPython cluster'):
            quiet(pysces.ParScanner, load_sat(), engine='ipcluster')


# ---------------------------------------------------------------------------
# multiproc engine
# ---------------------------------------------------------------------------


@pytest.fixture(scope='module')
def grid_scan(tmp_path_factory):
    """One multiproc state scan over a grid with points without a steady state.

    Returns (scanner, files left in the working directory).
    """
    with isolated(tmp_path_factory.mktemp('grid_scan')) as cwd:
        scn = par_scanner(grid=BAD_GRID, outputs=('J_R1', 'S1_ss'))
        run(scn)
        return scn, os.listdir(cwd)


@multiproc
class TestMultiproc:
    def test_scan_space(self, grid_scan):
        scn, _ = grid_scan
        assert_allclose(scn.ScanSpace, EXPECTED_GRID)
        assert scn.SteadyStateResults.shape == (18, 3)
        assert scn.UserOutputResults.shape == (18, 2)

    def test_results(self, grid_scan):
        check_good_rows(grid_scan[0])

    def test_invalid_states_recorded(self, grid_scan):
        scn, _ = grid_scan
        assert_allclose(scn.invalid_state_list, BAD_POINTS)
        assert len(scn.invalid_state_list_idx) == len(BAD_POINTS)

    @pytest.mark.xfail(strict=True, reason='invalid_state_list_idx is 1-based')
    def test_idx_are_row_indices(self, grid_scan):
        assert grid_scan[0].invalid_state_list_idx == BAD_ROWS

    @pytest.mark.xfail(strict=True, reason='nan_on_bad_state is ignored')
    def test_bad_rows_nan(self, grid_scan):
        scn, _ = grid_scan
        assert np.all(np.isnan(scn.SteadyStateResults[BAD_ROWS]))
        assert np.all(np.isnan(scn.UserOutputResults[BAD_ROWS]))

    def test_parameters_restored(self, grid_scan):
        mod = grid_scan[0].mod
        assert (mod.k1, mod.V) == (1.0, 2.0)

    def test_pickle_file_removed(self, grid_scan):
        assert grid_scan[1] == []

    def test_result_matrix(self, grid_scan):
        arr, lbls = grid_scan[0].getResultMatrix(stst=True, lbls=True)
        assert lbls == ['k1', 'V', 'S1', 'R1', 'R2', 'J_R1', 'S1_ss']
        assert arr.shape == (18, 7)

    def test_analysis_outputs(self):
        outputs = tuple(ANALYSIS_OUTPUTS)
        scn = par_scanner(outputs=outputs)
        assert scn._MODE_ == 'stability'
        run(scn)
        k1 = np.linspace(0.5, 1.5, 3)
        for i, name in enumerate(outputs):
            assert_allclose(
                scn.UserOutputResults[:, i],
                [ANALYSIS_OUTPUTS[name](k) for k in k1],
                rtol=1e-6,
                err_msg=name,
            )

    def test_run_again(self):
        scn = par_scanner(outputs=('J_R1',))
        run(scn)
        quiet(scn.addUserOutput, 'S1_ss')
        run(scn, 'RunAgain')
        assert scn.ScanSpace.shape == (3, 1)
        assert scn.SteadyStateResults.shape == (3, 3)
        assert_allclose(
            scn.UserOutputResults[:, 0], [s1_ss(k) for k in (0.5, 1.0, 1.5)]
        )

    @pytest.mark.xfail(strict=True, reason='second Run() raises AttributeError')
    def test_second_run_points_to_run_again(self):
        scn = par_scanner()
        run(scn)
        with pytest.raises(Exception, match='RunAgain'):
            run(scn)

    @pytest.mark.xfail(
        raises=TypeError,
        strict=True,
        reason='an invalid steady state makes the worker fail',
    )
    def test_analysis_mode_bad_states(self):
        scn = par_scanner(grid=BAD_GRID, outputs=('ccJR1_R1',))
        run(scn)
        assert_allclose(scn.invalid_state_list, BAD_POINTS)
        assert np.all(np.isnan(scn.UserOutputResults[BAD_ROWS]))

    @pytest.mark.xfail(
        strict=True, reason="worker failure gives 'PysMod' not subscriptable"
    )
    def test_worker_failure_error(self):
        scn = par_scanner(grid=BAD_GRID, outputs=('ccJR1_R1',))
        # the worker's exception (AssertionError from doMca) is reported
        with pytest.raises(Exception, match='AssertionError'):
            run(scn)


# ---------------------------------------------------------------------------
# ipcluster engine
# ---------------------------------------------------------------------------


@pytest.fixture(scope='module')
def ipcluster(tmp_path_factory):
    """A 2-engine ipyparallel cluster for the module, in a temporary IPYTHONDIR.

    ``cluster_id=''`` gives the default connection file that ParScanner's
    ``Client()`` looks for. IPYTHONDIR stays set while the tests use it.
    """
    import ipyparallel as ipp

    with pytest.MonkeyPatch.context() as mp:
        mp.setenv('IPYTHONDIR', str(tmp_path_factory.mktemp('ipython')))
        cluster = ipp.Cluster(n=2, cluster_id='')
        quiet(cluster.start_cluster_sync)
        try:
            client = cluster.connect_client_sync()
            client.wait_for_engines(2, timeout=120)
            client.close()
            yield cluster
        finally:
            quiet(cluster.stop_cluster_sync)


@pytest.mark.slow
@pytest.mark.usefixtures('ipcluster')
class TestIPCluster:
    @pytest.mark.parametrize('method', ['Run', 'RunScatter'])
    def test_grid(self, method):
        scn = par_scanner('ipcluster', grid=BAD_GRID, outputs=('J_R1', 'S1_ss'))
        run(scn, method)
        assert_allclose(scn.ScanSpace, EXPECTED_GRID)
        assert scn.SteadyStateResults.shape == (18, 3)
        check_good_rows(scn)
        assert_allclose(scn.invalid_state_list, BAD_POINTS)
        assert (scn.mod.k1, scn.mod.V) == (1.0, 2.0)

    @pytest.mark.parametrize('method', ['Run', 'RunScatter'])
    def test_analysis_outputs(self, method):
        outputs = tuple(ANALYSIS_OUTPUTS)
        scn = par_scanner('ipcluster', outputs=outputs)
        run(scn, method)
        k1 = np.linspace(0.5, 1.5, 3)
        for i, name in enumerate(outputs):
            assert_allclose(
                scn.UserOutputResults[:, i],
                [ANALYSIS_OUTPUTS[name](k) for k in k1],
                rtol=1e-6,
                err_msg=name,
            )

    def test_progress_messages(self):
        scn = par_scanner('ipcluster')
        out = run(scn)
        assert 'Submitted tasks: 1' in out
        assert 'PARSCANNER: 3 states analysed' in out

    @pytest.mark.xfail(strict=True, reason='invalid_state_list_idx is 1-based')
    @pytest.mark.parametrize('method', ['Run', 'RunScatter'])
    def test_idx_are_row_indices(self, method):
        scn = par_scanner('ipcluster', grid=BAD_GRID, outputs=('J_R1',))
        run(scn, method)
        assert list(scn.invalid_state_list_idx) == BAD_ROWS

    @pytest.mark.xfail(strict=True, reason='nan_on_bad_state is ignored')
    @pytest.mark.parametrize('method', ['Run', 'RunScatter'])
    def test_bad_rows_nan(self, method):
        scn = par_scanner('ipcluster', grid=BAD_GRID, outputs=('J_R1',))
        run(scn, method)
        assert np.all(np.isnan(scn.SteadyStateResults[BAD_ROWS]))

    @pytest.mark.xfail(
        strict=True, reason='an invalid steady state makes the engines fail'
    )
    @pytest.mark.parametrize('method', ['Run', 'RunScatter'])
    @pytest.mark.parametrize('output', ['ecR2_S1', 'ccJR1_R1', 'lambda1'])
    def test_analysis_mode_bad_states(self, method, output):
        scn = par_scanner('ipcluster', grid=BAD_GRID, outputs=(output,))
        run(scn, method)
        assert_allclose(scn.invalid_state_list, BAD_POINTS)
        assert np.all(np.isnan(scn.UserOutputResults[BAD_ROWS]))
