"""
Parameter scans with ``pysces.Scanner`` (``PyscesScan.py``) and continuation
with ``pysces.PITCONScanUtils``.

Most tests use SAT, a model with an exact steady state: constant supply k1
into S1, saturable removal with capacity V. A steady state exists only for
k1 < V:

- S1 = K*k1/(V - k1), J_R1 = J_R2 = k1
- ecR2_S1 = K/(K + S1), ccS1_R1 = -ccS1_R2 = 1/ecR2_S1, ccJR1_R1 = 1
- the only eigenvalue is -V*K/(K + S1)**2

Scanner behaviour (tested as such):

- The parameter added first varies fastest; a ``follower`` moves together with
  the parameter added before it and takes over its number of points.
- ``addUserOutput`` replaces the output list and raises the analysis mode to
  the highest one its outputs need (ec* -> elasticity, cc* -> mca,
  lambda* -> stability); ``_MODE_ = 'null'`` is never raised.
- Scanned parameters are restored after ``Run``.
- With ``nan_on_bad_state`` (default True) points without a steady state are
  recorded in ``invalid_state_list`` and their result rows are NaN.
- ``getResultMatrix`` returns a DataFrame when the model's custom datatype is
  pandas, unless ``lbls=True``.

Known bugs (strict xfails until fixed), user decisions 2026-12-05:

1. ``Run`` sets ``__settings__['mode_state_nan_on_fail'] = True`` and never
   restores it (it resets an unused attribute ``mod.mode_state_nan_on_fail``
   instead, PyscesScan.py:301).
2. ``addUserOutput`` prints a debug line ``MaxMode <n>``.
3. In elasticity/mca/stability mode a point without a steady state aborts the
   whole scan with ``AssertionError`` (from doElas/doMca/doEigenMca). It should
   be recorded and give NaN rows, as in state mode.
4. ``invalid_state_list_idx`` is 1-based; it should hold 0-based row indices,
   like ``Scan1``'s ``__scan_errors_idx__``.
5. A second ``Run()`` (instead of ``RunAgain()``) raises ``AttributeError``
   (``ScanSpace`` is already an array); it should raise a clear error that
   points to ``RunAgain``.
6. ``getResultMatrix()`` without stored user output (no ``addUserOutput``, or
   ``_MODE_ = 'null'``, which stores none) raises numpy's hstack
   ``ValueError``; it should raise a clear error about the missing user output.
7. ``PITCONScanUtils.analyseData`` prints the exception for a user output
   attribute that does not exist (e.g. ``ccS1_R1`` with ``'elas'``), skips it
   and carries on, so ``res_user`` rows become shorter and misaligned with
   ``user_output``. It should stop with a clear error naming the attribute.
"""

import contextlib
import io
import itertools
import textwrap

import numpy as np
import pytest
from numpy.testing import assert_allclose

import pysces
import pysces.PyscesModel as _PyscesModel

pytestmark = pytest.mark.model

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


def ec_ss(k1, V=2.0, K=1.0):
    return K / (K + s1_ss(k1, V, K))


def lambda_ss(k1, V=2.0, K=1.0):
    return -V * K / (K + s1_ss(k1, V, K)) ** 2


def sat_state(k1, V=2.0, K=1.0):
    """Exact [S1, J_R1, J_R2] (the Scanner's steady-state columns)."""
    return np.array([s1_ss(k1, V, K), k1, k1])


def quiet(func, *args, **kwargs):
    """Call func, return (result, printed output)."""
    with contextlib.redirect_stdout(io.StringIO()) as out:
        res = func(*args, **kwargs)
    return res, out.getvalue()


def load_sat():
    return quiet(pysces.model, 'sat', loader='string', fString=textwrap.dedent(SAT))[0]


@pytest.fixture
def sat():
    return load_sat()


@pytest.fixture
def scanner(sat):
    scn = pysces.Scanner(sat)
    scn.quietRun = True
    return scn


def run(scn, method='Run'):
    """Run a scan quietly, return the printed output."""
    return quiet(getattr(scn, method))[1]


# ---------------------------------------------------------------------------
# Scan grid
# ---------------------------------------------------------------------------


class TestScanGrid:
    def test_linear_range(self, scanner):
        scanner.addScanParameter('k1', 0.5, 1.5, 5)
        run(scanner)
        k1 = np.linspace(0.5, 1.5, 5)
        assert scanner.ScanSpace.shape == (5, 1)
        assert_allclose(scanner.ScanSpace[:, 0], k1)
        assert scanner.SteadyStateResults.shape == (5, 3)
        assert_allclose(
            scanner.SteadyStateResults, [sat_state(k) for k in k1], rtol=1e-8
        )
        assert scanner.invalid_state_list == []

    def test_log_range(self, scanner):
        scanner.addScanParameter('k1', 0.01, 1.0, 3, log=True)
        run(scanner)
        assert_allclose(scanner.ScanSpace[:, 0], [0.01, 0.1, 1.0])
        assert_allclose(
            scanner.SteadyStateResults,
            [sat_state(k) for k in (0.01, 0.1, 1.0)],
            rtol=1e-8,
        )

    def test_first_parameter_varies_fastest(self, scanner):
        scanner.addScanParameter('k1', 0.5, 1.5, 3)
        scanner.addScanParameter('V', 2.0, 4.0, 2)
        scanner.addScanParameter('K', 1.0, 2.0, 2)
        run(scanner)
        # itertools.product varies its last argument fastest
        expected = [
            (k1, V, K)
            for K, V, k1 in itertools.product([1.0, 2.0], [2.0, 4.0], [0.5, 1.0, 1.5])
        ]
        assert_allclose(scanner.ScanSpace, expected)
        assert_allclose(
            scanner.SteadyStateResults,
            [sat_state(*p) for p in expected],
            rtol=1e-8,
        )

    def test_follower(self, scanner):
        scanner.addScanParameter('V', 2.0, 4.0, 3)
        out = quiet(scanner.addScanParameter, 'K', 1.0, 3.0, 5, follower=True)[1]
        assert 'Follower parameter needs to iterate over same number' in out
        assert scanner.GenDict['K'][2] == 3  # points taken over from V
        scanner.addScanParameter('k1', 0.5, 1.0, 2)
        run(scanner)
        expected = [
            (V, K, k1)
            for k1, (V, K) in itertools.product(
                [0.5, 1.0], [(2.0, 1.0), (3.0, 2.0), (4.0, 3.0)]
            )
        ]
        assert_allclose(scanner.ScanSpace, expected)
        assert_allclose(
            scanner.SteadyStateResults,
            [sat_state(k1, V, K) for V, K, k1 in expected],
            rtol=1e-8,
        )

    def test_first_parameter_cannot_follow(self, scanner, capsys):
        scanner.addScanParameter('k1', 0.5, 1.0, 3, follower=True)
        assert 'Inner range cannot be a follower' in capsys.readouterr().out
        assert scanner.GenDict['k1'][4] is False

    def test_parameters_restored(self, scanner, sat):
        scanner.addScanParameter('k1', 0.5, 1.5, 3)
        scanner.addScanParameter('V', 3.0, 4.0, 2)
        run(scanner)
        assert (sat.k1, sat.V) == (1.0, 2.0)

    @pytest.mark.parametrize(
        'name, par', [('linear1', 'k1'), ('branch1', 'Vf0'), ('moiety1', 'k1')]
    )
    def test_matches_state(self, request, name, par):
        """Each scan row equals a direct State() at that parameter value."""
        mod = request.getfixturevalue(name)
        default = getattr(mod, par)
        values = np.linspace(0.5, 1.5, 3) * default
        scn = pysces.Scanner(mod)
        scn.quietRun = True
        scn.addScanParameter(par, values[0], values[-1], 3)
        run(scn)
        assert getattr(mod, par) == default
        for row, value in zip(scn.SteadyStateResults, values):
            setattr(mod, par, value)
            quiet(mod.doState)
            assert_allclose(
                row, np.hstack((mod.state_species, mod.state_flux)), rtol=1e-8
            )


# ---------------------------------------------------------------------------
# User output and analysis modes
# ---------------------------------------------------------------------------


class TestUserOutput:
    @pytest.mark.parametrize(
        'outputs, mode',
        [
            (('J_R1', 'S1_ss'), 'state'),
            (('ecR2_S1',), 'elasticity'),
            (('ccJR1_R1',), 'mca'),
            (('lambda1',), 'stability'),
            (('ecR2_S1', 'ccJR1_R1'), 'mca'),
            (('ccJR1_R1', 'ecR2_S1'), 'mca'),
            (('lambda1', 'ccJR1_R1', 'ecR2_S1'), 'stability'),
        ],
    )
    def test_mode_selection(self, scanner, outputs, mode):
        quiet(scanner.addUserOutput, *outputs)
        assert scanner._MODE_ == mode
        assert scanner.UserOutputList == list(outputs)

    def test_null_mode_kept(self, scanner):
        scanner._MODE_ = 'null'
        quiet(scanner.addUserOutput, 'ccJR1_R1', 'lambda1')
        assert scanner._MODE_ == 'null'

    def test_mode_is_case_insensitive(self, scanner):
        scanner._MODE_ = 'STATE'
        scanner.addScanParameter('k1', 0.5, 1.0, 2)
        run(scanner)
        assert scanner._MODE_ == 'state'

    def test_replaces_output_list(self, scanner):
        quiet(scanner.addUserOutput, 'J_R1')
        quiet(scanner.addUserOutput, 'S1_ss', 3, None)  # non-strings ignored
        assert scanner.UserOutputList == ['S1_ss']

    @pytest.mark.xfail(strict=True, reason='addUserOutput prints MaxMode')
    def test_no_debug_output(self, scanner, capsys):
        scanner.addUserOutput('J_R1')
        assert capsys.readouterr().out == ''

    @pytest.mark.parametrize(
        'output, exact',
        [
            ('J_R1', lambda k1: k1),
            ('S1_ss', s1_ss),
            ('ecR2_S1', ec_ss),
            ('ccS1_R1', lambda k1: 1.0 / ec_ss(k1)),
            ('ccS1_R2', lambda k1: -1.0 / ec_ss(k1)),
            ('ccJR1_R1', lambda k1: 1.0),
            ('lambda1', lambda_ss),
        ],
    )
    def test_values(self, scanner, output, exact):
        scanner.addScanParameter('k1', 0.5, 1.5, 3)
        quiet(scanner.addUserOutput, output)
        run(scanner)
        k1 = np.linspace(0.5, 1.5, 3)
        assert scanner.UserOutputResults.shape == (3, 1)
        assert_allclose(
            scanner.UserOutputResults[:, 0], [exact(k) for k in k1], rtol=1e-6
        )

    def test_user_function_called_per_point(self, scanner, sat, monkeypatch):
        calls = []
        monkeypatch.setattr(sat, 'User_Function', lambda: calls.append(sat.k1))
        scanner.addScanParameter('k1', 0.5, 1.5, 3)
        run(scanner)
        assert_allclose(calls, [0.5, 1.0, 1.5])


# ---------------------------------------------------------------------------
# Points without a steady state
# ---------------------------------------------------------------------------

# k1 x V grid: no steady state where k1 > V. No point lies on k1 = V: there
# dS1/dt only tends to 0 as S1 grows without bound, and whether a solver
# accepts a huge S1 as a steady state depends on the platform (it did on
# macOS/Windows arm64). At the bad points dS1/dt >= k1 - V >= 0.25.
BAD_GRID = dict(k1=(0.5, 3.0, 6), V=(1.75, 3.75, 3))
BAD_POINTS = [[2.0, 1.75], [2.5, 1.75], [3.0, 1.75], [3.0, 2.75]]
BAD_ROWS = [3, 4, 5, 11]


def bad_grid_scan(scanner, *outputs):
    for name, (start, end, points) in BAD_GRID.items():
        scanner.addScanParameter(name, start, end, points)
    if outputs:
        quiet(scanner.addUserOutput, *outputs)
    run(scanner)


class TestInvalidStates:
    def test_recorded_and_nan(self, scanner):
        bad_grid_scan(scanner, 'J_R1', 'S1_ss')
        assert_allclose(scanner.invalid_state_list, BAD_POINTS)
        assert len(scanner.invalid_state_list_idx) == len(BAD_POINTS)
        bad = np.zeros(len(scanner.ScanSpace), dtype=bool)
        bad[BAD_ROWS] = True
        assert np.all(np.isnan(scanner.SteadyStateResults[bad]))
        assert np.all(np.isnan(scanner.UserOutputResults[bad]))
        good = scanner.ScanSpace[~bad]
        assert_allclose(
            scanner.SteadyStateResults[~bad],
            [sat_state(k1, V) for k1, V in good],
            rtol=1e-8,
        )
        assert_allclose(
            scanner.UserOutputResults[~bad],
            [(k1, s1_ss(k1, V)) for k1, V in good],
            rtol=1e-8,
        )

    @pytest.mark.xfail(strict=True, reason='invalid_state_list_idx is 1-based')
    def test_idx_are_row_indices(self, scanner):
        bad_grid_scan(scanner)
        assert scanner.invalid_state_list_idx == BAD_ROWS

    def test_without_nan_on_bad_state(self, scanner, sat):
        scanner.nan_on_bad_state = False
        bad_grid_scan(scanner)
        assert_allclose(scanner.invalid_state_list, BAD_POINTS)
        assert not sat.__settings__['mode_state_nan_on_fail']

    @pytest.mark.xfail(
        strict=True, reason='Run leaves mode_state_nan_on_fail set to True'
    )
    def test_nan_on_fail_setting_restored(self, scanner, sat):
        assert not sat.__settings__['mode_state_nan_on_fail']
        bad_grid_scan(scanner)
        assert not sat.__settings__['mode_state_nan_on_fail']

    @pytest.mark.xfail(
        raises=AssertionError,
        strict=True,
        reason='an invalid steady state aborts analysis-mode scans',
    )
    @pytest.mark.parametrize('output', ['ecR2_S1', 'ccJR1_R1', 'lambda1'])
    def test_analysis_modes(self, scanner, output):
        bad_grid_scan(scanner, output)
        assert_allclose(scanner.invalid_state_list, BAD_POINTS)
        assert np.all(np.isnan(scanner.UserOutputResults[BAD_ROWS]))


# ---------------------------------------------------------------------------
# Running and argument checks
# ---------------------------------------------------------------------------


class TestRun:
    def test_run_again(self, scanner):
        scanner.addScanParameter('k1', 0.5, 1.5, 3)
        quiet(scanner.addUserOutput, 'J_R1')
        run(scanner)
        first = scanner.SteadyStateResults.copy()
        quiet(scanner.addUserOutput, 'S1_ss')
        run(scanner, 'RunAgain')
        assert scanner.ScanSpace.shape == (3, 1)
        assert_allclose(scanner.SteadyStateResults, first)
        assert_allclose(
            scanner.UserOutputResults[:, 0], [s1_ss(k) for k in (0.5, 1.0, 1.5)]
        )

    @pytest.mark.xfail(strict=True, reason='second Run() raises AttributeError')
    def test_second_run_points_to_run_again(self, scanner):
        scanner.addScanParameter('k1', 0.5, 1.5, 3)
        run(scanner)
        with pytest.raises(Exception, match='RunAgain'):
            run(scanner)

    def test_invalid_mode(self, scanner):
        scanner.addScanParameter('k1', 0.5, 1.5, 3)
        scanner._MODE_ = 'bogus'
        with pytest.raises(AssertionError, match='"bogus" is not a valid'):
            run(scanner)

    def test_unknown_parameter(self, scanner):
        with pytest.raises(AssertionError, match='does not have an attribute "foo"'):
            scanner.addScanParameter('foo', 0.5, 1.5, 3)

    def test_duplicate_parameter(self, scanner):
        scanner.addScanParameter('k1', 0.5, 1.5, 3)
        with pytest.raises(AssertionError, match='not allowed'):
            scanner.addScanParameter('k1', 1.0, 2.0, 2)

    def test_null_mode(self, scanner, sat, monkeypatch):
        calls = []
        monkeypatch.setattr(sat, 'User_Function', lambda: calls.append(sat.k1))
        scanner._MODE_ = 'null'
        scanner.addScanParameter('k1', 0.5, 1.5, 3)
        quiet(scanner.addUserOutput, 'J_R1')
        run(scanner)
        assert_allclose(scanner.ScanSpace[:, 0], [0.5, 1.0, 1.5])
        assert len(calls) == 3
        assert len(scanner.SteadyStateResults) == 0
        assert len(scanner.UserOutputResults) == 0

    def test_progress_messages(self, scanner):
        scanner.MSG_PRINT_INTERVAL = 2
        scanner.addScanParameter('k1', 0.5, 1.5, 5)
        out = run(scanner)
        assert 'SCANNER: Tsteps 5' in out
        assert 'SCANNER: 5 states analysed' in out
        progress = [l.split()[0] for l in out.splitlines() if l.startswith('\t')]
        assert progress == ['2', '4']

    @pytest.mark.parametrize('quiet_run', [True, False])
    def test_quiet_run(self, scanner, sat, quiet_run):
        scanner.quietRun = quiet_run
        scanner.addScanParameter('k1', 0.5, 1.5, 2)
        run(scanner)
        assert sat.__settings__['hybrd_mesg'] == (0 if quiet_run else 1)

    def test_unloaded_model(self, capsys):
        pysces.Scanner(object())
        assert 'Please load a model' in capsys.readouterr().out


# ---------------------------------------------------------------------------
# getResultMatrix
# ---------------------------------------------------------------------------


@pytest.fixture(params=[None, 'pandas'], ids=['numpy', 'pandas'])
def datatype(request, monkeypatch):
    """Set the custom datatype that newly loaded models pick up."""
    if request.param == 'pandas':
        pytest.importorskip('pandas')
    monkeypatch.setattr(_PyscesModel, '__CUSTOM_DATATYPE__', request.param)
    return request.param


@pytest.fixture
def done_scan(datatype):
    scn = pysces.Scanner(load_sat())
    scn.quietRun = True
    scn.addScanParameter('k1', 0.5, 1.5, 3)
    scn.addScanParameter('V', 2.0, 3.0, 2)
    quiet(scn.addUserOutput, 'S1_ss', 'J_R1')
    run(scn)
    return scn


K1V = [(k1, V) for V in (2.0, 3.0) for k1 in (0.5, 1.0, 1.5)]
USER = [(s1_ss(k1, V), k1) for k1, V in K1V]
STATE = [sat_state(k1, V) for k1, V in K1V]


class TestGetResultMatrix:
    @pytest.mark.parametrize(
        'stst, labels, expected',
        [
            (False, ['k1', 'V', 'S1_ss', 'J_R1'], np.hstack((K1V, USER))),
            (
                True,
                ['k1', 'V', 'S1', 'R1', 'R2', 'S1_ss', 'J_R1'],
                np.hstack((K1V, STATE, USER)),
            ),
        ],
    )
    def test_with_labels(self, done_scan, stst, labels, expected):
        arr, lbls = done_scan.getResultMatrix(stst=stst, lbls=True)
        assert isinstance(arr, np.ndarray)
        assert lbls == labels
        assert_allclose(arr, expected, rtol=1e-8)

    @pytest.mark.parametrize('stst', [False, True])
    def test_datatype(self, done_scan, datatype, stst):
        arr, lbls = done_scan.getResultMatrix(stst=stst, lbls=True)
        res = done_scan.getResultMatrix(stst=stst)
        if datatype == 'pandas':
            import pandas

            assert isinstance(res, pandas.DataFrame)
            assert list(res.columns) == lbls
            res = res.to_numpy()
        else:
            assert isinstance(res, np.ndarray)
        assert_allclose(res, arr)

    def test_state_without_user_output(self, scanner):
        scanner.addScanParameter('k1', 0.5, 1.5, 3)
        run(scanner)
        arr, lbls = scanner.getResultMatrix(stst=True, lbls=True)
        assert lbls == ['k1', 'S1', 'R1', 'R2']
        assert_allclose(
            arr, [np.hstack(([k], sat_state(k))) for k in (0.5, 1.0, 1.5)], rtol=1e-8
        )

    @pytest.mark.xfail(strict=True, reason="numpy's hstack ValueError")
    @pytest.mark.parametrize('mode', ['state', 'null'])
    def test_no_user_output_error(self, scanner, mode):
        scanner._MODE_ = mode
        scanner.addScanParameter('k1', 0.5, 1.5, 3)
        if mode == 'null':
            quiet(scanner.addUserOutput, 'J_R1')  # not stored in null mode
        run(scanner)
        with pytest.raises(Exception, match='(?i)user output'):
            scanner.getResultMatrix()


# ---------------------------------------------------------------------------
# PITCON continuation
# ---------------------------------------------------------------------------


@pytest.mark.external
@pytest.mark.usefixtures('require_pitcon')
class TestPITCONScanUtils:
    @pytest.fixture
    def pitcon(self, sat):
        quiet(sat.doState)
        pit = pysces.PITCONScanUtils(sat)
        quiet(pit.runContinuation, 'k1', 0.1, 1.5, 5, logrange=False)
        return pit

    def test_continuation_on_exact_curve(self, pitcon):
        k1 = pitcon.res_idx[:, 0]
        assert pitcon.res_idx.shape == (len(k1), 1)
        assert len(k1) >= 5
        assert np.all((k1 > 0) & (k1 < 2.0))  # steady states need k1 < V
        assert_allclose(pitcon.res_metab[:, 0], s1_ss(k1), rtol=1e-6)
        assert_allclose(pitcon.res_flux, np.column_stack((k1, k1)), rtol=1e-6)

    @pytest.mark.parametrize('logrange', [True, False])
    def test_par_space(self, sat, logrange):
        quiet(sat.doState)
        pit = pysces.PITCONScanUtils(sat)
        quiet(pit.runContinuation, 'k1', 0.1, 1.0, 3, logrange=logrange)
        expected = [0.1, np.sqrt(0.1), 1.0] if logrange else [0.1, 0.55, 1.0]
        assert_allclose(sat.pitcon_par_space, expected)

    def test_par3d(self, sat):
        quiet(sat.doState)
        pit = pysces.PITCONScanUtils(sat)
        quiet(pit.runContinuation, 'k1', 0.1, 1.5, 5, par3d=7.0)
        assert pit.res_idx.shape[1] == 2
        assert np.all(pit.res_idx[:, 0] == 7.0)
        k1 = pit.res_idx[:, 1]
        assert_allclose(pit.res_metab[:, 0], s1_ss(k1), rtol=1e-6)

    @pytest.mark.parametrize(
        'analysis, columns',
        [
            ('elasv', ['J_R1', 'S1_ss', 'ecR2_S1']),
            ('elas', ['J_R1', 'S1_ss', 'ecR2_S1']),
            ('mca', ['J_R1', 'S1_ss', 'ecR2_S1', 'ccS1_R1']),
            ('resp', ['J_R1', 'S1_ss', 'ecR2_S1', 'ccS1_R1']),
            ('all', ['J_R1', 'S1_ss', 'ecR2_S1', 'ccS1_R1']),
        ],
    )
    def test_analyse_data(self, pitcon, analysis, columns):
        pitcon.setUserOuput(*columns)
        quiet(pitcon.analyseData, analysis)
        k1 = pitcon.res_idx[:, 0]
        assert pitcon.res_user.shape == (len(k1), len(columns))
        exact = {
            'J_R1': k1,
            'S1_ss': s1_ss(k1),
            'ecR2_S1': ec_ss(k1),
            'ccS1_R1': 1.0 / ec_ss(k1),
        }
        for i, col in enumerate(columns):
            assert_allclose(pitcon.res_user[:, i], exact[col], rtol=1e-6)

    @pytest.mark.parametrize('analysis', ['eigen', 'all'])
    def test_analyse_eigen(self, pitcon, analysis):
        quiet(pitcon.analyseData, analysis)
        k1 = pitcon.res_idx[:, 0]
        eig = pitcon.getArrayListAsArray(pitcon.res_eigen)
        assert eig.shape == (len(k1), 1)
        assert_allclose(eig[:, 0].real, lambda_ss(k1), rtol=1e-6)

    @pytest.mark.xfail(
        strict=True, reason='analyseData skips a missing user output and continues'
    )
    def test_missing_user_output_error(self, pitcon):
        # control coefficients do not exist yet: 'elas' does not compute them
        pitcon.setUserOuput('J_R1', 'ccS1_R1')
        with pytest.raises(Exception, match='ccS1_R1'):
            quiet(pitcon.analyseData, 'elas')

    def test_no_eigen_without_request(self, pitcon):
        quiet(pitcon.analyseData, 'mca')
        assert pitcon.res_eigen == []

    def test_get_array_list_as_array(self, pitcon):
        assert pitcon.getArrayListAsArray([]) is None
        one = np.ones((2, 2))
        assert pitcon.getArrayListAsArray([one]) is one
        stacked = pitcon.getArrayListAsArray([one, np.zeros((1, 2))])
        assert stacked.shape == (3, 2)
