"""
Tests for ``PyscesPlot2``, the Unified Plotting Interface behind ``pysces.plt``,
and for the model methods that plot through it (``SimPlot``, ``Scan1Plot``,
``Scan2DPlot``).

No test opens a window: matplotlib tests build their own ``MatplotlibUPI``
on the non-interactive ``agg`` (or ``pdf``) backend, the model tests swap
``PyscesModel.plt`` for a ``PyscesUPI`` around it, and the GnuPlot tests talk
to a fake ``gnuplot`` script that records what it is sent, so gnuplot itself
is not needed.

Known bugs (strict xfails until fixed):

- ``GnuPlotUPI`` does not work on Python 3: commands are written as ``str`` to a
  binary pipe (``TypeError``) and never flushed. ``gnuplot_dir=None`` crashes
  in ``os.path.exists(None)``; a missing executable only prints a message, so
  ``pysces`` reports the interface as loaded; ``plot(..., title=...)`` only
  works for ``y=1``.
- ``MatplotlibUPI.export`` replaces ``outtype`` by the backend name for
  non-interactive backends, so under ``agg`` it calls ``savefig('x.agg')``
  (``ValueError``); the comparison is case-sensitive ('PDF' exports PNG) and
  interactive backends can only export PNG. Agreed behaviour: ``outtype=None``
  means the backend's own format (PNG for interactive backends and agg), an
  explicit ``outtype`` is honoured when savefig supports it, and ``SimPlot``,
  ``Scan1Plot`` and ``Scan2DPlot`` get an ``outtype`` argument.
- ``MatplotlibUPI`` has no ``splot``/``splotSurfaces``, so ``Scan2DPlot``
  only works with GnuPlot; with matplotlib alone it sets title and labels on
  the previous figure. Its title also has a strftime typo ('4a').
- ``SimPlot(plot=[...])`` with no valid names raises ``AttributeError``.
- ``Scan1Plot(plot='S1')`` fails (``scan_out`` holds 'S1_ss'), and so does a
  model attribute that is not in ``scan_out``.
- ``MatplotlibUPI.setKey`` before any legend exists raises ``AttributeError``.
"""

import builtins
import os
import stat
import sys
import types

import matplotlib
import numpy as np
import pytest

import pysces
from pysces import PyscesModel, PyscesPlot2

DATA = np.array([[0.0, 1.0, 2.0], [1.0, 2.0, 4.0], [2.0, 3.0, 8.0]])

# a 2D scan grid: x varies within each block of constant y (column 1)
DATA3D = np.array(
    [
        [1.0, 1.0, 2.0],
        [2.0, 1.0, 3.0],
        [1.0, 2.0, 4.0],
        [2.0, 2.0, 5.0],
    ]
)

PLOT_MODEL = '''
FIX: X0 X1
R1:
    X0 > S1
    k1*X0
R2:
    S1 > X1
    k2*S1
X0 = 1
X1 = 0
k1 = 1
k2 = 2
S1 = 0
'''
# steady state of PLOT_MODEL: S1 = k1*X0/k2, J_R1 = k1*X0


@pytest.fixture(scope='module', autouse=True)
def _restore_backend():
    """Put matplotlib's backend back once the module is done."""
    orig = matplotlib.get_backend()
    yield
    import matplotlib.pyplot as pyplot

    pyplot.close('all')
    try:
        matplotlib.use(orig)
    except ImportError:  # e.g. TkAgg on a headless machine
        pass


def _mpl(tmp_path, backend='agg'):
    m = PyscesPlot2.MatplotlibUPI(work_dir=str(tmp_path), backend=backend)
    m.pyplot.close('all')
    return m


@pytest.fixture
def mpl(tmp_path):
    m = _mpl(tmp_path)
    yield m
    m.pyplot.close('all')


def _lines(m):
    return m.pyplot.gca().get_lines()


# ---------------------------------------------------------------------------
# PlotBase and FIFOBuffer
# ---------------------------------------------------------------------------


@pytest.mark.basic
class TestPlotBase:
    @pytest.mark.parametrize(
        'axis, expected',
        [
            ('x', ['x', None, None]),
            ('y', [None, 'y', None]),
            ('xz', ['x', None, 'z']),
            ('ZyX', ['x', 'y', 'z']),
            ('', [None, None, None]),
        ],
    )
    def test_axis_input_string_to_list(self, axis, expected):
        assert PyscesPlot2.PlotBase().axisInputStringToList(axis) == expected

    @pytest.mark.parametrize(
        'method, args',
        [
            ('plot', (DATA, 0, 1)),
            ('plotLines', (DATA, 0)),
            ('splot', (DATA, 0, 1, 2)),
            ('splotSurfaces', (DATA, 0, 1)),
            ('setLogScale', ('x',)),
            ('setNoLogScale', ('x',)),
            ('setRange', ('x',)),
            ('setGrid', (True,)),
            ('setGraphTitle', ()),
            ('setKey', ()),
            ('setAxisLabel', ('x',)),
            ('save', ('name',)),
            ('export', ('name',)),
        ],
    )
    def test_interface_methods_are_abstract(self, method, args):
        with pytest.raises(NotImplementedError):
            getattr(PyscesPlot2.PlotBase(), method)(*args)

    def test_wait_sleeps(self, monkeypatch):
        slept = []
        monkeypatch.setattr(PyscesPlot2.time, 'sleep', slept.append)
        PyscesPlot2.PlotBase().wait(2)
        assert slept == [2]

    def test_wait_for_enter(self, monkeypatch):
        prompts = []
        monkeypatch.setattr(builtins, 'input', prompts.append)
        PyscesPlot2.PlotBase().wait(-1)
        assert len(prompts) == 1


@pytest.mark.basic
def test_fifo_buffer():
    buf = PyscesPlot2.FIFOBuffer(2)
    assert buf.get() == [None, None]
    for x in (1, 2, 3):
        buf.add(x)
    assert buf.get() == [2, 3]


# ---------------------------------------------------------------------------
# MatplotlibUPI
# ---------------------------------------------------------------------------


@pytest.mark.basic
class TestMatplotlibBackendSelection:
    """Which backend __init__ asks matplotlib for (matplotlib.use is stubbed)."""

    @pytest.fixture
    def used(self, monkeypatch):
        calls = []
        monkeypatch.setattr(matplotlib, 'use', calls.append)
        return calls

    @pytest.mark.parametrize(
        'backend', ['TkAgg', 'qtagg', 'agg', 'AGG', 'pdf', 'ps', 'svg']
    )
    def test_known_backend_is_used(self, used, tmp_path, backend):
        m = PyscesPlot2.MatplotlibUPI(work_dir=str(tmp_path), backend=backend)
        assert used == [backend]
        assert m.__BACKEND__ == backend

    def test_native_keeps_the_configured_backend(self, used, tmp_path):
        m = PyscesPlot2.MatplotlibUPI(work_dir=str(tmp_path), backend='native')
        assert used == []
        assert m.__BACKEND__ == matplotlib.get_backend()

    def test_unknown_backend_falls_back_to_tkagg(self, used, tmp_path):
        m = PyscesPlot2.MatplotlibUPI(work_dir=str(tmp_path), backend='foo')
        assert used == ['TkAgg']
        assert m.__BACKEND__ == 'TkAgg'

    @pytest.mark.parametrize(
        'have_ipympl, expected',
        [(True, 'module://ipympl.backend_nbagg'), (False, 'nbAgg')],
        ids=['ipympl', 'no-ipympl'],
    )
    def test_notebook_backend(self, used, tmp_path, monkeypatch, have_ipympl, expected):
        monkeypatch.setattr(PyscesPlot2.MatplotlibUPI, 'isnotebook', lambda self: True)
        monkeypatch.setitem(
            sys.modules, 'ipympl', types.ModuleType('ipympl') if have_ipympl else None
        )
        monkeypatch.setattr(pysces, '__MATPLOTLIB_BACKEND__', 'TkAgg')
        m = PyscesPlot2.MatplotlibUPI(work_dir=str(tmp_path), backend='TkAgg')
        assert used == [expected]
        assert m.__BACKEND__ == expected
        assert pysces.__MATPLOTLIB_BACKEND__ == expected

    @pytest.mark.parametrize(
        'shell, expected',
        [
            ('ZMQInteractiveShell', True),
            ('Interpreter', True),
            ('TerminalInteractiveShell', False),
            ('SomethingElse', False),
        ],
    )
    def test_isnotebook(self, monkeypatch, shell, expected):
        fake_shell = type(shell, (), {})()
        monkeypatch.setattr(builtins, 'get_ipython', lambda: fake_shell, raising=False)
        assert PyscesPlot2.MatplotlibUPI.isnotebook(None) is expected

    def test_isnotebook_plain_python(self, monkeypatch):
        monkeypatch.delattr(builtins, 'get_ipython', raising=False)
        assert PyscesPlot2.MatplotlibUPI.isnotebook(None) is False

    def test_work_dir(self, used, tmp_path):
        m = PyscesPlot2.MatplotlibUPI(work_dir=str(tmp_path), backend='agg')
        assert m.__WORK_DIR__ == str(tmp_path)
        m = PyscesPlot2.MatplotlibUPI(work_dir=str(tmp_path / 'nope'), backend='agg')
        assert m.__WORK_DIR__ == os.getcwd()


@pytest.mark.basic
class TestMatplotlibPlotting:
    def test_plotlines_defaults(self, mpl):
        mpl.plotLines(DATA, 0)
        lines = _lines(mpl)
        assert [l.get_label() for l in lines] == ['col1', 'col2']
        for col, line in zip((1, 2), lines):
            np.testing.assert_array_equal(line.get_xdata(), DATA[:, 0])
            np.testing.assert_array_equal(line.get_ydata(), DATA[:, col])
            assert line.get_linestyle() == '-'
        assert mpl.pyplot.gca().get_legend() is not None

    def test_plotlines_titles_are_indexed_by_column(self, mpl):
        mpl.plotLines(DATA, 0, [2], titles=['t', 'a', 'b'])
        assert [l.get_label() for l in _lines(mpl)] == ['b']

    @pytest.mark.parametrize(
        'formats, styles',
        [
            (['points'], [('o', 'None'), ('o', 'None')]),
            (['lines'], [('None', '-'), ('None', '-')]),
            ([''], [('None', '-'), ('None', '-')]),
            (['-', 'o', '--'], [('o', 'None'), ('None', '--')]),
        ],
        ids=['points', 'lines', 'empty', 'per-column'],
    )
    def test_plotlines_formats(self, mpl, formats, styles):
        mpl.plotLines(DATA, 0, formats=formats)
        assert [(l.get_marker(), l.get_linestyle()) for l in _lines(mpl)] == styles

    def test_plotlines_wrong_number_of_formats_uses_the_last(self, mpl, capsys):
        mpl.plotLines(DATA, 0, formats=['--', 'o'])
        assert 'equal the number data columns (3)' in capsys.readouterr().out
        assert [l.get_marker() for l in _lines(mpl)] == ['o', 'o']

    def test_plot_single_line(self, mpl):
        mpl.plot(DATA, 0, 2, title='T', format='points')
        (line,) = _lines(mpl)
        assert line.get_label() == 'T'
        assert line.get_marker() == 'o'
        np.testing.assert_array_equal(line.get_ydata(), DATA[:, 2])

    def test_each_plot_gets_a_new_figure_cycling(self, mpl):
        mpl._setNewFigureGenerator(2)
        numbers = []
        for _ in range(3):
            mpl.plotLines(DATA, 0)
            numbers.append(mpl.pyplot.gcf().number)
        assert numbers == [1, 2, 1]
        assert len(_lines(mpl)) == 2  # figure 1 was cleared before reuse

    def test_hold_plots_on_top(self, mpl):
        mpl.plotLines(DATA, 0, [1])
        mpl.hold(True)
        mpl.plotLines(DATA, 0, [2])
        assert len(mpl.pyplot.get_fignums()) == 1
        assert [l.get_label() for l in _lines(mpl)] == ['col1', 'col2']
        mpl.hold(False)
        mpl.plotLines(DATA, 0, [2])
        assert len(mpl.pyplot.get_fignums()) == 2
        assert len(_lines(mpl)) == 1

    def test_close_all(self, mpl):
        for _ in range(3):
            mpl.plotLines(DATA, 0)
        mpl.closeAll()
        assert mpl.pyplot.get_fignums() == []

    @pytest.mark.parametrize(
        'axis, scales',
        [('x', ('log', 'linear')), ('y', ('linear', 'log')), ('xyz', ('log', 'log'))],
    )
    def test_log_scale(self, mpl, axis, scales):
        mpl.plotLines(DATA, 0)
        mpl.setLogScale(axis)
        ax = mpl.pyplot.gca()
        assert (ax.get_xscale(), ax.get_yscale()) == scales
        mpl.setNoLogScale(axis)
        assert (ax.get_xscale(), ax.get_yscale()) == ('linear', 'linear')

    def test_set_range(self, mpl):
        mpl.plotLines(DATA, 0)
        mpl.setRange('xy', 0.5, 1.5)
        ax = mpl.pyplot.gca()
        assert ax.get_xlim() == ax.get_ylim() == (0.5, 1.5)
        mpl.setRange('y', max=10)
        assert ax.get_ylim()[1] == 10

    def test_grid(self, mpl):
        mpl.plotLines(DATA, 0)
        ax = mpl.pyplot.gca()
        mpl.setGrid(True)
        assert all(l.get_visible() for l in ax.get_xgridlines())
        mpl.setGrid(False)
        assert not any(l.get_visible() for l in ax.get_xgridlines())

    def test_title_and_axis_labels(self, mpl):
        mpl.plotLines(DATA, 0)
        ax = mpl.pyplot.gca()
        mpl.setGraphTitle()
        assert ax.get_title() == 'PySCeS Plot'
        mpl.setGraphTitle('T')
        assert ax.get_title() == 'T'
        mpl.setAxisLabel('xyz', 'L')
        assert (ax.get_xlabel(), ax.get_ylabel()) == ('L', 'L')
        mpl.setAxisLabel('x')
        assert ax.get_xlabel() == ''

    def test_key(self, mpl):
        mpl.plotLines(DATA, 0)
        legend = mpl.pyplot.gca().get_legend()
        mpl.setKey()
        assert not legend.get_visible()
        mpl.setKey(True)
        assert legend.get_visible()

    @pytest.mark.xfail(
        strict=True, reason='bug: setKey without a legend raises AttributeError'
    )
    def test_key_without_legend_is_a_no_op(self, mpl):
        mpl.pyplot.figure()
        mpl.setKey(True)
        assert mpl.pyplot.gca().get_legend() is None

    def test_line_width(self, mpl):
        mpl.plotLines(DATA, 0)
        mpl.setLineWidth(3)
        assert [l.get_linewidth() for l in _lines(mpl)] == [3, 3]

    def test_save_data(self, mpl, tmp_path):
        mpl.plotLines(DATA, 0)
        mpl.save('d.txt')
        np.testing.assert_array_equal(np.loadtxt(tmp_path / 'd.txt'), DATA)
        sub = tmp_path / 'sub'
        sub.mkdir()
        mpl.save('d2.txt', directory=str(sub), dfmt='%.2f')
        assert (sub / 'd2.txt').read_text().splitlines()[1] == '1.00 2.00 4.00'

    @pytest.mark.xfail(strict=True, reason='MatplotlibUPI has no 3D splot yet')
    @pytest.mark.parametrize('method', ['splot', 'splotSurfaces'])
    def test_splot_draws_3d_surface(self, mpl, method):
        args = (DATA3D, 0, 1, 2) if method == 'splot' else (DATA3D, 0, 1)
        getattr(mpl, method)(*args)
        ax = mpl.pyplot.gca()
        assert ax.name == '3d'
        assert len(ax.collections) + len(ax.get_lines()) > 0


@pytest.mark.basic
class TestMatplotlibExport:
    """export() writes the plot; see the module docstring for the agreed behaviour."""

    def _export(self, m, tmp_path, *args, **kwargs):
        m.plotLines(DATA, 0)
        m.export('img', str(tmp_path), *args, **kwargs)
        return sorted(p.name for p in tmp_path.iterdir() if p.name.startswith('img'))

    @pytest.mark.parametrize('backend', ['pdf', 'svg', 'ps'])
    def test_non_interactive_backend_exports_its_format(self, tmp_path, backend):
        m = _mpl(tmp_path, backend)
        assert self._export(m, tmp_path) == ['img.%s' % backend]

    def test_interactive_backend_exports_png(self, mpl, tmp_path):
        mpl.__BACKEND__ = 'TkAgg'  # drawn with agg, handled as interactive
        assert self._export(mpl, tmp_path) == ['img.png']

    def test_extension_not_doubled_and_cwd_fallback(self, mpl, tmp_path):
        mpl.__BACKEND__ = 'TkAgg'
        mpl.plotLines(DATA, 0)
        mpl.export('img.png', directory=str(tmp_path / 'nope'))
        assert (tmp_path / 'img.png').exists()  # tests run in tmp_path

    def test_unsupported_outtype_is_not_exported(self, mpl, tmp_path, capsys):
        mpl.__BACKEND__ = 'TkAgg'
        assert self._export(mpl, tmp_path, outtype='foo') == []
        assert 'not exported' in capsys.readouterr().out

    @pytest.mark.xfail(strict=True, reason="bug: agg exports as savefig('img.agg')")
    def test_agg_exports_png(self, mpl, tmp_path):
        assert self._export(mpl, tmp_path) == ['img.png']

    @pytest.mark.xfail(
        strict=True, reason='bug: backend name compared case-sensitively'
    )
    def test_backend_name_is_case_insensitive(self, tmp_path):
        m = _mpl(tmp_path, 'PDF')
        assert self._export(m, tmp_path) == ['img.pdf']

    @pytest.mark.xfail(strict=True, reason='explicit outtype not honoured yet')
    @pytest.mark.parametrize(
        'backend, outtype',
        [('TkAgg', 'svg'), ('TkAgg', 'pdf'), ('agg', 'svg'), ('pdf', 'png')],
    )
    def test_explicit_outtype_is_honoured(self, tmp_path, backend, outtype):
        m = _mpl(tmp_path, 'pdf' if backend == 'pdf' else 'agg')
        m.__BACKEND__ = backend
        assert self._export(m, tmp_path, outtype=outtype) == ['img.%s' % outtype]


# ---------------------------------------------------------------------------
# PyscesUPI (pysces.plt): dispatch to the active interfaces
# ---------------------------------------------------------------------------


def _recording(name):
    def method(self, *args, **kwargs):
        self.calls.append((name, args, kwargs))

    return method


class Recorder(PyscesPlot2.PlotBase):
    def __init__(self):
        self.calls = []
        self.pyplot = types.SimpleNamespace(draw=lambda: self.calls.append('draw'))


for _name in [
    'plot',
    'plotLines',
    'splot',
    'splotSurfaces',
    'setLogScale',
    'setNoLogScale',
    'setRange',
    'setGrid',
    'setGraphTitle',
    'setKey',
    'setAxisLabel',
    'save',
    'export',
    'replot',
    'closeAll',
]:
    setattr(Recorder, _name, _recording(_name))


def _same_args(got, expected):
    return len(got) == len(expected) and all(
        g is e or (not isinstance(e, np.ndarray) and g == e)
        for g, e in zip(got, expected)
    )


@pytest.mark.basic
class TestPyscesUPI:
    @pytest.fixture
    def upi(self):
        u = PyscesPlot2.PyscesUPI()
        u.p_setInterface('matplotlib', Recorder())
        u.p_setInterface('gnuplot', Recorder())
        return u

    @pytest.mark.parametrize(
        'method, args, forwarded',
        [
            ('plot', (DATA, 0, 1), (DATA, 0, 1, '', '')),
            ('plotLines', (DATA, 0), (DATA, 0, [], [], [''])),
            ('splot', (DATA, 0, 1, 2), (DATA, 0, 1, 2, '', '')),
            ('splotSurfaces', (DATA, 0, 1), (DATA, 0, 1, [], [], [''])),
            ('setLogScale', ('x',), ('x',)),
            ('setNoLogScale', ('y',), ('y',)),
            ('setRange', ('x',), ('x', None, None)),
            ('setGrid', (True,), (True,)),
            ('setGraphTitle', (), ('PySCeS Plot',)),
            ('setKey', (), (False,)),
            ('setAxisLabel', ('x',), ('x', '')),
            ('save', ('n',), ('n', None, '%.8e')),
            ('export', ('n', 'd', 'svg'), ('n', 'd', 'svg')),
        ],
    )
    def test_calls_every_active_interface(self, upi, method, args, forwarded):
        getattr(upi, method)(*args)
        for backend in (upi.m, upi.g):
            ((name, got, kwargs),) = backend.calls
            assert name == method
            assert _same_args(got, forwarded)
            assert kwargs == {}

    def test_deactivate_and_activate(self, upi):
        upi.p_deactivateInterface('gnuplot')
        upi.setGrid(True)
        assert len(upi.m.calls) == 1 and upi.g.calls == []
        upi.p_activateInterface('gnuplot')
        upi.setGrid(True)
        assert len(upi.g.calls) == 1

    def test_activate_unset_interface(self, capsys):
        u = PyscesPlot2.PyscesUPI()
        u.p_activateInterface('gnuplot')
        assert 'Cannot activate "gnuplot"' in capsys.readouterr().out
        assert u.__USE_GNUPLOT__ is False

    def test_unknown_interface_names_are_ignored(self):
        u = PyscesPlot2.PyscesUPI()
        u.p_setInterface('foo', Recorder())
        u.p_deactivateInterface('foo')
        assert 'f' not in vars(u)
        assert u.__USE_MATPLOTLIB__ is False and u.__USE_GNUPLOT__ is False

    def test_not_implemented_is_reported_not_raised(self, capsys):
        u = PyscesPlot2.PyscesUPI()
        u.p_setInterface('matplotlib', PyscesPlot2.PlotBase())
        u.p_setInterface('gnuplot', PyscesPlot2.PlotBase())
        u.splot(DATA, 0, 1, 2)
        out = capsys.readouterr().out
        assert '"splot" method not available using Matplotlib' in out
        assert '"splot" method not available using GnuPlot' in out

    def test_replot_and_close_all(self, upi):
        upi.replot()
        assert upi.g.calls == [('replot', (), {})]
        assert upi.m.calls == ['draw']
        upi.closeAll()
        assert upi.m.calls[-1] == ('closeAll', (), {})

    def test_with_matplotlib(self, mpl):
        u = PyscesPlot2.PyscesUPI()
        u.p_setInterface('matplotlib', mpl)
        u.plotLines(DATA, 0, titles=['t', 'a', 'b'])
        u.setGraphTitle('T')
        assert [l.get_label() for l in _lines(mpl)] == ['a', 'b']
        assert mpl.pyplot.gca().get_title() == 'T'


# ---------------------------------------------------------------------------
# GnuPlotUPI with a fake gnuplot executable
# ---------------------------------------------------------------------------

gnuplot = pytest.mark.skipif(
    sys.platform == 'win32', reason='fake gnuplot is a shell script'
)

GNUPLOT_BROKEN = pytest.mark.xfail(
    strict=True, reason='bug: GnuPlotUPI writes str to a binary pipe'
)


def _fake_gnuplot(bindir):
    """A 'gnuplot' that records its stdin in gnuplot.log next to itself."""
    bindir.mkdir(exist_ok=True)
    exe = bindir / 'gnuplot'
    exe.write_text('#!/bin/sh\ncat > "$(dirname "$0")/gnuplot.log"\n')
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    return bindir


@pytest.fixture
def gnu(tmp_path):
    bindir = _fake_gnuplot(tmp_path / 'bin')
    work = tmp_path / 'work'
    work.mkdir()
    g = PyscesPlot2.GnuPlotUPI(work_dir=str(work), gnuplot_dir=str(bindir))
    g.PAUSE_TIME = 0
    yield g
    proc = g.__G_SUBPROC__
    if proc is not None:
        proc.stdin.close()
        proc.wait(timeout=10)


def _sent(g):
    """Close gnuplot's stdin and return the commands it received."""
    proc = g.__G_SUBPROC__
    proc.stdin.close()  # the fake gnuplot exits at end of input
    proc.wait(timeout=10)
    log = os.path.join(os.path.dirname(g.__GNUPLOT_EXE_PATH__), 'gnuplot.log')
    with open(log) as f:
        return f.read()


@gnuplot
@pytest.mark.basic
class TestGnuPlot:
    def test_init(self, gnu, tmp_path):
        assert gnu.__GNUPLOT_EXE_PATH__ == str(tmp_path / 'bin' / 'gnuplot')
        assert gnu.__DATA_FILE_PATH__ == str(tmp_path / 'work' / '_gnuplot.dat')
        assert gnu.__G_SUBPROC__.poll() is None

    @GNUPLOT_BROKEN
    def test_init_without_gnuplot_dir_uses_path(self, tmp_path, monkeypatch):
        bindir = _fake_gnuplot(tmp_path / 'bin')
        monkeypatch.setenv('PATH', str(bindir) + os.pathsep + os.environ['PATH'])
        g = PyscesPlot2.GnuPlotUPI(work_dir=str(tmp_path), gnuplot_dir=None)
        g.PAUSE_TIME = 0
        g.setGrid(True)
        assert 'set grid' in _sent(g)

    @GNUPLOT_BROKEN
    def test_missing_executable_raises(self, tmp_path):
        with pytest.raises(Exception):
            PyscesPlot2.GnuPlotUPI(work_dir=str(tmp_path), gnuplot_dir=str(tmp_path))

    def test_write_array(self, gnu):
        gnu.g_file_write_array(DATA)
        np.testing.assert_array_equal(np.loadtxt(gnu.__DATA_FILE_PATH__), DATA)

    def test_write_array3d_splits_blocks(self, gnu):
        gnu.g_file_write_array3D(DATA3D, yaxis=1, dfmt='%g')
        with open(gnu.__DATA_FILE_PATH__) as f:
            blocks = [b.split('\n') for b in f.read().strip().split(' \n') if b.strip()]
        assert [[r for r in b if r] for b in blocks] == [
            ['1 1 2', '2 1 3'],
            ['1 2 4', '2 2 5'],
        ]

    def test_write_array3d_single_block(self, gnu):
        gnu.g_file_write_array3D(DATA3D[:2], yaxis=1)
        np.testing.assert_array_equal(np.loadtxt(gnu.__DATA_FILE_PATH__), DATA3D[:2])

    def test_data_file_number_format(self, gnu, capsys):
        gnu.setDataFileNumberFormat('%.2f')
        assert gnu.DATF_FORMAT == '%.2f'
        assert '0.12' in capsys.readouterr().out

    @GNUPLOT_BROKEN
    @pytest.mark.parametrize(
        'method, args, expected',
        [
            ('set', ('grid',), ['set grid']),
            ('unset', ('key',), ['unset key']),
            ('setLogScale', ('xy',), ['set logscale xy']),
            ('setNoLogScale', ('y',), ['unset logscale y']),
            ('setRange', ('x', 0, 1), ['set xrange [ 0 : 1 ]']),
            ('setRange', ('y',), ['set yrange [ * : * ]']),
            ('setGrid', (False,), ['unset grid']),
            ('setGraphTitle', ('T',), ['set title "T"']),
            ('setGraphTitle', (None,), ['unset title']),
            ('setKey', (True,), ['set key']),
            ('setAxisLabel', ('x', 'L'), ['set xlabel "L"']),
            ('setTerminal', ('png', 'small'), ['set terminal png small']),
            ('setMultiplot', (), ['set multiplot']),
            ('unsetMultiplot', (), ['unset multiplot']),
            (
                'setSizeAndOrigin',
                (0.5, 0.5, 0.1, 0.2),
                ['set size 0.5,0.5', 'set origin 0.1,0.2'],
            ),
            ('replot', (), ['replot']),
        ],
    )
    def test_commands(self, gnu, method, args, expected):
        getattr(gnu, method)(*args)
        sent = _sent(gnu)
        for cmd in expected:
            assert cmd in sent

    @GNUPLOT_BROKEN
    def test_plot_lines(self, gnu):
        gnu.plotLines(DATA, 0)
        path = gnu.__DATA_FILE_PATH__
        assert 'plot "%s" u 1:2 t "col1" w l, "%s" u 1:3 t "col2" w l' % (
            path,
            path,
        ) in _sent(gnu)
        np.testing.assert_array_equal(np.loadtxt(path), DATA)

    @GNUPLOT_BROKEN
    def test_plot_single_line_with_title(self, gnu):
        gnu.plot(DATA, 0, 2, title='T', format='points')
        assert 'u 1:3 t "T" w p' in _sent(gnu)

    @GNUPLOT_BROKEN
    def test_splot(self, gnu):
        gnu.splot(DATA3D, 0, 1, 2)
        assert 'splot "%s" u 1:2:3 t "col3" w l' % gnu.__DATA_FILE_PATH__ in _sent(gnu)

    @GNUPLOT_BROKEN
    def test_export_png(self, gnu, tmp_path):
        gnu.export('img', directory=str(tmp_path))
        sent = _sent(gnu)
        for cmd in [
            'set output "%s"' % (tmp_path / 'img.png'),
            'set terminal png medium size 800,600',
            'replot',
            'set terminal x11',
        ]:
            assert cmd in sent


# ---------------------------------------------------------------------------
# Model plotting methods through pysces.plt
# ---------------------------------------------------------------------------


def _model_upi(monkeypatch, tmp_path, backend='agg'):
    m = _mpl(tmp_path, backend)
    upi = PyscesPlot2.PyscesUPI()
    upi.p_setInterface('matplotlib', m)
    monkeypatch.setattr(PyscesModel, 'plt', upi)
    return m


@pytest.mark.model
class TestModelPlots:
    @pytest.fixture
    def m(self, monkeypatch, tmp_path):
        m = _model_upi(monkeypatch, tmp_path)
        yield m
        m.pyplot.close('all')

    @pytest.fixture
    def mod(self, string_model):
        mod = string_model(PLOT_MODEL, name='plotmod')
        mod.doSim(end=5, points=11)
        return mod

    @pytest.fixture
    def scanned(self, mod):
        mod.scan_in = 'k1'
        mod.scan_out = ['S1', 'J_R1']
        mod.Scan1(np.linspace(1, 3, 5))
        k1 = np.linspace(1, 3, 5)
        np.testing.assert_allclose(mod.scan_res, np.column_stack([k1, k1 / 2, k1]))
        return mod

    @pytest.mark.parametrize(
        'plot, labels, ylabel',
        [
            ('species', ['S1'], 'Concentration'),
            ('rates', ['R1', 'R2'], 'Rate'),
            ('all', ['S1', 'R1', 'R2'], 'Rates, Concentration'),
            (['S1', 'R2', 'foo'], ['S1', 'R2'], 'Rates, Concentration'),
        ],
    )
    def test_simplot(self, m, mod, plot, labels, ylabel):
        mod.SimPlot(plot=plot)
        ax = m.pyplot.gca()
        assert [l.get_label() for l in ax.get_lines()] == labels
        for label, line in zip(labels, ax.get_lines()):
            np.testing.assert_allclose(line.get_xdata(), mod.data_sim.getTime())
            np.testing.assert_allclose(
                line.get_ydata(), mod.data_sim.getSimData(label)[:, 1]
            )
        assert ax.get_xlim() == (0.0, 6.0)  # sim end + 20% room for labels
        assert ax.get_xlabel().startswith('Time (')
        assert ax.get_ylabel() == ylabel
        assert ax.get_title().startswith('PySCeS Simulation (plotmod.psc) ')

    def test_simplot_title_and_log(self, m, mod):
        mod.SimPlot(plot='rates', title='T', log='y')
        ax = m.pyplot.gca()
        assert ax.get_title() == 'T'
        assert (ax.get_xscale(), ax.get_yscale()) == ('linear', 'log')

    @pytest.mark.xfail(strict=True, reason='bug: AttributeError on None')
    def test_simplot_without_valid_names_is_a_clear_error(self, m, mod):
        with pytest.raises(RuntimeError, match='foo'):
            mod.SimPlot(plot=['foo'])

    def test_simplot_export_pdf_backend(self, monkeypatch, tmp_path, mod):
        _model_upi(monkeypatch, tmp_path, 'pdf')
        mod.SimPlot(filename='sim')
        assert os.path.exists(os.path.join(mod.ModelOutput, 'sim.pdf'))

    @pytest.mark.xfail(strict=True, reason="bug: agg exports as savefig('sim.agg')")
    def test_simplot_export_agg(self, m, mod):
        mod.SimPlot(filename='sim')
        assert os.path.exists(os.path.join(mod.ModelOutput, 'sim.png'))

    @pytest.mark.xfail(strict=True, reason='SimPlot has no outtype argument yet')
    def test_simplot_export_outtype(self, m, mod):
        mod.SimPlot(filename='sim', outtype='svg')
        assert os.path.exists(os.path.join(mod.ModelOutput, 'sim.svg'))

    def test_scan1plot(self, m, scanned):
        scanned.Scan1Plot()
        ax = m.pyplot.gca()
        assert [l.get_label() for l in ax.get_lines()] == ['S1_ss', 'J_R1']
        for col, line in zip((1, 2), ax.get_lines()):
            np.testing.assert_allclose(line.get_xdata(), scanned.scan_res[:, 0])
            np.testing.assert_allclose(line.get_ydata(), scanned.scan_res[:, col])
        assert ax.get_xlim() == pytest.approx((1.0, 3.6))
        assert (ax.get_xlabel(), ax.get_ylabel()) == ('k1', 'Steady-state variable')
        assert ax.get_title().startswith('PySCeS Scan1 (plotmod.psc) ')

    @pytest.mark.parametrize('plot', ['S1_ss', ['J_R1']])
    def test_scan1plot_selection(self, m, scanned, plot):
        scanned.Scan1Plot(plot=plot, title='T', log='xy')
        ax = m.pyplot.gca()
        expected = [plot] if isinstance(plot, str) else plot
        assert [l.get_label() for l in ax.get_lines()] == expected
        assert ax.get_title() == 'T'
        assert (ax.get_xscale(), ax.get_yscale()) == ('log', 'log')

    def test_scan1plot_unknown_name_falls_back(self, m, scanned, capsys):
        scanned.Scan1Plot(plot='foo')
        assert 'No plottable output' in capsys.readouterr().out
        assert [l.get_label() for l in m.pyplot.gca().get_lines()] == ['S1_ss', 'J_R1']

    @pytest.mark.xfail(
        strict=True, reason="bug: 'S1' not found in scan_out ['S1_ss', ...]"
    )
    def test_scan1plot_species_name(self, m, scanned):
        scanned.Scan1Plot(plot='S1')
        assert [l.get_label() for l in m.pyplot.gca().get_lines()] == ['S1_ss']

    @pytest.mark.xfail(
        strict=True, reason='bug: attribute not in scan_out raises ValueError'
    )
    def test_scan1plot_attribute_not_scanned_falls_back(self, m, scanned):
        scanned.Scan1Plot(plot='k2')
        assert [l.get_label() for l in m.pyplot.gca().get_lines()] == ['S1_ss', 'J_R1']

    def test_scan1plot_export_pdf_backend(self, monkeypatch, tmp_path, scanned):
        _model_upi(monkeypatch, tmp_path, 'pdf')
        scanned.Scan1Plot(filename='scan')
        assert os.path.exists(os.path.join(scanned.ModelOutput, 'scan.pdf'))

    @pytest.fixture
    def scanned2d(self, mod):
        mod.Scan2D(['k1', 1, 2, 3], ['k2', 1, 2, 3], 'S1')
        return mod

    @pytest.mark.xfail(strict=True, reason='MatplotlibUPI has no 3D splot yet')
    def test_scan2dplot(self, m, scanned2d):
        scanned2d.Scan2DPlot()
        ax = m.pyplot.gca()
        assert ax.name == '3d'
        assert (ax.get_xlabel(), ax.get_ylabel(), ax.get_zlabel()) == (
            'k1',
            'k2',
            'Steady-state variable',
        )

    @pytest.mark.xfail(strict=True, reason='bug: title written to the previous figure')
    def test_scan2dplot_leaves_other_figures_alone(self, m, scanned, scanned2d):
        scanned.Scan1Plot(title='scan1')
        scan1_axes = m.pyplot.gca()
        scanned2d.Scan2DPlot()
        assert scan1_axes.get_title() == 'scan1'
        assert scan1_axes.get_xlabel() == 'k1'

    @pytest.mark.xfail(strict=True, reason="bug: strftime typo '4a'")
    def test_scan2dplot_title_has_weekday(self, m, scanned2d):
        scanned2d.Scan2DPlot()
        title = m.pyplot.gca().get_title()
        assert title.startswith('PySCeS Scan2D (plotmod.psc) ')
        assert ' 4a, ' not in title
