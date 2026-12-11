"""
General utilities in ``PyscesUtils.py``: ``str2bool``, ``TimerBox`` (progress
timers used by ``Scanner``/``ParScanner``) and ``WriteOutput``, the array export
functions available as ``pysces.write``.

``ConvertFileD2U``/``ConvertFileU2D`` are not tested: they are broken (they
insert spaces and depend on the platform's newline translation), nothing uses
them, and they are to be removed (user decision 2026-12-06).

Known bugs (strict xfails until fixed), user decisions 2026-12-06:

1. ``TimerBox.normal_timer`` with a non-string name raises ``NameError``
   (``unicode``, a Python 2 leftover); it should raise ``AssertionError``
   like ``step_timer``.
2. ``WriteOutput`` with row names or a header given as a numpy array raises
   ``ValueError`` (``names != None``); arrays should work like lists.
3. ``WriteOutput`` with a 1-D array raises ``IndexError``; it should be
   written as a single column, like ``numpy.savetxt`` (one ``name,value``
   line per element with names).
"""

import types

import numpy as np
import pytest
from numpy.testing import assert_allclose

import pysces
from pysces import PyscesUtils

pytestmark = pytest.mark.basic

ARR = np.array([[1.0, 2.5, 0.0], [-3.25, 1e-7, 12345.678901]])
NAMES = ['r1', 'r2']
HEADER = ['c1', 'c2', 'c3']


def read(path):
    with open(path) as f:
        return f.read()


# ---------------------------------------------------------------------------
# str2bool
# ---------------------------------------------------------------------------


@pytest.mark.parametrize('value', ['True', 'true', '1', True, 1])
def test_str2bool_true(value):
    assert PyscesUtils.str2bool(value) is True


@pytest.mark.parametrize(
    'value', ['False', 'false', '0', '', 'TRUE', 'yes', False, 0, None]
)
def test_str2bool_false(value):
    assert PyscesUtils.str2bool(value) is False


# ---------------------------------------------------------------------------
# TimerBox
# ---------------------------------------------------------------------------


@pytest.fixture
def clock(monkeypatch):
    """A fake clock for PyscesUtils only: ``clock.now`` is the current time."""
    fake = types.SimpleNamespace(now=1000.0)
    monkeypatch.setattr(
        PyscesUtils, 'time', types.SimpleNamespace(time=lambda: fake.now)
    )
    return fake


class TestTimerBox:
    def test_no_message_on_creation(self, capsys):
        PyscesUtils.TimerBox()
        assert capsys.readouterr().out == ''

    def test_normal_timer(self, clock):
        tb = PyscesUtils.TimerBox()
        tb.normal_timer('t')
        assert next(tb.t) == '0 min 0 sec'
        clock.now += 125.9
        assert next(tb.t) == '2 min 5 sec'

    def test_timers_are_independent(self, clock):
        tb = PyscesUtils.TimerBox()
        tb.normal_timer('a')
        clock.now += 60
        tb.normal_timer('b')
        clock.now += 30
        assert next(tb.a) == '1 min 30 sec'
        assert next(tb.b) == '0 min 30 sec'

    def test_step_timer(self, clock):
        tb = PyscesUtils.TimerBox()
        tb.step_timer('s', 10)
        assert tb.s_cstep == 0
        assert next(tb.s) == 'step 0 of 10 (0 min 0 sec)'
        tb.s_cstep += 3
        clock.now += 61
        assert next(tb.s) == 'step 3 of 10 (1 min 1 sec)'

    def test_reset_step(self):
        tb = PyscesUtils.TimerBox()
        tb.step_timer('s', 4.0)
        tb.s_cstep = 3
        tb.reset_step('s')
        assert tb.s_cstep == 0
        assert next(tb.s).startswith('step 0 of 4.0 ')

    def test_reset_step_of_normal_timer_is_ignored(self):
        tb = PyscesUtils.TimerBox()
        tb.normal_timer('t')
        tb.reset_step('t')
        assert not hasattr(tb, 't_cstep')

    def test_stop(self):
        tb = PyscesUtils.TimerBox()
        tb.normal_timer('t')
        tb.step_timer('s', 5)
        tb.stop('t')
        tb.stop('s')
        for name in ('t', 's', 's_cstep'):
            assert not hasattr(tb, name)

    def test_stop_unknown_timer(self):
        with pytest.raises(AttributeError):
            PyscesUtils.TimerBox().stop('nothing')

    def test_step_timer_argument_checks(self):
        tb = PyscesUtils.TimerBox()
        with pytest.raises(AssertionError, match='string'):
            tb.step_timer(1, 10)
        with pytest.raises(AssertionError, match='int or float'):
            tb.step_timer('s', '10')

    @pytest.mark.xfail(
        strict=True,
        raises=NameError,
        reason="normal_timer checks for Python 2 'unicode'",
    )
    def test_normal_timer_name_check(self):
        with pytest.raises(AssertionError):
            PyscesUtils.TimerBox().normal_timer(1)


# ---------------------------------------------------------------------------
# WriteOutput (pysces.write)
# ---------------------------------------------------------------------------


def test_write_is_writeoutput():
    assert isinstance(pysces.write, PyscesUtils.WriteOutput)


class TestExportLabelledArray:
    def test_content(self, tmp_path, capsys):
        fname = str(tmp_path / 'a.csv')
        pysces.write.exportLabelledArray(ARR, NAMES, fname)
        assert read(fname) == (
            'r1,1.000000,2.500000,0.000000\n'
            'r2,-3.250000,0.000000,12345.678901\n'
            '\n'
        )
        assert capsys.readouterr().out == 'exported to {}\n'.format(fname)

    def test_without_names(self, tmp_path):
        fname = str(tmp_path / 'a.csv')
        pysces.write.exportLabelledArray(ARR, None, fname)
        assert read(fname).splitlines()[0] == '1.000000,2.500000,0.000000'

    def test_separator_and_format(self, tmp_path):
        fname = str(tmp_path / 'a.txt')
        pysces.write.exportLabelledArray(ARR, NAMES, fname, sep='\t', sformat='%.2e')
        assert read(fname).splitlines()[1] == 'r2\t-3.25e+00\t1.00e-07\t1.23e+04'

    def test_roundtrip_many_rows(self, tmp_path):
        # more than 250 rows also runs the periodic flush
        arr = np.random.default_rng(1).uniform(-100, 100, (600, 4))
        names = ['row{}'.format(i) for i in range(600)]
        fname = str(tmp_path / 'big.csv')
        pysces.write.exportLabelledArray(arr, names, fname)
        labels = np.loadtxt(fname, delimiter=',', usecols=0, dtype=str)
        values = np.loadtxt(fname, delimiter=',', usecols=range(1, 5))
        assert list(labels) == names
        assert_allclose(values, arr, rtol=0, atol=5e-7)  # '%f': 6 decimals

    def test_names_mismatch(self, tmp_path):
        with pytest.raises(AssertionError, match='rows must equal number of names'):
            pysces.write.exportLabelledArray(ARR, ['r1'], str(tmp_path / 'a.csv'))


class TestExportLabelledArrayWithHeader:
    def test_content(self, tmp_path, capsys):
        fname = str(tmp_path / 'a.csv')
        pysces.write.exportLabelledArrayWithHeader(ARR, NAMES, HEADER, fname)
        assert read(fname) == (
            ' ,c1,c2,c3\n'
            'r1,1.000000,2.500000,0.000000\n'
            'r2,-3.250000,0.000000,12345.678901\n'
            '\n'
        )
        assert capsys.readouterr().out == 'exported to {}\n'.format(fname)

    def test_without_names(self, tmp_path):
        fname = str(tmp_path / 'a.csv')
        pysces.write.exportLabelledArrayWithHeader(ARR, None, HEADER, fname)
        assert read(fname).splitlines()[:2] == [
            'c1,c2,c3',
            '1.000000,2.500000,0.000000',
        ]

    def test_without_header(self, tmp_path):
        fname = str(tmp_path / 'a.csv')
        pysces.write.exportLabelledArrayWithHeader(ARR, NAMES, None, fname)
        assert read(fname).splitlines()[0] == 'r1,1.000000,2.500000,0.000000'

    def test_roundtrip(self, tmp_path):
        fname = str(tmp_path / 'a.txt')
        pysces.write.exportLabelledArrayWithHeader(
            ARR, NAMES, HEADER, fname, sep='\t', format='%.10g'
        )
        with open(fname) as f:
            assert f.readline().rstrip('\n').split('\t') == [' '] + HEADER
        values = np.loadtxt(fname, delimiter='\t', skiprows=1, usecols=(1, 2, 3))
        assert_allclose(values, ARR, rtol=1e-9)

    def test_names_mismatch(self, tmp_path):
        with pytest.raises(AssertionError, match='rows must equal number of names'):
            pysces.write.exportLabelledArrayWithHeader(
                ARR, ['r1'], HEADER, str(tmp_path / 'a.csv')
            )

    def test_header_mismatch(self, tmp_path):
        with pytest.raises(AssertionError, match='cols must equal number of header'):
            pysces.write.exportLabelledArrayWithHeader(
                ARR, NAMES, ['c1'], str(tmp_path / 'a.csv')
            )


# (method, arguments after arr, suffix, separator, first line)
CONVENIENCE = [
    ('exportArray2CSV', (), '.csv', ',', '1.000000,2.500000,0.000000'),
    ('exportArray2TXT', (), '.txt', '\t', '1.000000\t2.500000\t0.000000'),
    ('exportLabelledArray2CSV', (NAMES,), '.csv', ',', 'r1,1.000000,2.500000,0.000000'),
    (
        'exportLabelledArray2TXT',
        (NAMES,),
        '.txt',
        '\t',
        'r1\t1.000000\t2.500000\t0.000000',
    ),
    ('exportLabelledArrayWithHeader2CSV', (NAMES, HEADER), '.csv', ',', ' ,c1,c2,c3'),
    (
        'exportLabelledArrayWithHeader2TXT',
        (NAMES, HEADER),
        '.txt',
        '\t',
        ' \tc1\tc2\tc3',
    ),
]


@pytest.mark.parametrize(
    'method, args, suffix, sep, first',
    CONVENIENCE,
    ids=[c[0] for c in CONVENIENCE],
)
def test_convenience_exports(tmp_path, method, args, suffix, sep, first):
    base = str(tmp_path / 'out')
    getattr(pysces.write, method)(ARR, *args, base)
    lines = read(base + suffix).splitlines()
    assert lines[0] == first
    assert lines[-2].endswith(sep.join(['-3.250000', '0.000000', '12345.678901']))
    assert lines[-1] == ''


# bug 2: numpy-array names/header (user decision 2026-12-06: accept them)
@pytest.mark.xfail(strict=True, raises=ValueError, reason='names != None on an array')
@pytest.mark.parametrize('array_arg', ['names', 'header'])
def test_numpy_names_and_header(tmp_path, array_arg):
    expected, actual = str(tmp_path / 'list.csv'), str(tmp_path / 'array.csv')
    pysces.write.exportLabelledArrayWithHeader(ARR, NAMES, HEADER, expected)
    names = np.array(NAMES) if array_arg == 'names' else NAMES
    header = np.array(HEADER) if array_arg == 'header' else HEADER
    pysces.write.exportLabelledArrayWithHeader(ARR, names, header, actual)
    assert read(actual) == read(expected)


# bug 3: 1-D arrays (user decision 2026-12-06: a single column, like savetxt)
@pytest.mark.xfail(
    strict=True, raises=IndexError, reason='1-D arrays are not supported'
)
@pytest.mark.parametrize('names', [None, ['a', 'b']], ids=['plain', 'labelled'])
def test_1d_array_is_a_column(tmp_path, names):
    fname = str(tmp_path / 'v.csv')
    pysces.write.exportLabelledArray(np.array([1.0, 2.5]), names, fname)
    expected = ['1.000000', '2.500000']
    if names:
        expected = ['a,1.000000', 'b,2.500000']
    assert read(fname).splitlines()[:2] == expected


class TestExportLabelledLinkedList:
    DATA = [[1, 0.0, 'x'], [2.5, 'y', 0]]

    def test_content(self, tmp_path, capsys):
        fname = str(tmp_path / 'l.csv')
        pysces.write.exportLabelledLinkedList(self.DATA, fname, names=['a', 'b'])
        # zeros are written as 0.0, everything else with the format ('%s')
        assert read(fname) == 'a,1,0.0,x\nb,2.5,y,0.0\n'
        assert capsys.readouterr().out == 'exported to {}\n'.format(fname)

    def test_without_names_and_format(self, tmp_path):
        fname = str(tmp_path / 'l.txt')
        pysces.write.exportLabelledLinkedList(
            [[1.5, 2.25]], fname, sep='\t', format='%.1f'
        )
        assert read(fname) == '1.5\t2.2\n'

    def test_append(self, tmp_path, capsys):
        fname = str(tmp_path / 'l.csv')
        pysces.write.exportLabelledLinkedList(self.DATA, fname)
        capsys.readouterr()
        pysces.write.exportLabelledLinkedList([[3, 4]], fname, appendlist=True)
        assert read(fname).splitlines() == ['1,0.0,x', '2.5,y,0.0', '3,4']
        assert capsys.readouterr().out == ''  # no message when appending

    def test_many_rows(self, tmp_path):
        data = [[i, i + 0.5] for i in range(1, 601)]
        fname = str(tmp_path / 'l.csv')
        pysces.write.exportLabelledLinkedList(data, fname)
        assert_allclose(np.loadtxt(fname, delimiter=','), data)

    def test_unencodable_text(self, tmp_path, monkeypatch):
        # text the file encoding can't hold is written as 'uError'
        real_open = open
        monkeypatch.setattr(
            PyscesUtils,
            'open',
            lambda f, mode: real_open(f, mode, encoding='ascii'),
            raising=False,
        )
        fname = str(tmp_path / 'l.csv')
        pysces.write.exportLabelledLinkedList([['café', 1], [2, 'é']], fname)
        assert read(fname) == 'uError,1\n2,uError\n'

    def test_names_mismatch(self, tmp_path):
        with pytest.raises(AssertionError, match='rows must equal number of names'):
            pysces.write.exportLabelledLinkedList(
                self.DATA, str(tmp_path / 'l.csv'), names=['a']
            )
