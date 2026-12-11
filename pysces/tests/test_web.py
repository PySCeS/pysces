"""
Tests for ``PyscesWeb.PyscesHTML``, available as ``pysces.html``: an HTML page
header/footer and ``par``/``h1``/``h2``/``h3`` elements with line wrapping.

``PyscesWeb.PyscesSMTP`` is not tested: it is dead code on the removal list.

Known bugs (strict xfails until fixed):

- ``par``/``h1``/``h2``/``h3`` cannot write to a file: they check
  ``type(File) == file`` (Python 2), which raises ``NameError``; only
  ``txtout=1`` works.
- ``align='r'`` gives ``align="r"`` instead of ``"right"``.
- ``h1``/``h2``/``h3`` print a stray character whenever a line wraps.
"""

import io

import pytest

import pysces
from pysces import PyscesWeb
from pysces.version import __version__

pytestmark = pytest.mark.basic

TAGS = ['par', 'h1', 'h2', 'h3']
HTML_TAG = {'par': 'p', 'h1': 'h1', 'h2': 'h2', 'h3': 'h3'}

# wraps after 75 characters at the next space: 15 words, then the long word
LONG = 'word ' * 20 + 'x' * 90 + ' end, more.'
LONG_WRAPPED = 'word ' * 15 + '\n ' + 'word ' * 5 + 'x' * 90 + ' \n end, more.'
# ... or at the next comma or full stop
COMMA = 'a' * 80 + ',b'
COMMA_WRAPPED = 'a' * 80 + ',\n b'

FILE_BUG = pytest.mark.xfail(
    strict=True, reason="bug: type(File) == file raises NameError (Python 2)"
)


@pytest.fixture
def html():
    return PyscesWeb.PyscesHTML()


@pytest.fixture
def fixed_clock(monkeypatch):
    monkeypatch.setattr(PyscesWeb, 'strftime', lambda fmt: '<%s>' % fmt)


def _element(tag, text, align):
    return '\n<{0} align="{1}">{2}\n</{0}>\n'.format(HTML_TAG[tag], align, text)


def test_pysces_html_is_a_pysceshtml():
    assert isinstance(pysces.html, PyscesWeb.PyscesHTML)


class TestPage:
    def test_header(self, html, fixed_clock):
        f = io.StringIO()
        assert html.HTML_header(f) is f
        assert f.getvalue() == (
            '\n'
            '<!DOCTYPE HTML PUBLIC "-//W3C//DTD HTML 4.01 Transitional//EN">\n'
            '<html>\n'
            '<head>\n'
            '<title>PySCeS data generated at <%H:%M:%S (%Z)></title>\n'
            '<meta http-equiv="Content-Type" content="text/html; charset=iso-8859-1">\n'
            '</head>\n'
            '<body>\n\n'
            '<h4><a href="http://pysces.sourceforge.net">PySCeS</a></h4>\n\n'
            '<!-- PySCeS data generated at <%H:%M:%S>-->\n\n'
        )

    def test_footer(self, html, fixed_clock, monkeypatch):
        monkeypatch.setattr(PyscesWeb, 'getuser', lambda: 'alice')
        f = io.StringIO()
        assert html.HTML_footer(f) is f
        assert f.getvalue() == (
            '\n<p><a href="http://pysces.sourceforge.net"><font size="3">PySCeS '
            + __version__
            + '</font></a><font size="2"> output\n generated at <%H:%M:%S> by '
            '<i>alice</i>)</font></p>\n'
            '</body>\n'
            '</html>\n\n'
        )

    def test_footer_without_user_name(self, html, monkeypatch):
        def no_user():
            raise OSError('no user name')

        monkeypatch.setattr(PyscesWeb, 'getuser', no_user)
        f = io.StringIO()
        html.HTML_footer(f)
        assert '<i>PySCeS</i>' in f.getvalue()

    def test_page_to_real_file(self, html, tmp_path):
        path = tmp_path / 'page.html'
        with open(path, 'w') as f:
            html.HTML_header(f)
            f.write(html.par('body text', txtout=1))
            html.HTML_footer(f)
        text = path.read_text()
        assert text.lstrip().startswith('<!DOCTYPE HTML')
        assert text.rstrip().endswith('</html>')
        assert '<p align="left">body text' in text


class TestElements:
    @pytest.mark.parametrize('tag', TAGS)
    @pytest.mark.parametrize(
        'align, expected', [('l', 'left'), ('c', 'center'), ('x', ''), ('', '')]
    )
    def test_align(self, html, tag, align, expected):
        out = getattr(html, tag)('hello', align=align, txtout=1)
        assert out == _element(tag, 'hello', expected)

    @pytest.mark.parametrize('tag', TAGS)
    def test_default_align_is_left(self, html, tag):
        assert getattr(html, tag)('hello', txtout=1) == _element(tag, 'hello', 'left')

    @pytest.mark.xfail(strict=True, reason="bug: align == 'right' instead of =")
    @pytest.mark.parametrize('tag', TAGS)
    def test_align_right(self, html, tag):
        out = getattr(html, tag)('hello', align='r', txtout=1)
        assert out == _element(tag, 'hello', 'right')

    @pytest.mark.parametrize(
        'text, wrapped', [(LONG, LONG_WRAPPED), (COMMA, COMMA_WRAPPED)]
    )
    @pytest.mark.parametrize('tag', ['par', 'h1', 'h2'])
    def test_wrapping(self, html, tag, text, wrapped):
        assert getattr(html, tag)(text, txtout=1) == _element(tag, wrapped, 'left')

    @pytest.mark.parametrize(
        'text, wrapped', [(LONG, LONG_WRAPPED), (COMMA, COMMA_WRAPPED)]
    )
    def test_wrapping_h3(self, html, text, wrapped):
        # h3 breaks lines with '\n' instead of '\n ': compare the stripped lines
        out = html.h3(text, txtout=1)
        expected = _element('h3', wrapped, 'left')
        assert [l.strip() for l in out.split('\n')] == [
            l.strip() for l in expected.split('\n')
        ]

    def test_short_text_is_not_wrapped(self, html):
        text = 'y' * 75
        assert html.par(text, txtout=1) == _element('par', text, 'left')

    def test_par_prints_nothing(self, html, capsys):
        html.par(LONG, txtout=1)
        assert capsys.readouterr().out == ''

    @pytest.mark.xfail(strict=True, reason='bug: debug print when a line wraps')
    @pytest.mark.parametrize('tag', ['h1', 'h2', 'h3'])
    def test_headings_print_nothing(self, html, capsys, tag):
        getattr(html, tag)(LONG, txtout=1)
        assert capsys.readouterr().out == ''


class TestWriteToFile:
    @FILE_BUG
    @pytest.mark.parametrize('tag', TAGS)
    def test_write_to_stringio(self, html, tag):
        f = io.StringIO()
        assert getattr(html, tag)('hello', f, align='c') is None
        assert f.getvalue() == _element(tag, 'hello', 'center')

    @FILE_BUG
    @pytest.mark.parametrize('tag', TAGS)
    def test_write_to_real_file(self, html, tag, tmp_path):
        path = tmp_path / 'out.html'
        with open(path, 'w') as f:
            getattr(html, tag)(LONG, f)
        assert path.read_text() == getattr(html, tag)(LONG, txtout=1)

    @FILE_BUG
    @pytest.mark.parametrize('tag', TAGS)
    def test_without_file_is_a_clear_error(self, html, tag):
        with pytest.raises((AssertionError, TypeError), match='file'):
            getattr(html, tag)('hello')
