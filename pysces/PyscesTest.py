"""
PySCeS - Python Simulator for Cellular Systems (http://sourceforge.net)

Copyright (C) 2004-2025 B.G. Olivier, J.M. Rohwer, J.-H.S Hofmeyr all rights reserved,

Brett G. Olivier (bgoli@users.sourceforge.net)
Triple-J Group for Molecular Cell Physiology
Stellenbosch University, South Africa.

Permission to use, modify, and distribute this software is given under the
terms of the PySceS (BSD style) license. See LICENSE.txt that came with
this distribution for specifics.

NO WARRANTY IS EXPRESSED OR IMPLIED.  USE AT YOUR OWN RISK.
Brett G. Olivier
"""

__doc__ = """PySCeS test runner: runs the pytest suite in pysces/tests"""

import os
import shlex

# test level -> pytest marker expression ('' = run everything). Tests that
# need the Fortran extensions are marked 'external'; level 2 excludes them
# explicitly, because a module-wide 'model' mark also applies to them.
_LEVEL_MARKERS = {
    1: 'basic',
    2: '(basic or model) and not external',
    3: 'basic or model or external',
    4: '',
}


def test(lvl=2, std2file=False, args=None):
    """
    Run the PySCeS test suite with pytest.

    Arguments:

    - *lvl* [default=2]: test level; each level includes the ones below it

      1. basic: low-level numerical algorithms
      2. model: model-based tests (steady state, MCA, scans)
      3. external: Fortran extensions (NLEQ2, PITCON)
      4. everything, including tests that need optional dependencies
         (libsbml, assimulo); these are skipped if not installed

    - *std2file* [default=False]: also write the results to
      ``pysces_test_results.xml`` (JUnit XML) in the current directory
    - *args* [default=None]: extra pytest command line arguments, as a list
      or a string, e.g. ``args='-k elas'`` or ``args=['-x', '-v']``. These
      come last, so they can override the defaults (e.g. a custom ``-m``).

    Returns 0 if all selected tests pass. Raises RuntimeError otherwise
    (including when no tests were selected), so that ``python -c "import
    pysces; pysces.test(3)"`` exits with a non-zero status on failure.

    Requires pytest (``pip install "pysces[test]"``).
    """
    try:
        import pytest
    except ImportError:
        raise ImportError(
            'Running the PySCeS test suite requires pytest: '
            'pip install "pysces[test]" (or: conda install pytest)'
        ) from None

    from . import tests

    lvl = max(1, min(int(lvl), 4))
    argv = [os.path.dirname(tests.__file__), '-p', 'no:cacheprovider', '-ra']
    if _LEVEL_MARKERS[lvl]:
        argv += ['-m', _LEVEL_MARKERS[lvl]]
    if std2file:
        argv.append(
            '--junitxml=' + os.path.join(os.getcwd(), 'pysces_test_results.xml')
        )
    if args:
        argv += shlex.split(args) if isinstance(args, str) else list(args)

    exit_code = pytest.main(argv)
    if exit_code != 0:
        raise RuntimeError(
            'PySCeS test suite did not pass (pytest exit code {}: {})'.format(
                int(exit_code), getattr(exit_code, 'name', 'see output above')
            )
        )
    return 0
