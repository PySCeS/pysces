"""
Reference checks for the numerical back-ends PySCeS builds on: SciPy's
``fsolve``/``odeint`` and the Fortran PITCON continuation extension.

Ported from ``PyscesTest.PyscesBasicTest`` (FSOLVE/ODEINT) and
``PyscesTest.PyscesExternalTest.test_PITCON1``.
"""

import pytest
from numpy import array, zeros
from numpy.testing import assert_array_almost_equal
from scipy.integrate import odeint
from scipy.optimize import fsolve

import pysces

TIMES = array([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10])


def _linear1_rhs(s):
    return array(
        [
            100.0 - 6.0 * s[0] + s[1],
            5.0 * s[0] - 4.0 * s[1] + s[2],
            3.0 * s[1] - 3.0 * s[2] + 1.0,
        ]
    )


@pytest.mark.basic
def test_fsolve_linear():
    res = fsolve(_linear1_rhs, [1.0, 1.0, 1.0])
    known = [23.1025641, 38.61538462, 38.94871795]
    assert_array_almost_equal(res, known)


@pytest.mark.basic
def test_odeint_linear():
    sim_res = odeint(lambda s, t: _linear1_rhs(s), [1.0, 1.0, 1.0], TIMES)
    known = array(
        [
            [1.0, 1.0, 1.0],
            [20.70698909, 27.55450322, 20.9819434],
            [22.4418045, 35.47695146, 33.60751644],
            [22.91227529, 37.71013683, 37.40388317],
            [23.04761842, 38.35410015, 38.50268374],
            [23.08668173, 38.53997688, 38.81993704],
            [23.09809306, 38.59337738, 38.91160251],
            [23.10124276, 38.60909619, 38.93798616],
            [23.10217397, 38.61358525, 38.94561234],
            [23.10245088, 38.61486396, 38.94781836],
            [23.10253812, 38.61526501, 38.94851136],
        ]
    )
    assert_array_almost_equal(sim_res, known, 3)


@pytest.mark.basic
def test_odeint_moiety():
    """This set of ODEs is numerically unstable; only the tail is compared."""
    ds = zeros((3), 'd')

    def moibranch_ode(s, t):
        # NB: overwrites s[2] in place, exactly as the original test did
        s[2] = 1.0 - s[1]
        ds[0] = s[1] / (2.0 + 2.0 * s[1]) - 2.0 * s[0] / (1.0 + s[0])
        ds[1] = 10.0 * s[2] / (2.0 + 2.0 * s[2]) - s[1] / (2.0 + 2.0 * s[1])
        ds[2] = s[1] / (2.0 + 2.0 * s[1]) - 10.0 * s[2] / (2.0 + 2.0 * s[2])
        return ds

    sim_res = odeint(moibranch_ode, [0.7, 1.0, 0.3], TIMES)
    known_tail = array(
        [
            [0.13875741, 0.94882111, 0.05117889],
            [0.1386223, 0.94882133, 0.05117867],
            [0.1385936, 0.94882134, 0.05117866],
            [0.13858742, 0.94882133, 0.05117867],
            [0.13858601, 0.94882133, 0.05117867],
        ]
    )
    assert_array_almost_equal(sim_res[-5:, :], known_tail, 3)


@pytest.mark.external
@pytest.mark.skipif(not pysces.pitcon_switch, reason='PITCON extension not available')
def test_pitcon_freudenstein_roth():
    """PCPRB1.FOR: the Freudenstein-Roth function.

    Limit points in the first variable occur at
    (14.28309, -1.741377, 0.2585779) and (61.66936, 1.983801, -0.6638797).
    """
    from pysces import pitcon

    FX = zeros((3), 'd')

    def fx(X):
        FX[0] = X[0] - ((X[1] - 5.0) * X[1] + 2.0) * X[1] - 13.0 + 34.0 * (X[2] - 1.0)
        FX[1] = X[0] + ((X[1] + 1.0) * X[1] - 14.0) * X[1] - 29.0 + 10.0 * (X[2] - 1.0)
        return FX

    def fjac(s):
        return

    parm = 3
    iwork = zeros((30 + parm), 'i')
    rwork = zeros((30 + (6 * parm) * parm), 'd')
    ipar = zeros((parm), 'i')
    fpar = zeros((parm), 'd')
    xr = array([15.0, -2.0, 0.0])

    iwork[:17] = [0, 2, 0, 0, 0, 1, 0, 6, 2, 0, 0, 0, 30, len(iwork),
                  30 + 4 * parm, len(rwork), 20]  # fmt: skip
    rwork[:8] = [0.00001, 0.00001, 0.01, 20.0, 0.3, 1.0, 1.0, 0.0]
    rwork[19] = 3.0

    output = []
    limits = []
    for _ in range(10):
        ierror, iwork, rwork, xrout = pitcon.pitcon1(
            fjac, fpar, fx, ipar, iwork, rwork, xr
        )
        if iwork[0] == 4:
            limits.append(xrout)
        output.append(xrout)

    assert len(limits) >= 2, f'expected 2 limit points, found {len(limits)}'
    assert_array_almost_equal(limits[0], [14.28309125, -1.74137688, 0.25857788], 4)
    assert_array_almost_equal(limits[1], [61.66936258, 1.98380112, -0.66387974], 4)
    assert_array_almost_equal(
        output[6], [4.48781323e001, 4.87659925e-001, 5.95322940e-002], 4
    )
