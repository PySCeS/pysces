"""
Low-level matrix helpers in ``PyscesStoich.MathArrayFunc``.

Ported from ``PyscesTest.PyscesBasicTest``.
"""

import pytest
from numpy import array
from numpy.testing import assert_array_equal

from pysces import PyscesStoich

pytestmark = pytest.mark.basic


@pytest.fixture(scope='module')
def math_array():
    return PyscesStoich.MathArrayFunc()


@pytest.mark.parametrize('dtype', ['d', 'D'], ids=['real', 'complex'])
def test_swaprow(math_array, dtype):
    arr = array([[1, 2, 3], [4, 5, 6], [7, 8, 9]], dtype)
    karr = array([[7, 8, 9], [4, 5, 6], [1, 2, 3]], dtype)
    swap = math_array.SwapRowd if dtype == 'd' else math_array.SwapRowz
    assert_array_equal(swap(arr, 0, 2), karr)


@pytest.mark.parametrize('dtype', ['d', 'D'], ids=['real', 'complex'])
def test_swapcol(math_array, dtype):
    arr = array([[1, 2, 3], [4, 5, 6], [7, 8, 9]], dtype)
    karr = array([[3, 2, 1], [6, 5, 4], [9, 8, 7]], dtype)
    swap = math_array.SwapCold if dtype == 'd' else math_array.SwapColz
    assert_array_equal(swap(arr, 0, 2), karr)


def test_matrixfloatfix(math_array):
    arr = array([[1.0e-15, 2, 3], [4, -0.0, 6], [7, 8, 1.0e-15]])
    karr = array([[0.0, 2, 3], [4, 0.0, 6], [7, 8, 0.0]])
    math_array.MatrixFloatFix(arr, val=1.0e-13)
    assert_array_equal(arr, karr)
