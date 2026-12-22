#
#  Copyright (C) 2021, 2023
#  Smithsonian Astrophysical Observatory
#
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License along
#  with this program; if not, write to the Free Software Foundation, Inc.,
#  51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
#

"""Basic tests of sherpa.utils._psf"""

import numpy as np

import pytest

from sherpa.models.basic import Gauss1D, StepLo1D
from sherpa.utils import _psf


def test_exports():
    expected = ['extract_kernel', 'get_padsize', 'normalize',
                'pad_bounding_box', 'pad_data', 'set_origin',
                'tcdData', 'unpad_data']

    assert sorted(_psf.__all__) == expected
    assert all(hasattr(_psf, name) for name in expected)


def test_create_tcdData():
    """Check we get an object with the expected methods"""

    expected = ['clear_kernel_fft', 'convolve']

    out = _psf.tcdData()
    found = [n for n in dir(out) if not n.startswith('_')]

    assert found == expected


def test_tcdData_convolve_error1():

    out = _psf.tcdData()
    data = [1, 2, 3]
    kernel = [1, 2, 2, 1]
    with pytest.raises(TypeError,
                       match="^input array sizes do not match, dims_src: 1 vs dims_kern: 2$"):
        out.convolve(data, kernel, [3], [2, 2], [0])


@pytest.mark.parametrize('center', [[0], 0])
def test_tcdData_convolve_error2(center):

    out = _psf.tcdData()
    data = [1, 2, 3, 4]
    kernel = [1, 2, 2, 1]
    with pytest.raises(TypeError,
                       match="^input array sizes do not match, dims_kern: 2 vs center: 1$"):
        out.convolve(data, kernel, [2, 2], [2, 2], center)


def test_tcdData_convolve_error3():

    out = _psf.tcdData()
    data = [1, 2, 3]
    kernel = [1, 2, 2, 1]
    with pytest.raises(TypeError,
                       match="^input array sizes do not match dimensions, source size: 3 vs source dim: 4$"):
        out.convolve(data, kernel, [2, 2], [2, 2], [0, 0])


def test_tcdData_convolve_error4():

    out = _psf.tcdData()
    data = [1, 2, 3, 2]
    kernel = [1, 2, 2]
    with pytest.raises(TypeError,
                       match="^input array sizes do not match dimensions, kernel size: 3 vs kernel dim: 4$"):
        out.convolve(data, kernel, [2, 2], [2, 2], [0, 0])


def test_tcdData_convolve_error_3d():

    out = _psf.tcdData()
    data = [1, 2, 3, 4, 5, 6, 7, 8]
    kernel = [1, 2, 2, 1]
    with pytest.raises(TypeError,
                       match="^Padding dimension not supported$"):
        out.convolve(data, kernel, [2, 2, 2], [2, 2, 1], [0, 0, 0])


@pytest.mark.parametrize('actual,expected',
                         [(-1, 2), (0, 2), (1, 2), (2, 2), (3, 3), (6, 6),
                          (7, 8), (32000, 32000), (32399, 32400),
                          (32400, 32400)])
def test_get_padsize(actual, expected):
    """These are taken from the hard-coded table, so will need updating
    wenever we update it in the code.
    """

    got = _psf.get_padsize(actual)
    assert got == expected


def test_get_padsize_too_large():
    """Pick one larger than the current maximum"""

    with pytest.raises(TypeError,
                       match="^Padding dimension length 32401 not supported$"):
        _psf.get_padsize(32401)


def test_pad_data_basic():
    """Not 100% sure what it's meant to do but check something."""

    out = _psf.pad_data([1, 2, 3, 4, 5, 6, 7], [7], [10])
    assert len(out) == 10
    assert isinstance(out, np.ndarray)
    assert out == pytest.approx([1, 2, 3, 4, 5, 6, 7, 0, 0, 0])


def test_unpad_data_basic():
    """Not 100% sure what it's meant to do but check something.

    Check we can "invert" pad_data
    """

    out = _psf.unpad_data([1, 2, 3, 4, 5, 6, 7, 0, 0, 0], [10], [7])
    assert len(out) == 7
    assert isinstance(out, np.ndarray)
    assert out == pytest.approx([1, 2, 3, 4, 5, 6, 7])


@pytest.mark.parametrize('func,i,j',
                         [(_psf.pad_data, 1, 2),
                          (_psf.unpad_data, 2, 1)])
def test_xpad_data_error1(func, i, j):

    with pytest.raises(TypeError,
                       match=f"^input array sizes do not match, shape: {i} vs padshape: {j}$"):
        func([1, 2, 3], [3], [1, 3])


@pytest.mark.parametrize('func,i',
                         [(_psf.pad_data, 0),
                          (_psf.unpad_data, 1)])
def test_xpad_data_error2(func, i):

    with pytest.raises(TypeError,
                       match=fr"^pad size is smaller than data shape, padshape\[{i}\]: 1 < shape\[{i}\]: 3$"):
        func([1, 2, 3], [3, 1], [1, 3])


def test_pad_data_error3():

    with pytest.raises(TypeError,
                       match="^input array sizes do not match dimensions, kernel size: 3 vs kernel dim: 2$"):
        _psf.pad_data([1, 2, 3], [2], [3])


def test_unpad_data_error3():

    with pytest.raises(TypeError,
                       match="^input array sizes do not match dimensions, kernel size: 3 vs kernel dim: 4$"):
        _psf.unpad_data([1, 2, 3], [4], [3])


@pytest.mark.parametrize('func', [_psf.pad_data, _psf.unpad_data])
def test_xpad_data_error4(func):

    if func.__name__ == 'pad_data':
        emsg = 'Padding dimension not supported'
    else:
        emsg = 'unpadding kernel failed: dimension 3 unsupported'

    with pytest.raises(TypeError,
                       match=f"^{emsg}$"):
        func([1, 2, 3, 4, 5, 6, 7, 8], [2, 2, 2], [2, 2, 2])


@pytest.mark.parametrize('flags,expected',
                         [([True] * 4, [1, 2, 3, 4]),
                          ([True] * 10, [1, 2, 3, 4, 0, 0, 0, 0, 0, 0]),
                          ([True, True, False, False], [1, 2, 0, 0]),
                          ([True, False, False, True], [1, 0, 0, 2]),
                          ([True, False, False, True, False, False, False],
                           [1, 0, 0, 2, 0, 0, 0]),
                          ([True, False, False, True, False, True, False, True, False, False],
                           [1, 0, 0, 2, 0, 3, 0, 4, 0, 0])
                          ])
def test_pad_bounding_box_basic(flags, expected):
    """Not 100% sure what it's meant to do."""

    out = _psf.pad_bounding_box([1, 2, 3, 4], flags)
    assert out == pytest.approx(expected)


def test_pad_bounding_box_error():

    with pytest.raises(TypeError,
                       match="^kernel size: 5 is > than mask size: 4$"):
        _psf.pad_bounding_box([1, 2, 3, 4, 5],
                              [4, 3, 0, 1])


def test_convolve_simple_1d():
    """Very-low-level test"""

    data = np.asarray([0, 0, 0, 1, 2, 4, 3, 0, 0, 1, 0])
    kernel = np.asarray([2, 4, 1])

    tcd = _psf.tcdData()
    out = tcd.convolve(data, kernel, data.shape, kernel.shape, [0])

    # As the kernel is not normalized, we know the output is larger than
    # the input: data.sum() == 11, kernel.sum() == 7. This isn't
    # really needed given the check against np.convolve, but keep
    # in as a check.
    #
    assert out.sum() == pytest.approx(11 * 7)

    # the convolution doesn't quite match numpy.convolve
    expected = np.convolve(data, kernel, mode='same')
    expected = np.roll(expected, 1)
    assert out == pytest.approx(expected)

    # and now with the kernel internally stored
    out2 = tcd.convolve(data, kernel, data.shape, kernel.shape, [0])
    assert out2 == pytest.approx(out)


def test_convolve_combined_1d():
    """Try to replicate the logic of test_psf1d_step_v2
    from sherpa/tests/test_instrument.py
    """

    smdl = StepLo1D()
    smdl.xcut = 100
    smdl.ampl = 10

    gsmooth = Gauss1D()

    x = np.arange(0, 200, 0.5)

    data = smdl(x)
    kernel = gsmooth(x)
    kernel /= kernel.sum()

    tcd = _psf.tcdData()
    y = tcd.convolve(data, kernel, data.shape, kernel.shape, [0])

    # So the output is not easy to describe analytically, hence
    # we just check parts of it.
    #
    assert y[(x >= 19.5) & (x <= 100)] == pytest.approx([10] * 162, abs=1e-4)
    assert y[x >= 119] == pytest.approx([0] * 162, abs=1e-4)

    # check that the x <= 19 values are in ascending order
    y1 = y[x <= 19]
    assert (y1[1:] > y1[:-1]).all()

    # and now with the kernel internally stored
    y2 = tcd.convolve(data, kernel, data.shape, kernel.shape, [0])
    assert y2 == pytest.approx(y)


@pytest.mark.parametrize(
    "data,kernel,origin,expected",
    [([1, 0, 0, 0, 0], [1, 2, 3], 0, [1, 2, 3, 0, 0]),
     ([1, 0, 0, 0, 0], [1, 2, 3], 1, [2, 3, 0, 0, 1]),
     ([1, 0, 0, 0, 0], [1, 2, 3], -1, [3, 0, 0, 1, 2]),
     ([1, 0], [1, 2, 3, 4], 1, [2, 3, 4, 1]),
     ([0.25, -1.5, 2.25, 0.5], [0.5, -0.25], 0,
      [0, -0.8125, 1.5, -0.3125])])
def test_convolve_origins_and_shape(data, kernel, origin, expected):
    """Test convolution with different origins and shapes.

    The expected results are calculated from the legacy tcd library.
    """
    out = _psf.tcdData().convolve(data, kernel, len(data), len(kernel), origin)
    assert out == pytest.approx(expected, abs=1e-12)


def test_convolve_2d_padded_non_square():
    """Test convolution with a 2D non-square kernel and data.
    The data is 3x7, the kernel is 2x2. The output is padded to 3x8, then cropped to 3x7.
    """
    # The 7-pixel x axis is padded to 8, then the output is cropped.
    data = np.arange(21, dtype=float).reshape(3, 7)
    kernel = np.array([[1, 2], [3, 4]])
    expected = np.zeros((3, 8))
    for y in range(3):
        for x in range(8):
            for ky in range(2):
                for kx in range(2):
                    sx = (x - kx + 1) % 8
                    sy = (y - ky) % 3
                    if sx < 7:
                        expected[y, x] += kernel[ky, kx] * data[sy, sx]

    out = _psf.tcdData().convolve(data.ravel(), kernel.ravel(),
                                  [7, 3], [2, 2], [1, 0])
    assert out == pytest.approx(expected[:, :7].ravel(), abs=1e-12)


def test_convolve_kernel_cache():
    """Test that the kernel cache is used and cleared correctly.
    """
    obj = _psf.tcdData()
    data = [1, 0, 0, 0, 0]
    first = obj.convolve(data, [1, 2, 3], [5], [3], [0])
    cached = obj.convolve(data, [9, 8, 7], [5], [3], [1])
    assert cached == pytest.approx(first, abs=1e-12)
    obj.clear_kernel_fft()
    updated = obj.convolve(data, [9, 8, 7], [5], [3], [1])
    assert updated == pytest.approx([8, 7, 0, 0, 9], abs=1e-12)


@pytest.mark.parametrize(
    "dims,new,center,radial,kernel,width,expected,lo,hi",
    [([5], [4], [2], 1, None, 1, [4, 5, 1, 2], [-2], [2]),
     ([4, 3], [3, 2], [0, 0], 0, None, 1,
      [1, 2, 3, 5, 6, 7], [0, 0], [2, 2]),
     ([4, 3], [3, 2], [-1, -1], 0, None, 1,
      [12, 9, 10, 4, 1, 2], [-1, -1], [1, 1]),
     ([5], [9], [2], 0, None, 1, [1, 2, 3, 4, 5], [0], [5]),
     ([5], [4], [2.0], 1, [0.125, 0.25, 0.5, 1.25, 2.5], 0.5,
      [1.25, 2.5, 0.125, 0.25], [-2], [2])])
def test_extract_kernel(dims, new, center, radial, kernel, width, expected, lo, hi):
    """Test the extract_kernel function with different inputs.

    The goal is to have this as regression test. It reproduces
    the output of the legacy tcd library.
    """
    if kernel is None:
        kernel = np.arange(1, np.prod(dims) + 1, dtype=float)
    newdims = np.array(new)
    out, shape, frac, xlo, xhi = _psf.extract_kernel(
        kernel, dims, newdims, center, np.zeros(len(dims)),
        (np.array(dims) - 1) * width, np.full(len(dims), width), radial)
    assert out == pytest.approx(expected)
    assert shape == pytest.approx(np.minimum(new, dims))
    assert newdims == pytest.approx(shape)
    assert frac == pytest.approx(sum(expected))
    assert xlo == pytest.approx(lo)
    assert xhi == pytest.approx(hi)


def test_normalize_mutates_and_preserves_zero_sum():
    """Test that the normalize function mutates the input array and preserves zero-sum arrays."""
    values = np.array([2., 3.])
    result = _psf.normalize(values)
    assert np.shares_memory(result, values)
    assert values == pytest.approx([0.4, 0.6])
    assert _psf.normalize([1., -1.]) == pytest.approx([1., -1.])


@pytest.mark.parametrize("dims,maximum,expected",
                         [([4], -1, [1]), ([5], -1, [2]),
                          ([4, 3], -1, [1, 1]),
                          ([4, 3], 99, [3, 1])])
def test_origin_selection(dims, maximum, expected):
    """This is a regression test for the origin selection logic
    in the legacy tcd library. It checks that the set_origin function
    returns the expected origin for given dimensions and maximum values.
    """
    assert _psf.set_origin(dims, maximum) == pytest.approx(expected)
