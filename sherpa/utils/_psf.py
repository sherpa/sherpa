#
#  Copyright (C) 2026
#  MIT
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

"""Low-level PSF array operations based on legacy TCD library."""

import bisect
import operator

import numpy as np

__all__ = ('extract_kernel', 'get_padsize', 'normalize', 'pad_bounding_box',
           'pad_data', 'set_origin', 'tcdData', 'unpad_data')

PAD_SIZES = sorted({2**a * 3**b * 5**c
                    for a in range(16) for b in range(11) for c in range(7)
                    if 2 <= 2**a * 3**b * 5**c <= 32400})


def as_array(value, dtype):
    """Convert a scalar or 1D input to a writable contiguous array.

    Parameters
    ----------
    value : scalar or array-like
        The input values.
    dtype : numpy dtype
        The requested element type.

    Returns
    -------
    array : ndarray
        The converted array.
    """
    out = np.require(value, dtype=dtype, requirements=['C', 'W'])
    if out.ndim > 1:
        raise TypeError("array must have 0 or 1 dimensions")
    return out


def check_same_size(size1, size2, name1, name2, suffix=""):
    """Check that two sizes agree.

    Parameters
    ----------
    size1, size2 : int
        The sizes to compare.
    name1, name2 : str
        Names used in the error message.
    suffix : str, optional
        Additional context for the error message.

    Raises
    ------
    TypeError
        If the sizes differ.
    """
    if size1 != size2:
        raise TypeError(f"input array sizes do not match{suffix}, "
                        f"{name1}: {size1} vs {name2}: {size2}")


def get_padsize(size):
    """Find the supported FFT padding size at least as large as `size`.

    Parameters
    ----------
    size : int
        The requested minimum length.

    Returns
    -------
    padded : int
        The selected length.
    """
    size = operator.index(size)
    if size > 32400:
        raise TypeError(f"Padding dimension length {size} not supported")
    return PAD_SIZES[bisect.bisect_left(PAD_SIZES, max(size, 2))]


def validate_shapes(shape, padshape):
    """Convert and check the original and padded shapes.

    Parameters
    ----------
    shape, padshape : scalar or array-like
        Axis lengths, ordered with the x axis first.

    Returns
    -------
    shape, padshape : ndarray
        The validated axis lengths.
    """
    shape = np.atleast_1d(as_array(shape, np.int_))
    padshape = np.atleast_1d(as_array(padshape, np.int_))
    check_same_size(shape.size, padshape.size, "shape", "padshape")
    for i, (n, padded) in enumerate(zip(shape, padshape)):
        if padded < n:
            raise TypeError(f"pad size is smaller than data shape, "
                            f"padshape[{i}]: {padded} < shape[{i}]: {n}")
    return shape, padshape


def pad_data(kernel, shape, padshape):
    """Pad a flattened one- or two-dimensional array with zeros.

    Parameters
    ----------
    kernel : array-like
        The flattened data.
    shape, padshape : scalar or array-like
        Original and padded axis lengths, with the x axis first.

    Returns
    -------
    padded : ndarray
        The flattened padded data.
    """
    kernel = np.atleast_1d(as_array(kernel, np.float64))
    shape, padshape = validate_shapes(shape, padshape)
    check_same_size(kernel.size, np.prod(shape), "kernel size", "kernel dim",
                    " dimensions")
    if shape.size not in (1, 2):
        # The compiled implementation only supports one or two axes.
        raise TypeError("Padding dimension not supported")
    out = np.zeros(tuple(padshape[::-1]))
    slices = tuple(slice(0, n) for n in shape[::-1])
    out[slices] = kernel.reshape(tuple(shape[::-1]))
    return out.ravel()


def unpad_data(kernel, padshape, shape):
    """Remove padding from a flattened one- or two-dimensional array.

    Parameters
    ----------
    kernel : array-like
        The flattened padded data.
    padshape, shape : scalar or array-like
        Padded and original axis lengths, with the x axis first.

    Returns
    -------
    unpadded : ndarray
        The flattened data without padding.
    """
    kernel = np.atleast_1d(as_array(kernel, np.float64))
    shape, padshape = validate_shapes(shape, padshape)
    check_same_size(kernel.size, np.prod(padshape), "kernel size", "kernel dim",
                    " dimensions")
    if shape.size not in (1, 2):
        raise TypeError(f"unpadding kernel failed: dimension {shape.size} unsupported")
    slices = tuple(slice(0, n) for n in shape[::-1])
    return kernel.reshape(tuple(padshape[::-1]))[slices].copy().ravel()


def normalize(data):
    """Normalize values by their sum when it is nonzero.

    Parameters
    ----------
    data : scalar or array-like
        The values to normalize. A writable float64 array may be changed
        in place.

    Returns
    -------
    normalized : scalar or ndarray
        The normalized values, or the unchanged values if their sum is zero.
    """
    data = as_array(data, np.float64)
    total = np.cumsum(data)[-1] if data.size else 0.0
    if total != 0.0 and abs(total - 1) > np.finfo(np.float64).eps:
        data /= total
    return data[()] if data.ndim == 0 else data


def set_origin(dims, maxindex=-1):
    """Determine the kernel origin from its shape and brightest pixel.

    Parameters
    ----------
    dims : scalar or array-like
        Kernel axis lengths, with the x axis first.
    maxindex : int, optional
        Flattened index of the brightest pixel. The default, -1, selects
        the middle of the kernel.

    Returns
    -------
    origin : scalar or ndarray
        The origin coordinates in the same form as `dims`.
    """
    dims = as_array(dims, np.int_)
    shape = np.atleast_1d(dims)
    out = np.zeros_like(shape)
    maxindex = operator.index(maxindex)
    if maxindex == -1:
        out[:] = (shape - 1) // 2
    elif shape.size == 1:
        out[0] = maxindex if 0 <= maxindex < shape[0] else shape[0] // 2
    elif shape.size == 2:
        # C integer division truncates toward zero.
        y = abs(maxindex) // shape[0] * (-1 if maxindex < 0 else 1)
        x = maxindex - y * shape[0]
        out[0] = x if 0 <= x < shape[0] else shape[0] // 2
        out[1] = y if 0 <= y < shape[1] else shape[1] // 2
    # Other dimensions are not implemented by the compiled version.
    return out[0] if dims.ndim == 0 else out


def extract_kernel(kernel, dims_kern, dims_new, center, xlo, xhi, widths,
                   radial):
    """Extract a wrapped subregion of a one- or two-dimensional kernel.

    Parameters
    ----------
    kernel : array-like
        Flattened kernel values.
    dims_kern, dims_new : array-like
        Original and requested axis lengths, with the x axis first.
        The requested lengths are clipped to the original lengths; a
        writable integer `dims_new` array may be changed in place.
    center : array-like
        Center coordinates.
    xlo, xhi : array-like
        Lower and upper coordinate bounds. The upper bounds are validated
        but not used in the extraction.
    widths : array-like
        Bin widths for each axis.
    radial : int
        Set to 1 for radial-profile extraction.

    Returns
    -------
    values, shape, fraction, lo, hi : tuple
        Flattened values, clipped axis lengths, sum of extracted values,
        and lower and upper extraction indices.
    """
    kernel = np.atleast_1d(as_array(kernel, np.float64))
    dims = np.atleast_1d(as_array(dims_kern, np.int_))
    new = np.atleast_1d(as_array(dims_new, np.int_))
    center = np.atleast_1d(as_array(center, np.float64))
    xlo = np.atleast_1d(as_array(xlo, np.float64))
    xhi = np.atleast_1d(as_array(xhi, np.float64))
    widths = np.atleast_1d(as_array(widths, np.float64))
    check_same_size(new.size, dims.size, "dims_new", "dims_kern")
    for name, value in (("center", center), ("xlo", xlo),
                        ("xhi", xhi), ("widths", widths)):
        check_same_size(dims.size, value.size, "dims_kern", name)
    if dims.size not in (1, 2):
        # Kernel extraction for more than two axes is not implemented.
        raise TypeError("kernel extraction failed")

    np.minimum(new, dims, out=new)
    mid = np.zeros_like(center) if radial == 1 else center
    lower = mid - new * widths / 2
    upper = mid + new * widths / 2
    if radial == 1:
        lo = (xlo - np.abs(lower - xlo)) / widths
        hi = (xlo + np.abs(upper - xlo)) / widths
    else:
        lo = (lower - (xlo - 1)) / widths
        hi = (upper - (xlo - 1)) / widths
    lo = lo.astype(np.int_)
    hi = hi.astype(np.int_)
    indices = [(np.arange(n) + start) % size
               for n, start, size in zip(new, lo, dims)]
    out = kernel.reshape(tuple(dims[::-1]))[np.ix_(*indices[::-1])].ravel()
    frac = np.cumsum(out)[-1] if out.size else 0.0
    return out, new, float(frac), lo, hi


def pad_bounding_box(kernel, mask):
    """Place kernel values at nonzero positions of a mask.

    Parameters
    ----------
    kernel : array-like
        Flattened values to copy.
    mask : scalar or array-like
        Mask defining the output size and positions.

    Returns
    -------
    padded : scalar or ndarray
        Values placed at mask positions, with zeros elsewhere.

    Notes
    -----
    If the mask has fewer nonzero entries than kernel values, the
    remaining kernel values are ignored.
    """
    kernel = np.atleast_1d(as_array(kernel, np.float64))
    mask = as_array(mask, np.intc)
    if kernel.size > mask.size:
        raise TypeError(f"kernel size: {kernel.size} is > than mask size: {mask.size}")
    out = np.zeros_like(mask, dtype=np.float64)
    indices = np.flatnonzero(mask)[:kernel.size]
    out.flat[indices] = kernel[:indices.size]
    return out[()] if out.ndim == 0 else out


class tcdData:
    """Convolve arrays while caching the kernel transform."""

    def __init__(self):
        self.clear_kernel_fft()

    def clear_kernel_fft(self):
        """Discard the cached kernel transform and its shape."""
        self._kernel_fft = None
        self._shape = None

    def convolve(self, source, kernel, dims_src, dims_kern, center):
        """Convolve a flattened source with a cached kernel.

        Parameters
        ----------
        source, kernel : array-like
            Flattened source and kernel values.
        dims_src, dims_kern : scalar or array-like
            Source and kernel axis lengths, with the x axis first.
        center : scalar or array-like
            Kernel origin coordinates.

        Returns
        -------
        convolved : ndarray
            Flattened convolution output.

        Notes
        -----
        The first kernel transform is reused until `clear_kernel_fft` is
        called, even if a different kernel or origin is passed.
        """
        source = np.atleast_1d(as_array(source, np.float64))
        kernel = np.atleast_1d(as_array(kernel, np.float64))
        dims_src = np.atleast_1d(as_array(dims_src, np.int_))
        dims_kern = np.atleast_1d(as_array(dims_kern, np.int_))
        center = np.atleast_1d(as_array(center, np.int_))
        check_same_size(dims_src.size, dims_kern.size, "dims_src", "dims_kern")
        check_same_size(dims_kern.size, center.size, "dims_kern", "center")
        check_same_size(source.size, np.prod(dims_src), "source size", "source dim",
                        " dimensions")
        check_same_size(kernel.size, np.prod(dims_kern), "kernel size", "kernel dim",
                        " dimensions")
        if dims_src.size not in (1, 2):
            # Padding for three or more axes is not implemented.
            raise TypeError("Padding dimension not supported")
        if np.any(dims_src <= 0) or np.any(dims_kern <= 0):
            raise TypeError("tcd convolution failed")

        shape = np.maximum(dims_src, dims_kern)
        if dims_src.size == 2:
            shape = np.array([get_padsize(n) for n in shape])
        if self._kernel_fft is None:
            self._shape = shape
            padded_kernel = pad_data(kernel, dims_kern, shape).reshape(tuple(shape[::-1]))
            shifts = tuple(-(center % dims_kern)[::-1])
            padded_kernel = np.roll(padded_kernel, shifts, axis=tuple(range(shape.size)))
            self._kernel_fft = np.fft.rfftn(padded_kernel)
        elif not np.array_equal(shape, self._shape):
            # Changing dimensions without clearing the cached FFT is unsupported.
            raise TypeError("cached kernel FFT shape does not match data")

        padded_source = pad_data(source, dims_src, self._shape).reshape(tuple(self._shape[::-1]))
        result = np.fft.irfftn(np.fft.rfftn(padded_source) * self._kernel_fft,
                               s=tuple(self._shape[::-1]),
                               axes=tuple(range(self._shape.size)))
        if dims_src.size == 2:
            return unpad_data(result.ravel(), self._shape, dims_src)
        return result.ravel()
