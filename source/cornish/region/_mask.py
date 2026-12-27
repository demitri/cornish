'''
Masking the pixels of an image by a region.

Pixel coordinates are those of FITS unless lower bounds are given: the centre
of the first pixel is (1, 1), and a NumPy image array is indexed
``[axis 2, axis 1]``.
'''

from __future__ import annotations

import math

import numpy as np
import starlink.Ast as Ast

from .._validation import as_integer

#: Pixels placed in the region's coordinates at a time.
_PIXEL_CHUNK = 1_000_000


def pixels_inside(region:Ast.Region, shape:tuple, mapping:Ast.Mapping, lower_bounds) -> np.ndarray:
	'''
	Which pixels of an image of ``shape`` have their centres in the region: a
	boolean array of that shape. Each pixel centre is carried to the region's
	coordinates (``mapping`` backwards) and tested there, so the answer is
	exact for any projection and any size of region; a pixel with no position
	(off the edge of an all-sky projection) is outside.

	``Ast.Region.mask`` is not used: it maps the region to the pixel grid
	first, which gives wrong pixels on all-sky images and for regions that
	reach beyond the image's projection, and pyast's wrapper changes
	big-endian data (FITS data as astropy reads it) in a copy only.
	'''
	lower = [as_integer(bound, "lower_bounds") for bound in lower_bounds]
	if len(lower) != len(shape):
		raise ValueError(f"'lower_bounds' needs one value per image axis ({len(shape)}).")
	if not mapping.TranInverse:
		raise ValueError("The mapping from the region to the image's pixels has no inverse, "
		                 "so the pixels cannot be placed in the region's coordinates.")
	inside = np.zeros(int(np.prod(shape)), dtype=bool)
	for start in range(0, inside.size, _PIXEL_CHUNK):
		index = np.arange(start, min(start + _PIXEL_CHUNK, inside.size))
		# pixel axis 1 is the last index of a numpy array
		pixels = np.array(np.unravel_index(index, shape)[::-1], dtype=float) + np.array(lower, dtype=float)[:, None]
		positions = np.asarray(mapping.tran(pixels, False))
		placed = ~np.any(positions == Ast.BAD, axis=0) & np.all(np.isfinite(positions), axis=0)
		if placed.any():
			# a region is a mapping that gives Ast.BAD for every position outside it
			transformed = region.tran(np.ascontiguousarray(positions[:, placed]))
			inside[index[placed]] = ~np.any(transformed == Ast.BAD, axis=0)
	return inside.reshape(shape)


def mask(region:Ast.Region, data:np.ndarray, mapping:Ast.Mapping, lower_bounds, mask_inside:bool, mask_value) -> int:
	'''
	Set the pixels of ``data`` inside (or outside) the region to ``mask_value``,
	in place; a pixel is inside when its centre is.

	:returns: the number of pixels set
	'''
	if data.dtype.kind not in "fiu":
		raise TypeError(f"Only images of real or integer numbers can be masked (this one is '{data.dtype}').")
	if data.dtype.kind in "iu":
		if not isinstance(mask_value, (int, np.integer)) or isinstance(mask_value, bool):
			raise ValueError(f"An image of integers needs an integer 'mask_value' (got {mask_value!r}).")
		limits = np.iinfo(data.dtype)
		if not (limits.min <= mask_value <= limits.max):
			raise ValueError(f"'mask_value' {mask_value} does not fit an image of '{data.dtype}'.")
	elif math.isfinite(mask_value) and abs(mask_value) > float(np.finfo(data.dtype).max):
		raise ValueError(f"'mask_value' {mask_value} does not fit an image of '{data.dtype}'.")
	if not data.flags.writeable:
		raise ValueError("This image array is read-only, so it cannot be masked in place.")
	chosen = pixels_inside(region, data.shape, mapping, lower_bounds)
	if not mask_inside:
		chosen = ~chosen
	data[chosen] = mask_value
	return int(chosen.sum())
