'''
Checks an image footprint against the header's own WCS.

The truth is the pixel <-> sky transformation of the frame set, which uses none
of AST's Region code.
'''

from __future__ import annotations

import numpy as np
import starlink.Ast as Ast

from .. import _pyast_bridge as bridge

#: A footprint may differ from the image by this fraction of each image side.
TOLERANCE = 0.01

_SIDE_SAMPLES = 33   # along each edge of a ring
_RINGS = (1, 2, 4)   # distances of the rings from the image edge, in TOLERANCEs
_STEP = TOLERANCE / 4  # of each side: how far a neighbouring position is
_STEPS = _STEP * np.array([[-1, 1, 0, 0], [0, 0, -1, 1]])
_GRID_SAMPLES = 9    # along each axis inside the image
_SKY_SAMPLES = 200   # spread over the whole sky


def _ring(low:float, high:float) -> np.ndarray:
	''' positions round the square from ``low`` to ``high``, (2, n) '''
	s = np.linspace(low, high, _SIDE_SAMPLES)
	a, b = np.full_like(s, low), np.full_like(s, high)
	return np.hstack([[s, a], [s, b], [a, s], [b, s]])


def _grid(low:float, high:float) -> np.ndarray:
	s = np.linspace(low, high, _GRID_SAMPLES)
	return np.array(np.meshgrid(s, s)).reshape(2, -1)


def _defined(values:np.ndarray) -> np.ndarray:
	''' which columns of a (naxes, n) array hold positions '''
	return np.all(np.isfinite(values) & (values != Ast.BAD), axis=0)


def _transform(frame_set:Ast.FrameSet, points:np.ndarray, forward:bool=True) -> np.ndarray:
	return np.asarray(frame_set.tran(np.ascontiguousarray(points), forward), dtype=float)


def _neighbours(frame:Ast.Frame, point:np.ndarray, offset:float) -> list:
	'''
	Four positions about ``offset`` away from ``point``. Not from
	``astOffset2``, which is wrong on a latitude-first sky frame.
	'''
	step = np.array([offset, offset])
	latitude = int(frame.get("LatAxis")) - 1
	step[1 - latitude] /= max(np.cos(point[latitude]), 1e-9)
	return [point + sign * step[axis] * np.eye(2)[axis] for axis in (0, 1) for sign in (-1, 1)]


def check_image_on_sky(frame_set:Ast.FrameSet, dims) -> None:
	'''
	Raise unless every part of the image is a different place on the sky.

	Run before any AST region is made of the image: AST can crash the process
	on an image that is not.

	:raises ValueError: pixels are off the sky, or two parts of the image are the same place
	'''
	size = np.array(dims[:2], dtype=float)[:, np.newaxis]
	unit = np.hstack([_ring(0.0, 1.0), _grid(0.0, 1.0)])
	pixels = unit * size + 0.5
	sky = _transform(frame_set, pixels)
	if not np.all(_defined(sky)):
		raise ValueError("No footprint can be made for this header: parts of the image are not on the sky "
		                 "(it runs past a pole or beyond the edge of the projection).")

	back = _transform(frame_set, sky, False)
	with np.errstate(invalid="ignore", over="ignore"):
		moved = np.any(np.abs(back - pixels) > np.maximum(0.5, TOLERANCE * size), axis=0)
		within = np.all((back >= 0.5 - 1e-6) & (back <= size + 0.5 + 1e-6), axis=0)
	if np.any(_defined(back) & moved & within):
		raise ValueError("No footprint can be made for this header: two parts of the image cover the same sky "
		                 "(it goes all the way round the sky or past a pole).")


def check_footprint(frame_set:Ast.FrameSet, dims, region:Ast.Region) -> None:
	'''
	Raise unless ``region`` holds the image and nothing else, to within
	:data:`TOLERANCE` of each image side.

	:raises ValueError: a position in the image is outside the region, or one off the image is inside it
	'''
	size = np.array(dims[:2], dtype=float)[:, np.newaxis]
	refusal = ("No footprint can be made for this header: a polygon with great circle sides does not "
	           f"match the image to within {TOLERANCE:.0%} of its sides (")

	# AST's containment has isolated wrong answers, so a position counts only
	# with its neighbours. They are _STEP away, and the position itself is that
	# much nearer the edge than the distance it tests, so that a mismatch which
	# reaches that distance from the edge is not excused.
	def mismatched(unit:np.ndarray, member:bool) -> np.ndarray:
		''' the first pixel of ``unit`` where the region answers ``member`` with its neighbours, or None '''
		pixels = unit * size + 0.5
		sky = _transform(frame_set, pixels)
		# a position off the projection is no place on the sky, so nothing to test
		for i in np.flatnonzero(_defined(sky)):
			if bool(region.pointinregion(sky[:, i])) != member:
				continue
			around = _transform(frame_set, pixels[:, i:i + 1] + _STEPS * size)
			if all(bool(region.pointinregion(p)) == member for p in around[:, _defined(around)].T):
				return pixels[:, i]
		return None

	depths = [k * TOLERANCE - _STEP for k in _RINGS]
	missed = mismatched(np.hstack([_ring(d, 1 - d) for d in depths] + [_grid(TOLERANCE, 1 - TOLERANCE)]), False)
	if missed is not None:
		raise ValueError(refusal + f"pixel ({missed[0]:.6g}, {missed[1]:.6g}) of the image would be outside it).")
	extra = mismatched(np.hstack([_ring(-d, 1 + d) for d in depths]), True)
	if extra is not None:
		raise ValueError(refusal + f"pixel ({extra[0]:.6g}, {extra[1]:.6g}), off the image, would be inside it).")

	# a sky closes on itself, so the region may also hold places far from the image
	frame = frame_set.getframe(Ast.CURRENT)
	if not bridge.is_sky(frame):
		return
	# spread evenly over the sphere (a Fibonacci lattice)
	k = np.arange(_SKY_SAMPLES) + 0.5
	lon = (k * np.pi * (3 - np.sqrt(5))) % (2 * np.pi)
	lat = np.arcsin(1 - 2 * k / _SKY_SAMPLES)
	outside = np.array([lat, lon] if int(frame.get("LatAxis")) == 1 else [lon, lat])

	# the neighbour distance on the sky, small beside the image
	middles = _transform(frame_set, np.array([[0.0, 1.0, 0.5, 0.5], [0.5, 0.5, 0.0, 1.0]]) * size + 0.5)
	step = _STEP * min(frame.distance(middles[:, 0], middles[:, 1]),
	                   frame.distance(middles[:, 2], middles[:, 3]))

	# a position may be in the image after all (a wide image wraps round to itself)
	back = _transform(frame_set, outside, False)
	in_image = np.zeros(outside.shape[1], dtype=bool)
	found = np.flatnonzero(_defined(back))
	if found.size:
		with np.errstate(invalid="ignore", over="ignore"):
			unit = (back[:, found] - 0.5) / size
			near = found[np.all((unit > -TOLERANCE / 2) & (unit < 1 + TOLERANCE / 2), axis=0)]
		if near.size:
			again = _transform(frame_set, back[:, near])
			for column, i in enumerate(near):
				if _defined(again[:, column:column + 1])[0]:
					in_image[i] = frame.distance(again[:, column], outside[:, i]) < step

	for i in np.flatnonzero(~in_image):
		if region.pointinregion(outside[:, i]) \
				and all(region.pointinregion(p) for p in _neighbours(frame, outside[:, i], step)):
			x, y = back[:, i] if _defined(back[:, i:i + 1])[0] else (None, None)
			where = "a position off the image" if x is None else f"pixel ({x:.6g}, {y:.6g}), off the image,"
			raise ValueError(refusal + f"{where} would be inside it).")
