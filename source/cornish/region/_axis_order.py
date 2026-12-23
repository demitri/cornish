'''
The same sky region with its two axes in the other order.

On a (latitude, longitude) frame AST gets the bounding disc of a circle, box,
polygon or compound wrong, gives some polygons a ``Negated`` flag that makes
their bounds the whole sky, and fails to mesh some compounds. The same shape
on a (longitude, latitude) frame has none of this, so it is built there.
'''

from __future__ import annotations

import numpy as np
import starlink.Ast as Ast

from .. import _pyast_bridge as bridge

_SAMPLES = 500                          # positions at which the two shapes are compared
_NEIGHBOUR = 1e-3                       # of the sampled radius
_SHAPES = {"Circle": Ast.Circle, "Box": Ast.Box, "Ellipse": Ast.Ellipse}


def is_latitude_first(region:Ast.Region) -> bool:
	return bridge.is_sky(region) and int(region.get("LatAxis")) == 1


def other_order(region:Ast.Region) -> Ast.Region:
	'''
	``region`` rebuilt on its frame with the axes exchanged, and compared with
	it over and around the shape.

	:raises ValueError: this kind of region cannot be rebuilt, or the rebuilt
		one is not the same region (e.g. a shape that was mapped from other coordinates)
	'''
	frame = region.getregionframe()
	frame.permaxes([2, 1])
	rebuilt = _rebuild(region, frame)
	if rebuilt is not None:
		return rebuilt
	raise ValueError("This cannot be computed on a latitude-first sky frame for this region; "
	                 "define the region on a frame with longitude first.")


def _rebuild(region:Ast.Region, frame:Ast.SkyFrame):
	''' ``region`` on ``frame``, or None '''
	if int(region.getregionframe().get("LatAxis")) == int(frame.get("LatAxis")):
		return region.copy() # a member of a compound may already be in that order
	kind = region.Class
	if kind == "CmpRegion":
		first, second = region.decompose()[:2]
		first, second = _rebuild(first, frame), _rebuild(second, frame)
		if first is None or second is None:
			return None
		candidates = [Ast.CmpRegion(first, second, int(bridge.dump_value(region, "Operator")))]
	elif kind in _SHAPES:
		points = region.getregionpoints()[::-1]
		form = [0] # given by points
		candidates = [_SHAPES[kind](frame, *form, *(np.ascontiguousarray(p) for p in points.T))]
	elif kind == "Polygon":
		# the order of the vertices and Negated do not mean the same in both
		# axis orders, so each combination is tried
		vertices = region.getregionpoints()[::-1]
		candidates = [Ast.Polygon(frame, np.ascontiguousarray(v)) for v in (vertices, vertices[:, ::-1])]
		candidates += [c.copy() for c in candidates]
		for candidate in candidates[2:]:
			candidate.negate()
	else:
		return None

	for candidate in candidates:
		if kind != "Polygon" and region.get("Negated") != candidate.get("Negated"):
			candidate.negate()
		candidate.set(f"Closed={region.get('Closed')}")
		# A box on a latitude-first frame can hold the wrong positions (AST's
		# astOffset2 spreads its uncertainty over every latitude), so a box
		# is compared by its boundary, which is right.
		if _same_boundary(region, candidate) if kind == "Box" else _same_region(region, candidate):
			return candidate
	return None


def _boundary(shape:Ast.Region) -> np.ndarray:
	''' unit vectors (n, 3) of the positions of AST's boundary mesh '''
	mesh = shape.getregionmesh(1)
	if int(shape.getregionframe().get("LatAxis")) == 1:
		mesh = mesh[::-1]
	lon, lat = mesh
	return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]).T


def _same_boundary(shape:Ast.Region, other:Ast.Region) -> bool:
	'''
	True when each mesh position of either boundary is within a mesh step of the
	other. A shape mapped from other coordinates is no longer the one its
	points describe.
	'''
	first, second = _boundary(shape), _boundary(other)
	distance = np.linalg.norm(first[:, np.newaxis] - second[np.newaxis], axis=2)
	between = np.linalg.norm(second[:, np.newaxis] - second[np.newaxis], axis=2)
	np.fill_diagonal(between, np.inf)
	step = between.min(axis=1).max()
	return bool(distance.min(axis=1).max() <= step and distance.min(axis=0).max() <= step)


def _same_region(region:Ast.Region, other:Ast.Region) -> bool:
	'''
	False when a position, with its neighbours, is in one region and not the
	other (AST's containment has isolated wrong answers).
	'''
	# the bounding disc is asked of whichever of the two is longitude-first
	first = region if int(region.getregionframe().get("LatAxis")) == 2 else other
	centre, radius = first.getregiondisc()
	if not (np.all(np.isfinite(centre)) and np.all(centre != Ast.BAD) and 0 < radius < np.pi):
		centre, radius = np.zeros(2), np.pi
	radius = min(1.2 * radius, np.pi)

	# a spiral over the disc, in longitude-first order
	k = np.arange(_SAMPLES) + 0.5
	distance = np.arccos(1 - (1 - np.cos(radius)) * k / _SAMPLES)
	angle = k * np.pi * (3 - np.sqrt(5))
	lon, lat = centre
	axis = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
	east = np.array([-np.sin(lon), np.cos(lon), 0.0])
	north = np.cross(axis, east)
	points = (np.outer(axis, np.cos(distance))
	          + np.outer(east, np.sin(distance) * np.cos(angle))
	          + np.outer(north, np.sin(distance) * np.sin(angle)))
	positions = np.array([np.arctan2(points[1], points[0]), np.arcsin(np.clip(points[2], -1, 1))])

	def inside(shape, position):
		if int(shape.getregionframe().get("LatAxis")) == 1:
			position = position[::-1]
		return bool(shape.pointinregion(position))

	step = _NEIGHBOUR * radius
	for position in positions.T:
		member = inside(region, position)
		if inside(other, position) == member:
			continue
		around = [position + step * np.array(offset)
		          for offset in ((1, 0), (-1, 0), (0, 1), (0, -1))]
		if all(inside(region, p) == member and inside(other, p) != member for p in around):
			return False
	return True
