'''
Bounds and bounding circle of a sky region, computed from its boundary.

AST derives both from points: a polygon's box from its vertices (a side is a
great circle, which can reach beyond them), and a compound's from a mesh that
misses the corners where two shapes cross. Here the boundary is taken as what
it is, arcs of circles on the sphere, and its extremes are found exactly:

* a circle is one arc, a polygon one great circle arc per side, and a box the
  intersection of two caps about the pole with two hemispheres;
* the arcs of an intersection or difference are cut where they cross, and a
  piece is kept when the region lies on one side of it and not the other;
* a non-negated union is bounded by the arcs of its members, which all lie in
  the union, so they are not cut.

Positions are unit vectors in the region's own sky frame.
'''

from __future__ import annotations

import itertools
import math
import re

import numpy as np
import starlink.Ast as Ast

from .. import _pyast_bridge as bridge
from ..enums import RegionOperation

_TWO_PI = 2 * math.pi

_EXACT = 1e-13       # rad: the rounding of an angle between two positions
_STEP = 1e-10        # rad: either side of an arc, to ask whether it is boundary
_ON = 1e-9           # rad: a position this near an arc is on it
_NEAR = 1e-7         # rad: how close to a pole the positions round it are, at most
_THROUGH = 2e-9      # rad: an arc this near a pole passes through it
_NOT_ROTATION = 1e-5 # rad: more than this is not a change of sky coordinates
                     # (FK4's E-terms, the largest such, are 2e-6)
_MESH = 1e-5         # rad: AST's boundary mesh of a mapped region is this near the arcs
_BLOCK = 2**20       # positions times sides handled at once


class Undescribable(ValueError):
	''' The boundary of this region cannot be written as arcs of circles. '''


class Unbounded(ValueError):
	''' The region is the outside of a shape, so nothing but the whole sky bounds it. '''


def is_described(region:Ast.Region) -> bool:
	''' True for the region classes whose bounds are computed here, on a sky frame. '''
	return region.Class in ("Circle", "Polygon", "CmpRegion") and bridge.is_sky(region)


def vectors(lon, lat) -> np.ndarray:
	''' unit vectors (..., 3) '''
	return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1)


def _lon_lat(points:np.ndarray) -> tuple:
	return (np.arctan2(points[..., 1], points[..., 0]),
	        np.arctan2(points[..., 2], np.hypot(points[..., 0], points[..., 1])))


def fan_angle(apex:np.ndarray, vertices:np.ndarray) -> np.ndarray:
	'''
	The sum of the signed solid angles of the triangles from each of ``apex``
	(m, 3) to each side of the polygon ``vertices`` (n, 3) (Van Oosterom and
	Strackee 1983). AST's angle() is not used: it loses polygons of a few
	arcseconds.
	'''
	b = vertices
	c = np.roll(vertices, -1, axis=0)
	total = []
	rows = max(1, _BLOCK // len(vertices))
	for start in range(0, len(apex), rows):
		a = apex[start:start + rows, np.newaxis, :]
		# the differences keep the triple product accurate for small triangles
		triple = np.sum(a * np.cross(b - a, c - a), axis=-1)
		denominator = 1 + np.sum(a * b, axis=-1) + np.sum(b * c, axis=-1) + np.sum(c * a, axis=-1)
		total.append(2 * np.arctan2(triple, denominator).sum(axis=1))
	return np.concatenate(total) if total else np.zeros(0)


def enclosed_area(vertices:np.ndarray) -> float:
	''' The area, 0 to 4 pi, to the right of the sides of ``vertices``, seen from outside the sphere. '''
	# The fan is undefined if a vertex is opposite its apex. Should every
	# vertex have its opposite in the polygon, one of n + 1 other directions
	# is free, since n vertices cannot be opposite them all.
	others = (np.array([math.cos(k), math.sin(k), 0.3]) / math.hypot(1, 0.3) for k in range(len(vertices) + 1))
	apex = next(a for a in itertools.chain(vertices, others) if np.min(1 + vertices @ a) > 1e-9)
	return float(-fan_angle(apex[np.newaxis], vertices)[0]) % (4 * math.pi)


# ---------------------------------------------------------------------------
# the region as a tree
# ---------------------------------------------------------------------------

class _Arcs:
	'''
	Arcs of circles: ``p(t) = h n + s (cos t e1 + sin t e2)`` for t from
	``start`` to ``start + length``, with ``e1 x e2 = n``.
	'''

	def __init__(self, n, e1, e2, h, s, start, length):
		self.n, self.e1, self.e2 = n, e1, e2
		self.h, self.s, self.start, self.length = h, s, start, length

	def __len__(self):
		return len(self.h)

	def take(self, index, start=None, length=None) -> "_Arcs":
		return _Arcs(self.n[index], self.e1[index], self.e2[index], self.h[index], self.s[index],
		             self.start[index] if start is None else start,
		             self.length[index] if length is None else length)

	@staticmethod
	def joined(parts) -> "_Arcs":
		if not parts:
			empty = np.zeros((0, 3))
			return _Arcs(empty, empty, empty, *(np.zeros(0) for _ in range(4)))
		return _Arcs(*(np.concatenate([getattr(p, name) for p in parts])
		               for name in ("n", "e1", "e2", "h", "s", "start", "length")))

	def at(self, t:np.ndarray, index=slice(None)) -> np.ndarray:
		return (self.h[index, np.newaxis] * self.n[index]
		        + self.s[index, np.newaxis] * (np.cos(t)[:, np.newaxis] * self.e1[index]
		                                       + np.sin(t)[:, np.newaxis] * self.e2[index]))

	def offsets(self, t:np.ndarray) -> np.ndarray:
		''' how far round from each arc's start ``t`` is, in (-margin, 2 pi - margin] '''
		margin = (_TWO_PI - self.length) / 2
		return np.mod(t - self.start + margin, _TWO_PI) - margin


def _circle_arcs(axis:np.ndarray, radius:float) -> _Arcs:
	''' the whole circle of ``radius`` about ``axis``, none when it is a point '''
	if not _ON < radius < math.pi - _ON:
		return _Arcs.joined([])
	other = np.array([1.0, 0, 0]) if abs(axis[0]) < 0.9 else np.array([0, 1.0, 0])
	e1 = np.cross(other, axis)
	e1 /= np.linalg.norm(e1)
	e2 = np.cross(axis, e1)
	return _Arcs(axis[np.newaxis], e1[np.newaxis], e2[np.newaxis], np.array([math.cos(radius)]),
	             np.array([math.sin(radius)]), np.zeros(1), np.array([_TWO_PI]))


class _Cap:
	''' the positions within ``radius`` of ``axis`` '''

	def __init__(self, axis, radius, negated=False):
		self.axis, self.radius, self.negated = axis, radius, negated

	def contains(self, points:np.ndarray) -> np.ndarray:
		# the angle from the axis, which stays accurate for small circles
		angle = np.arctan2(np.linalg.norm(np.cross(points, self.axis), axis=-1), points @ self.axis)
		return (angle <= self.radius) != self.negated

	def unbounded(self) -> bool:
		return self.negated

	def arcs(self) -> _Arcs:
		return _circle_arcs(self.axis, self.radius)


class _Polygon:
	'''
	``vertices`` (n, 3) in the order that has the inside to the right of the
	sides (seen from outside the sphere); Negated is already in the order.
	'''

	def __init__(self, vertices):
		# a side of no length has no great circle
		keep = np.linalg.norm(vertices - np.roll(vertices, -1, axis=0), axis=1) > 1e-12
		self.vertices = vertices[keep]
		if len(self.vertices) < 3:
			raise ValueError("This polygon has fewer than 3 distinct vertices; it has no inside.")
		following = np.roll(self.vertices, -1, axis=0)
		normal = np.cross(self.vertices, following - self.vertices)
		length = np.linalg.norm(normal, axis=1)
		if np.any((length < 1e-12) & (np.sum(self.vertices * following, axis=1) < 0)):
			raise ValueError("This polygon has a side half way round the sky, which no one great "
			                 "circle describes.")
		self.normal = normal / length[:, np.newaxis]
		self.length = np.arctan2(length, np.sum(self.vertices * following, axis=1))
		self.area = enclosed_area(self.vertices)

	def contains(self, points:np.ndarray) -> np.ndarray:
		# The fan from the position opposite p sums to the area, less 4 pi when
		# the position opposite that apex, p, is inside.
		return np.round((self.area + fan_angle(-points, self.vertices)) / (4 * math.pi)) == 1

	def unbounded(self) -> bool:
		return self.area > _TWO_PI

	def arcs(self) -> _Arcs:
		count = len(self.vertices)
		return _Arcs(self.normal, self.vertices, np.cross(self.normal, self.vertices),
		             np.zeros(count), np.ones(count), np.zeros(count), self.length)


class _Node:
	''' two or more regions combined '''

	def __init__(self, operation:RegionOperation, children, negated=False):
		self.operation, self.children, self.negated = operation, children, negated

	def contains(self, points:np.ndarray) -> np.ndarray:
		combine = {RegionOperation.AND: np.logical_and, RegionOperation.OR: np.logical_or,
		           RegionOperation.XOR: np.logical_xor}[self.operation]
		return combine.reduce([child.contains(points) for child in self.children]) != self.negated

	def unbounded(self) -> bool:
		each = [child.unbounded() for child in self.children]
		if self.operation == RegionOperation.AND:
			value = all(each)
		elif self.operation == RegionOperation.OR:
			value = any(each)
		else:
			value = sum(each) % 2 == 1
		return value != self.negated

	def leaves(self) -> list:
		found = []
		for child in self.children:
			found += child.leaves() if isinstance(child, _Node) else [child]
		return found


class _Description:
	''' The tree of ``region``, in the sky frame of ``region``. '''

	def __init__(self, region:Ast.Region):
		self.frame = region.getregionframe()
		self.slop = 0.0 # rad by which changes of coordinates may have moved the arcs
		self.tree = self._node(region)

	def _node(self, region:Ast.Region):
		negated = region.get("Negated") == "1"
		kind = region.Class
		if kind == "CmpRegion":
			children = [self._node(child) for child in region.decompose()[:2]]
			operation = RegionOperation(int(bridge.dump_value(region, "Operator")))
			return _Node(operation, children, negated)
		if not bridge.is_sky(region):
			raise Undescribable("a shape in it was defined in a frame that is not on the sky")
		if kind == "Box":
			return self._box(region, negated)
		to_root = self._change(region.getregionframe(), self.frame)
		frame = region.getregionframe()
		if kind == "Circle":
			centre, radius, _ = region.circlepars()
			return _Cap(to_root(self._unit(frame, np.reshape(centre, (2, 1))))[0], float(radius), negated)
		if kind == "Polygon":
			vertices = to_root(self._unit(frame, region.getregionpoints()))
			if negated:
				vertices = vertices[::-1]
			return _Polygon(vertices)
		raise Undescribable(f"it holds a region of the AST class '{kind}'")

	def _box(self, region:Ast.Region, negated:bool):
		from .box import ASTBox # avoid circular import
		frame_set, frame, points = ASTBox(ast_object=region)._definingPoints()
		if not bridge.is_sky(frame):
			raise Undescribable("a box in it was defined in a frame that is not on the sky")
		(centre_lon, centre_lat), (corner_lon, corner_lat) = points
		# AST takes the shorter way in longitude from the centre to the corner
		half_width = abs((corner_lon - centre_lon + math.pi) % _TWO_PI - math.pi)
		half_height = abs(corner_lat - centre_lat)
		south, north = centre_lat - half_height, centre_lat + half_height
		west, east = centre_lon - half_width, centre_lon + half_width

		own = region.getregionframe()
		change = self._change(own, self.frame)
		if frame_set is not None:
			mapped = self._rotation(lambda p: self._unit(own, frame_set.tran(self._units(frame, p), True)))
		else:
			mapped = lambda p: p
		def turned(axis):
			return change(mapped(np.array([axis], dtype=float)))[0]

		caps = []
		if south > -math.pi/2 + _ON:
			caps.append(_Cap(turned((0, 0, 1)), math.pi/2 - south))
		if north < math.pi/2 - _ON:
			caps.append(_Cap(turned((0, 0, -1)), math.pi/2 + north))
		if half_width < math.pi - _ON:
			sides = [_Cap(turned((-math.sin(west), math.cos(west), 0)), math.pi/2),
			         _Cap(turned((math.sin(east), -math.cos(east), 0)), math.pi/2)]
			wider = half_width > math.pi/2
			caps.append(_Node(RegionOperation.OR if wider else RegionOperation.AND, sides))
		if not caps:
			raise ValueError("This box is the whole sky.")
		return _Node(RegionOperation.AND, caps, negated)

	@staticmethod
	def _units(frame:Ast.SkyFrame, points:np.ndarray) -> np.ndarray:
		''' vectors (n, 3) as positions (2, n) in the axis order of ``frame`` '''
		lon, lat = _lon_lat(points)
		ordered = [lat, lon] if int(frame.get("LatAxis")) == 1 else [lon, lat]
		return np.ascontiguousarray(ordered)

	@staticmethod
	def _unit(frame:Ast.SkyFrame, positions:np.ndarray) -> np.ndarray:
		''' positions (2, n) in the axis order of ``frame`` as vectors (n, 3) '''
		positions = np.asarray(positions, dtype=float)
		if int(frame.get("LatAxis")) == 1:
			positions = positions[::-1]
		return vectors(positions[0], positions[1])

	def _change(self, source:Ast.SkyFrame, destination:Ast.SkyFrame):
		''' vectors in ``source`` to vectors in ``destination`` '''
		names = ("System", "Equinox", "Epoch", "LatAxis")
		if all(source.get(name) == destination.get(name) for name in names):
			return lambda p: p
		conversion = source.convert(destination)
		if conversion is None:
			raise Undescribable("its shapes are in sky systems AST cannot convert between")
		return self._rotation(lambda p: self._unit(destination, conversion.tran(self._units(source, p), True)))

	def _rotation(self, transform):
		'''
		``transform`` as a rotation of the sphere, which keeps circles circles.

		:raises Undescribable: it is something else
		'''
		images = transform(np.eye(3))
		u_, _, v = np.linalg.svd(images.T)
		matrix = u_ @ v
		k = np.arange(32) + 0.5
		z, angle = 1 - 2 * k / 32, k * math.pi * (3 - math.sqrt(5))
		samples = np.array([np.sqrt(1 - z*z) * np.cos(angle), np.sqrt(1 - z*z) * np.sin(angle), z]).T
		residual = float(np.linalg.norm(transform(samples) - samples @ matrix.T, axis=1).max())
		if not (residual < _NOT_ROTATION and np.linalg.det(matrix) > 0):
			raise Undescribable("it was mapped by more than a change of sky coordinates, so the sides "
			                    "of its shapes are not circles")
		if residual > 1e-9:
			self.slop = max(self.slop, residual)
		return lambda p: p @ matrix.T


# ---------------------------------------------------------------------------
# the boundary
# ---------------------------------------------------------------------------

def _extent(arcs:_Arcs) -> tuple:
	''' the middle of each arc and the angle from it that holds the arc '''
	middle = arcs.at(arcs.start + arcs.length / 2)
	end = arcs.at(arcs.start)
	return middle, np.arctan2(np.linalg.norm(np.cross(middle, end), axis=1), np.sum(middle * end, axis=1))


def _at_most_square(n:np.ndarray, h:np.ndarray, s:np.ndarray) -> tuple:
	''' (axis, radius) of the circles, the radius at most 90 deg '''
	return n * np.where(h < 0, -1.0, 1.0)[:, np.newaxis], np.arctan2(s, np.abs(h))


def _near_pairs(first:_Arcs, second:_Arcs):
	''' batches of (index into first, index into second) of the arcs that could meet '''
	middle1, reach1 = _extent(first)
	middle2, reach2 = _extent(second)
	rows = max(1, _BLOCK // max(len(second), 1))
	for start in range(0, len(first), rows):
		reach = np.minimum(reach1[start:start + rows, np.newaxis] + reach2 + 1e-7, math.pi)
		i, j = np.nonzero(middle1[start:start + rows] @ middle2.T >= np.cos(reach) - 1e-12)
		yield i + start, j


def _crossings(first:_Arcs, second:_Arcs) -> tuple:
	''' (index into first, offset along it) where an arc of ``first`` meets an arc of ``second`` '''
	found_index, found_t = [np.zeros(0, dtype=int)], [np.zeros(0)]
	for i, j in _near_pairs(first, second):
		# A circle is also the circle of the other radius about the opposite
		# axis; with both radii at most 90 deg, two that cross make a triangle
		# with their axes, whatever their sizes.
		n1, r1 = _at_most_square(first.n[i], first.h[i], first.s[i])
		n2, r2 = _at_most_square(second.n[j], second.h[j], second.s[j])
		across = np.cross(n1, n2)
		sine = np.linalg.norm(across, axis=1)
		d = np.arctan2(sine, np.sum(n1 * n2, axis=1))
		half = (r1 + r2 + d) / 2
		spare = [half - d, half - r1, half - r2]
		# the same or parallel circles do not cross
		meet = np.nonzero((sine > 1e-12) & (np.minimum.reduce(spare) > -1e-12))[0]
		# the angle at the first axis, by the half angle formula, which keeps its
		# accuracy for circles of any size
		sines = [np.clip(np.sin(x[meet]), 0, None) for x in spare]
		angle = 2 * np.arctan2(np.sqrt(sines[0] * sines[1]),
		                       np.sqrt(np.clip(np.sin(half[meet]), 0, None) * sines[2]))
		n1, r1, across = n1[meet], r1[meet], across[meet] / sine[meet, np.newaxis]
		towards = np.cross(across, n1)
		for sign in (1.0, -1.0):
			p = (np.cos(r1)[:, np.newaxis] * n1
			     + np.sin(r1)[:, np.newaxis] * (np.cos(angle)[:, np.newaxis] * towards
			                                    + (sign * np.sin(angle))[:, np.newaxis] * across))
			one, two = first.take(i[meet]), second.take(j[meet])
			on_first = one.offsets(np.arctan2(np.sum(p * one.e2, axis=1), np.sum(p * one.e1, axis=1)))
			on_second = two.offsets(np.arctan2(np.sum(p * two.e2, axis=1), np.sum(p * two.e1, axis=1)))
			keep = ((on_first >= -_ON) & (on_first <= one.length + _ON)
			        & (on_second >= -_ON) & (on_second <= two.length + _ON))
			found_index.append(i[meet][keep])
			found_t.append(on_first[keep])
	return np.concatenate(found_index), np.concatenate(found_t)


def _pieces(arcs:_Arcs, index:np.ndarray, offset:np.ndarray) -> tuple:
	''' (arc, from, to) of the pieces of ``arcs`` cut at ``offset`` along the arcs ``index`` '''
	count = len(arcs)
	index = np.concatenate([np.arange(count), np.arange(count), index])
	offset = np.concatenate([np.zeros(count), arcs.length, offset])
	offset = np.clip(offset, 0, arcs.length[index])
	order = np.lexsort((offset, index))
	index, offset = index[order], offset[order]
	where = np.nonzero((index[1:] == index[:-1]) & (np.diff(offset) > _ON))[0]
	return index[where], offset[where], offset[where + 1]


def _split(arcs:_Arcs, index:np.ndarray, offset:np.ndarray) -> _Arcs:
	''' ``arcs`` cut at ``offset`` along the arcs ``index`` '''
	owner, low, high = _pieces(arcs, index, offset)
	return arcs.take(owner, arcs.start[owner] + low, high - low)


def _crosses_itself(sides:_Arcs) -> bool:
	''' True when a side of a polygon meets another between its ends '''
	index, offset = _crossings(sides, sides)
	return bool(np.any((offset > 10 * _ON) & (offset < sides.length[index] - 10 * _ON)))


def _boundary(node) -> _Arcs:
	''' arcs lying in the closure of ``node``, among them all of its boundary '''
	if not isinstance(node, _Node):
		return node.arcs()
	if node.operation == RegionOperation.OR and not node.negated:
		return _Arcs.joined([_boundary(child) for child in node.children])

	owned = []
	for leaf in node.leaves():
		owned.append(leaf.arcs())
		if isinstance(leaf, _Polygon) and _crosses_itself(owned[-1]):
			# which positions are inside such a shape is AST's choice, and the
			# pieces of its sides could not be judged
			raise Undescribable("a polygon in it has sides that cross each other")
	kept = []
	for k, arcs in enumerate(owned):
		if not len(arcs):
			continue
		index, offset = _crossings(arcs, _Arcs.joined(owned[:k] + owned[k + 1:]))
		owner, low, high = _pieces(arcs, index, offset)
		if not len(owner):
			continue
		pieces = arcs.take(owner, arcs.start[owner] + low, high - low)

		# Along the sides of one shape, only a crossing changes whether they are
		# boundary, so one piece is asked for each stretch between crossings.
		starts = pieces.at(pieces.start)
		ends = pieces.at(pieces.start + pieces.length)
		new = np.ones(len(owner), dtype=bool)
		new[1:] = np.linalg.norm(starts[1:] - ends[:-1], axis=1) > _ON
		cuts = np.sort(index * 8.0 + offset) # offsets are under 8
		at = owner * 8.0 + low
		new |= np.searchsorted(cuts, at + 2 * _ON) > np.searchsorted(cuts, at - 2 * _ON)
		# a crossing at the far end of a side is at the start of the next piece
		new[1:] |= (np.searchsorted(cuts, owner[:-1] * 8.0 + high[:-1] + 2 * _ON)
		            > np.searchsorted(cuts, owner[:-1] * 8.0 + high[:-1] - 2 * _ON))
		stretch = np.cumsum(new) - 1

		# the longest piece of each stretch, the least troubled by rounding
		order = np.lexsort((pieces.length, stretch))
		longest = order[np.append(np.nonzero(np.diff(stretch[order]))[0], len(order) - 1)]
		asked = pieces.take(longest)
		middle = asked.at(asked.start + asked.length / 2)
		towards = asked.n - np.sum(asked.n * middle, axis=1)[:, np.newaxis] * middle
		towards /= np.linalg.norm(towards, axis=1)[:, np.newaxis]
		boundary = node.contains(middle + _STEP * towards) != node.contains(middle - _STEP * towards)
		kept.append(pieces.take(np.nonzero(boundary[stretch])[0]))
	return _Arcs.joined(kept)


def _distance_to_arcs(points:np.ndarray, arcs:_Arcs, beyond:float=-1.0) -> np.ndarray:
	'''
	the angle from each of ``points`` to the nearest position on ``arcs``,
	leaving out the arcs that pass within ``beyond`` of it
	'''
	nearest = np.full(len(points), math.pi)
	ends = (arcs.at(arcs.start), arcs.at(arcs.start + arcs.length))
	rows = max(1, _BLOCK // len(arcs))
	for first in range(0, len(points), rows):
		p = points[first:first + rows]
		x, y = p @ arcs.e1.T, p @ arcs.e2.T
		t = np.arctan2(y, x)
		offset = arcs.offsets(t)
		inside = (offset >= 0) & (offset <= arcs.length)
		# from the circle, |angle to the axis - the circle's radius|
		radius = np.arctan2(arcs.s, arcs.h)
		to_axis = np.arctan2(np.linalg.norm(np.cross(p[:, np.newaxis], arcs.n[np.newaxis]), axis=2), p @ arcs.n.T)
		to_arc = np.where(inside, np.abs(to_axis - radius), math.pi)
		for end in ends:
			chord = np.linalg.norm(p[:, np.newaxis] - end[np.newaxis], axis=2)
			to_arc = np.minimum(to_arc, 2 * np.arcsin(np.clip(chord / 2, 0, 1)))
		to_arc[to_arc <= beyond] = math.pi
		nearest[first:first + rows] = to_arc.min(axis=1)
	return nearest


def describe(region:Ast.Region) -> tuple:
	'''
	(tree, arcs, slop) of a sky region: arcs that hold its boundary and lie in
	it, and the angle by which they may be out.

	:raises Undescribable: its boundary is not arcs of circles
	:raises Unbounded: it is the outside of a shape
	:raises ValueError: it is empty
	'''
	description = _Description(region)
	tree = description.tree
	if tree.unbounded():
		raise Unbounded("This region is the outside of a shape (negated), so no box or circle smaller "
		                "than the sky bounds it.")
	arcs = _boundary(tree)
	if not len(arcs):
		raise ValueError("This region is empty (e.g. an intersection of disjoint regions, or a region "
		                 "differenced with itself).")
	# A region that has been mapped may be in another frame than the one its
	# points describe, so compare with what AST draws.
	if "FrmSet" in str(region):
		mesh = region.getregionmesh(1)
		if int(description.frame.get("LatAxis")) == 1:
			mesh = mesh[::-1]
		every = _Arcs.joined([leaf.arcs() for leaf in
		                      (tree.leaves() if isinstance(tree, _Node) else [tree])])
		if _distance_to_arcs(vectors(*mesh), every).max() > _MESH + description.slop:
			raise Undescribable("it was mapped by more than a change of sky coordinates, so the sides "
			                    "of its shapes are not circles")
	return tree, arcs, description.slop


# ---------------------------------------------------------------------------
# what bounds it
# ---------------------------------------------------------------------------

def _longitude_cover(start:np.ndarray, extent:np.ndarray) -> tuple:
	'''
	The shortest (lower, upper) covering the longitudes ``start`` to
	``start + extent``; lower in (-pi, pi], or (0, 2 pi) for them all.
	'''
	start = np.mod(start, _TWO_PI)
	order = np.argsort(start)
	start, end = start[order], start[order] + extent[order]
	# how far east the intervals before each one reach, with those that pass 2 pi
	reach = np.maximum.accumulate(np.concatenate([[end.max() - _TWO_PI], end[:-1]]))
	gap = start - reach
	widest = int(np.argmax(gap))
	if gap[widest] <= _ON:
		return 0.0, _TWO_PI
	lower = float(start[widest])
	upper = lower + _TWO_PI - float(gap[widest])
	if lower > math.pi:
		lower, upper = lower - _TWO_PI, upper - _TWO_PI
	return lower, upper


def lon_lat_bounds(region:Ast.Region) -> tuple:
	'''
	((west, south), (east, north)) in radians, longitude first whatever the frame.
	west is in (-pi, pi] and east greater than it; a region with every longitude
	gives 0 and 2 pi.

	:raises: as :func:`describe`
	'''
	tree, arcs, slop = describe(region)
	start, end = arcs.start, arcs.start + arcs.length

	# latitude: z is h n_z + s R cos(t - peak)
	peak = np.arctan2(arcs.e2[:, 2], arcs.e1[:, 2])
	at_start, at_end = arcs.at(start), arcs.at(end)
	latitudes = [_lon_lat(at_start)[1], _lon_lat(at_end)[1]]
	for t in (peak, peak + math.pi):
		offset = arcs.offsets(t)
		on = (offset >= 0) & (offset <= arcs.length)
		latitudes.append(_lon_lat(arcs.at(t[on], on))[1])
	latitudes = np.concatenate(latitudes)
	south, north = float(latitudes.min()), float(latitudes.max())

	# Longitude turns back where s^2 n_z = h s (e1_z cos t + e2_z sin t),
	# and jumps at a pole. Between those it runs one way.
	size = arcs.h * np.hypot(arcs.e1[:, 2], arcs.e2[:, 2])
	ratio = np.divide(arcs.s * arcs.n[:, 2], size, out=np.full(len(arcs), 2.0), where=np.abs(size) > 1e-15)
	turn = np.arccos(np.clip(ratio, -1, 1))
	index, offset = [], []
	for t in (peak + turn, peak - turn, peak, peak + math.pi):
		where = arcs.offsets(t)
		on = (where > 0) & (where < arcs.length)
		index.append(np.nonzero(on)[0])
		offset.append(where[on])
	# pieces no longer than a quarter turn, so none goes all the way round
	for fraction in np.arange(1, 4) / 4:
		index.append(np.arange(len(arcs)))
		offset.append(fraction * arcs.length)
	pieces = _split(arcs, np.concatenate(index), np.concatenate(offset))

	t1, t2 = pieces.start, pieces.start + pieces.length
	step = np.minimum(_NEAR, pieces.length / 4)
	ends, arriving = [], ([], [])
	for t, inward in ((t1, step), (t2, -step)):
		points = pieces.at(t)
		# at a pole the longitude is that of the arc as it arrives
		polar = np.hypot(points[:, 0], points[:, 1]) < _THROUGH
		height = points[polar, 2]
		points[polar] = pieces.at((t + inward)[polar], polar)
		ends.append(_lon_lat(points)[0])
		for pole, sign in enumerate((1, -1)):
			arriving[pole].append(ends[-1][polar][height * sign > 0])
	middle = _lon_lat(pieces.at((t1 + t2) / 2))[0]
	first = np.mod(middle - ends[0] + math.pi, _TWO_PI) - math.pi
	second = np.mod(ends[1] - middle + math.pi, _TWO_PI) - math.pi
	extent = first + second
	starts, extents = [np.where(extent >= 0, ends[0], ends[1])], [np.abs(extent)]

	# The arcs that reach a pole divide the positions round it into sectors, each
	# all in or all out. (The pole itself is not asked: it can be on a side of a
	# shape that is not boundary here.)
	for pole, sign in enumerate((1, -1)):
		bearings = np.unique(np.mod(np.concatenate(arriving[pole]), _TWO_PI))
		if not len(bearings):
			bearings = np.array([0.0])
		widths = np.diff(np.append(bearings, bearings[0] + _TWO_PI))
		towards = bearings + widths / 2
		# nearer than any arc that does not reach the pole
		pole_point = np.array([[0.0, 0.0, sign]])
		radius = min(_NEAR, float(_distance_to_arcs(pole_point, arcs, beyond=_THROUGH)[0]) / 2)
		near = np.stack([radius * np.cos(towards), radius * np.sin(towards), np.full(len(towards), sign)], axis=1)
		member = tree.contains(near) & (widths > _ON)
		if np.any(member):
			starts.append(bearings[member])
			extents.append(widths[member])
			if sign > 0:
				north = math.pi/2
			else:
				south = -math.pi/2

	west, east = _longitude_cover(np.concatenate(starts), np.concatenate(extents))

	if slop:
		south, north = max(south - slop, -math.pi/2), min(north + slop, math.pi/2)
		reach = slop / max(math.cos(max(abs(south), abs(north))), slop)
		if east - west + 2 * reach >= _TWO_PI:
			west, east = 0.0, _TWO_PI
		elif east - west < _TWO_PI:
			west, east = west - reach, east + reach
	return np.array([west, south]), np.array([east, north])


def _farthest(centre:np.ndarray, arcs:_Arcs) -> tuple:
	''' (angle, position) of the position on ``arcs`` farthest from ``centre`` '''
	opposite = np.arctan2(arcs.e2 @ centre, arcs.e1 @ centre) + math.pi
	offset = arcs.offsets(opposite)
	on = (offset >= 0) & (offset <= arcs.length)
	points = np.concatenate([arcs.at(arcs.start), arcs.at(arcs.start + arcs.length),
	                         arcs.at(opposite[on], on)])
	angle = np.arctan2(np.linalg.norm(np.cross(points, centre), axis=1), points @ centre)
	i = int(np.argmax(angle))
	return float(angle[i]), points[i]


def _cap_of(points:np.ndarray) -> tuple:
	''' (centre, radius) of the smallest circle holding a few ``points`` '''
	pairs = np.array(list(itertools.combinations(range(len(points)), 2)))
	centres = [points, points[pairs[:, 0]] + points[pairs[:, 1]]]
	if len(points) > 2:
		a, b, c = (points[list(k)] for k in zip(*itertools.combinations(range(len(points)), 3)))
		normal = np.cross(b - a, c - a)
		centres += [normal, -normal]
	centres = np.concatenate(centres)
	length = np.linalg.norm(centres, axis=1)
	centres = centres[length > 1e-24] / length[length > 1e-24, np.newaxis]
	across = np.linalg.norm(np.cross(centres[:, np.newaxis], points[np.newaxis]), axis=2)
	radius = np.arctan2(across, centres @ points.T).max(axis=1)
	best = int(np.argmin(radius))
	return centres[best], float(radius[best])


def bounding_circle(region:Ast.Region, start:np.ndarray=None) -> tuple:
	'''
	(centre, radius) in radians, longitude first whatever the frame, of the
	smallest circle holding the region. A circle of 90 degrees or more holds the
	region but may not be the smallest.

	:param start: a first guess at the centre, (lon, lat)
	:raises: as :func:`describe`
	'''
	tree, arcs, slop = describe(region)
	points = arcs.at(arcs.start)
	points = np.concatenate([points, arcs.at(arcs.start + arcs.length / 2)])
	centre = points.sum(axis=0)
	if start is not None and np.all(np.isfinite(start)) and np.all(start != Ast.BAD):
		centre = vectors(*start)
	length = np.linalg.norm(centre)
	centre = centre / length if length > 1e-12 else points[0]

	# the smallest circle of a few positions, adding the farthest until it holds all
	support = [_farthest(centre, arcs)[1]]
	support.append(_farthest(support[0], arcs)[1])
	best_radius, best_centre = _farthest(centre, arcs)[0], centre
	for _ in range(60):
		centre, radius = _cap_of(np.array(support))
		reach, point = _farthest(centre, arcs)
		if reach < best_radius:
			best_radius, best_centre = reach, centre
		if reach <= radius + _EXACT:
			break
		support.append(point)
		if len(support) > 12: # keep those on the circle, and the new one
			held = np.array(support)
			angle = np.arctan2(np.linalg.norm(np.cross(held, centre), axis=1), held @ centre)
			support = [p for p, near in zip(support[:-1], angle[:-1] > radius * (1 - 1e-6) - _EXACT) if near] + [point]

	radius = min(best_radius + slop + _EXACT, math.pi)
	# the arcs are in the circle; the positions outside it are all in or all out
	if radius < math.pi - _ON and tree.contains(-best_centre[np.newaxis])[0]:
		raise Unbounded("This region holds the positions outside any circle round its boundary.")
	lon, lat = _lon_lat(best_centre)
	return np.array([lon, lat]), radius
