'''
DS9 region text for :meth:`~cornish.ASTRegion.toDS9` (write only).

DS9 has circles and polygons in ``icrs``, and "-" lines that take a shape away
from the others. A polygon side is read as a great circle. Everything is derived
from the region's defining geometry: each leaf's boundary, in the frame it was
defined in, is carried to ICRS, and a side that does not stay within
:data:`TOLERANCE` of a great circle gets vertices until it does. The region
itself is not changed. Before the text is returned, what it says is compared
with AST's membership at sample positions either side of its boundaries.

A region that the format cannot say raises
:class:`~cornish.exc.SerializationNotPossible`.
'''

from __future__ import annotations

import math
from dataclasses import dataclass
from enum import StrEnum
from typing import Optional

import numpy as np
import astropy.units as u
import starlink.Ast as Ast

from ..channel.channel_io import ListSource
from ..enums import RegionOperation
from ..exc import SerializationNotPossible
from .. import _pyast_bridge as bridge

#: The largest distance between a region's boundary and the one written.
TOLERANCE = 0.1 * u.arcsec

#: Distance from a boundary at which the text is compared with the region; less
#: for a shape too small for it (half its radius or width).
_PROBE_DISTANCE = 1.0 * u.arcsec
#: Boundary positions compared per shape.
_PROBES_PER_SHAPE = 24
_CIRCLE_SAMPLES = 720
_MAX_VERTICES = 20_000
#: A polygon must lie within this angle of its middle, so that its inside is not in doubt.
_MAX_POLYGON_REACH = 89 * u.deg

#: Sky systems whose positions do not depend on an observer's place or the date of observation.
_SKY_SYSTEMS = frozenset(("ICRS", "J2000", "FK5", "FK4", "FK4-NO-E", "GALACTIC",
                          "SUPERGALACTIC", "ECLIPTIC"))


class _Kind(StrEnum):
	''' The AST region classes that can be written. '''
	CIRCLE = "Circle"
	BOX = "Box"
	POLYGON = "Polygon"


def _refuse(why:str) -> SerializationNotPossible:
	return SerializationNotPossible(f"toDS9: {why}")


# ----------------------------------------------------------------------
# vectors on the sphere: unit vectors, shape (n, 3); angles in radians
# ----------------------------------------------------------------------

def _vectors(lon_lat:np.ndarray) -> np.ndarray:
	lon, lat = lon_lat
	return np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)]).T

def _lon_lat(vectors:np.ndarray) -> np.ndarray:
	x, y, z = vectors.T
	return np.array([np.arctan2(y, x), np.arctan2(z, np.hypot(x, y))])

def _unit(vectors:np.ndarray) -> np.ndarray:
	return vectors / np.linalg.norm(vectors, axis=-1, keepdims=True)

def _angle(a:np.ndarray, b:np.ndarray) -> np.ndarray:
	return np.arctan2(np.linalg.norm(np.cross(a, b), axis=-1), np.sum(a * b, axis=-1))

def _basis(centre:np.ndarray) -> tuple:
	''' two unit vectors perpendicular to ``centre`` and to each other '''
	helper = np.array([0.0, 0.0, 1.0]) if abs(centre[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
	first = _unit(np.cross(helper, centre))
	return first, np.cross(centre, first)

def _ring(centre:np.ndarray, radius:float, angles:np.ndarray) -> np.ndarray:
	first, second = _basis(centre)
	around = np.cos(angles)[:, None] * first + np.sin(angles)[:, None] * second
	return math.cos(radius) * centre + math.sin(radius) * around

def _off_arc(a:np.ndarray, b:np.ndarray, point:np.ndarray) -> np.ndarray:
	''' the distance of each ``point`` from the shorter great circle arc ``a`` to ``b`` '''
	normal = np.cross(a, b)
	length = np.linalg.norm(normal, axis=-1, keepdims=True)
	ends = np.minimum(_angle(a, point), _angle(b, point))
	normal = normal / np.where(length > 0, length, 1)
	alongside = ((length[:, 0] > 1e-15)
	             & (np.sum(np.cross(a, point) * normal, axis=-1) >= 0)
	             & (np.sum(np.cross(point, b) * normal, axis=-1) >= 0))
	across = np.arcsin(np.minimum(np.abs(np.sum(point * normal, axis=-1)), 1))
	return np.where(alongside, across, ends)


# ----------------------------------------------------------------------
# the two shapes of the format
# ----------------------------------------------------------------------

@dataclass
class _Circle:
	centre: np.ndarray
	radius: float

	def contains(self, points:np.ndarray) -> np.ndarray:
		''' which of the unit vectors ``points`` (n, 3) are inside '''
		return _angle(self.centre, points) <= self.radius

	def inside_point(self) -> np.ndarray:
		return self.centre

	def middle(self) -> np.ndarray:
		return self.centre

	def probes(self, distance:float) -> tuple:
		''' positions either side of the boundary, and their distance from it '''
		distance = min(distance, self.radius / 2)
		angles = 2 * np.pi * np.arange(_PROBES_PER_SHAPE) / _PROBES_PER_SHAPE
		return np.concatenate([_ring(self.centre, radius, angles)
		                       for radius in (self.radius - distance, self.radius + distance)]), distance

	def line(self) -> str:
		lon, lat = _degrees(self.centre[None, :])[:, 0]
		radius = bridge.from_frame_distance(self.radius, _icrs()) * 3600
		return f'circle({lon:.10f},{lat:.10f},{radius:.7f}")'


class _Polygon:
	''' A polygon with great circle sides, inside a hemisphere; its inside is the bounded side. '''

	def __init__(self, vertices:np.ndarray):
		self.vertices = vertices
		total = vertices.sum(axis=0)
		reach = bridge.to_frame_distance(_MAX_POLYGON_REACH, _icrs())
		if np.linalg.norm(total) < 1e-9 or np.max(_angle(_unit(total), vertices)) > reach:
			raise _refuse("a shape here reaches across half the sky or more, and a DS9 polygon "
			              "that size has no definite inside.")
		self._middle = _unit(total)
		self._axes = _basis(self._middle)
		self.flat = self._project(vertices)
		self._check_simple()

	def _project(self, vectors:np.ndarray) -> np.ndarray:
		''' the gnomonic projection about the middle, in which great circles are straight lines '''
		first, second = self._axes
		return np.array([vectors @ first, vectors @ second]).T / (vectors @ self._middle)[:, None]

	def _check_simple(self):
		start = self.flat
		end = np.roll(start, -1, axis=0)

		def side(a, b, c):
			return np.sign((b[..., 0] - a[..., 0]) * (c[..., 1] - a[..., 1])
			               - (b[..., 1] - a[..., 1]) * (c[..., 0] - a[..., 0]))

		for first in range(0, len(start), 500):
			a, b = start[first:first+500, None, :], end[first:first+500, None, :]
			crosses = ((side(a, b, start) * side(a, b, end) < 0)
			           & (side(start, end, a) * side(start, end, b) < 0))
			if crosses.any():
				raise _refuse("a polygon here crosses itself.")

	def contains(self, points:np.ndarray) -> np.ndarray:
		''' which of the unit vectors ``points`` (n, 3) are inside '''
		inside = np.zeros(len(points), dtype=bool)
		front = np.nonzero(points @ self._middle > 0)[0]
		x1, y1 = self.flat.T
		x2, y2 = np.roll(x1, -1), np.roll(y1, -1)
		rise = np.where(y2 != y1, y2 - y1, 1) # a level side spans no height
		for first in range(0, len(front), 500):
			chosen = front[first:first+500]
			x, y = self._project(points[chosen]).T[:, :, None]
			spans = (y1 > y) != (y2 > y)
			at = x1 + (y - y1) * (x2 - x1) / rise
			inside[chosen] = np.count_nonzero(spans & (at > x), axis=1) % 2 == 1
		return inside

	def inside_point(self) -> np.ndarray:
		x1, y1 = self.flat.T
		x2, y2 = np.roll(x1, -1), np.roll(y1, -1)
		# a horizontal line through the widest gap between vertex heights, and
		# the middle of its longest stretch inside
		heights = np.unique(y1)
		if len(heights) < 2:
			raise _refuse("a polygon here has no inside.")
		widest = np.argmax(np.diff(heights))
		y = 0.5 * (heights[widest] + heights[widest + 1])
		spans = (y1 > y) != (y2 > y)
		at = np.sort(x1[spans] + (y - y1[spans]) * (x2[spans] - x1[spans]) / (y2[spans] - y1[spans]))
		lengths = at[1::2] - at[::2]
		longest = np.argmax(lengths)
		x = 0.5 * (at[2*longest] + at[2*longest + 1])
		first, second = self._axes
		return _unit(self._middle + x * first + y * second)

	def middle(self) -> np.ndarray:
		return self._middle

	def probes(self, distance:float) -> tuple:
		''' positions either side of the boundary, and their distance from it '''
		# twice the area over the perimeter: about the radius of a round shape, the width of a thin one
		x, y = self.flat.T
		area = 0.5 * abs(np.sum(x * np.roll(y, -1) - y * np.roll(x, -1)))
		perimeter = np.sum(np.hypot(np.roll(x, -1) - x, np.roll(y, -1) - y))
		distance = min(distance, area / perimeter)
		count = len(self.vertices)
		sides = np.unique(np.linspace(0, count - 1, min(count, _PROBES_PER_SHAPE)).astype(int))
		start = self.vertices[sides]
		end = self.vertices[(sides + 1) % count]
		middle = _unit(start + end)
		normal = _unit(np.cross(start, end))
		return _unit(np.concatenate([middle + distance * normal, middle - distance * normal])), distance

	def line(self) -> str:
		values = ",".join(f"{lon:.10f},{lat:.10f}" for lon, lat in _degrees(self.vertices).T)
		return f"polygon({values})"


def _icrs() -> Ast.SkyFrame:
	return Ast.SkyFrame("System=ICRS")

def _degrees(vectors:np.ndarray) -> np.ndarray:
	''' (2, n) ICRS degrees '''
	return np.asarray(bridge.from_frame_units(_lon_lat(vectors), _icrs())).reshape(-1, 2).T


# ----------------------------------------------------------------------
# a leaf region: its defining geometry, carried to ICRS
# ----------------------------------------------------------------------

def _frame_set_of(node:Ast.Region) -> Optional[Ast.FrameSet]:
	''' the mapping of a mapped region, from the frame it was defined in to its current one '''
	try:
		dump = bridge.dump_value(node, "FrmSet")
	except KeyError:
		return None
	return Ast.Channel(ListSource(dump), None).read()


def _transform(mappings:list, coordinates:np.ndarray, forward:bool=True) -> np.ndarray:
	''' ``coordinates`` (2, n) through ``mappings`` in turn (or back through them) '''
	for mapping in (mappings if forward else mappings[::-1]):
		coordinates = mapping.tran(coordinates, forward)
	if not np.all(np.isfinite(coordinates)) or np.any(coordinates == Ast.BAD):
		raise _refuse("part of this region has no position on the sky.")
	return coordinates


def _positions(to_icrs:list, vectors:np.ndarray) -> np.ndarray:
	''' the positions (2, n) of ICRS ``vectors`` in the frame the mappings start from '''
	lon, lat = _lon_lat(vectors)
	# longitudes from 0, as containsPoint gives them to AST: a region mapped by
	# something that is not periodic in longitude answers differently at -1
	return _transform(to_icrs, np.array([lon % (2 * math.pi), lat]), forward=False)


class _Leaf:
	'''
	A circle, box or polygon as defined. Positions in its own frame are
	(longitude, latitude) on a sky frame and native axis order otherwise.
	'''

	def __init__(self, node:Ast.Region, kind:_Kind, outer:list):
		frame_set = _frame_set_of(node)
		if frame_set is None:
			frame = node.getregionframe()
			points = np.asarray(node.getregionpoints(), dtype=float).T
		else:
			frame = frame_set.getframe(Ast.BASE)
			dumped = sorted((int(name), float(value)) for name, value in
			                (line.split("#")[0].replace("X", "", 1).split("=")
			                 for line in bridge.dump_value(node, "Points").splitlines()
			                 if line.strip().startswith("X")))
			points = np.array([value for _, value in dumped]).reshape(-1, 2)

		self.kind = kind
		self.is_sky = bridge.is_sky(frame)
		self.frame_naxes = frame.Naxes
		if self.frame_naxes != 2:
			raise _refuse(f"a region here was defined with {self.frame_naxes} axes.")
		self.latitude_first = False
		if self.is_sky:
			_require_sky_system(frame)
			self.latitude_first = int(frame.get("LatAxis")) == 1
		if self.latitude_first:
			points = points[:, ::-1]
		self.points = points
		self.mapped = frame_set is not None
		#: from the defining frame to ICRS
		self.to_icrs = ([] if frame_set is None else [frame_set]) + outer

	def vectors(self, positions:np.ndarray) -> np.ndarray:
		''' ICRS unit vectors of ``positions`` (n, 2) of the defining frame '''
		coordinates = positions.T[::-1] if self.latitude_first else positions.T
		return _vectors(_transform(self.to_icrs, coordinates))

	def shape(self):
		if self.kind == _Kind.CIRCLE:
			return self._circle()
		sides = self._box_sides() if self.kind == _Kind.BOX else self._polygon_sides()
		return self._outline(sides)

	def _circle(self):
		centre, edge = self.points
		if self.is_sky:
			middle = _vectors(centre)
			radius = float(_angle(middle, _vectors(edge)))
			def boundary(t):
				return _lon_lat(_ring(middle, radius, 2 * np.pi * t)).T
		else:
			radius = float(np.linalg.norm(edge - centre))
			def boundary(t):
				return centre + radius * np.array([np.cos(2 * np.pi * t), np.sin(2 * np.pi * t)]).T

		image_centre = self.vectors(centre[None, :])[0]
		image = self.vectors(boundary(np.arange(_CIRCLE_SAMPLES) / _CIRCLE_SAMPLES))
		distances = _angle(image_centre, image)
		tolerance = bridge.to_frame_distance(TOLERANCE, _icrs())
		if np.ptp(distances) <= 2 * tolerance:
			return _Circle(image_centre, float(0.5 * (distances.max() + distances.min())))
		# the mapping does not keep it a circle
		return self._outline([(boundary, 8)])

	def _box_sides(self) -> list:
		(x, y), (corner_x, corner_y) = self.points
		if self.is_sky:
			# AST takes the shorter way in longitude from the centre to the corner
			half_width = abs((corner_x - x + math.pi) % (2*math.pi) - math.pi)
			if half_width > math.pi - 1e-10:
				raise _refuse("a box covering every longitude has two separate edges, which one "
				              "polygon cannot follow.")
			half_height = abs(corner_y - y)
			south, north = max(y - half_height, -math.pi/2), min(y + half_height, math.pi/2)
		else:
			half_width, half_height = abs(corner_x - x), abs(corner_y - y)
			south, north = y - half_height, y + half_height
		west, east = x - half_width, x + half_width
		corners = np.array([[west, south], [east, south], [east, north], [west, north]])
		sides = []
		for start, end in zip(corners, np.roll(corners, -1, axis=0)):
			# linear in longitude and latitude: constant latitude or a meridian
			def side(t, start=start, end=end):
				return start + t[:, None] * (end - start)
			pieces = max(1, math.ceil(abs(end[0] - start[0]) / (math.pi/2))) if self.is_sky else 1
			sides.append((side, pieces))
		return sides

	def _polygon_sides(self) -> list:
		sides = []
		for start, end in zip(self.points, np.roll(self.points, -1, axis=0)):
			if self.is_sky:
				a, b = _vectors(start), _vectors(end)
				angle = float(_angle(a, b))
				if angle > math.pi - 1e-9:
					raise _refuse("a polygon side joins two opposite points of the sky.")
				if angle < 1e-12:
					continue
				towards = _unit(b - (a @ b) * a)
				def side(t, a=a, towards=towards, angle=angle):
					return _lon_lat(np.cos(angle * t)[:, None] * a + np.sin(angle * t)[:, None] * towards).T
			else:
				def side(t, start=start, end=end):
					return start + t[:, None] * (end - start)
			sides.append((side, 1))
		return sides

	def _outline(self, sides:list) -> _Polygon:
		''' the polygon whose great circle sides are within TOLERANCE of the image of ``sides`` '''
		tolerance = bridge.to_frame_distance(TOLERANCE, _icrs())
		outline = []
		total = 0
		for side, pieces in sides:
			if self.mapped or not self.is_sky:
				pieces = max(pieces, 8)
			t = np.linspace(0.0, 1.0, pieces + 1)
			for _ in range(40):
				ends = self.vectors(side(t))
				start, end = ends[:-1], ends[1:]
				step = np.diff(t)
				split = _angle(start, end) > math.pi/2
				for fraction in (0.25, 0.5, 0.75):
					point = self.vectors(side(t[:-1] + fraction * step))
					split |= _off_arc(start, end, point) > tolerance
				if not split.any():
					break
				t = np.sort(np.concatenate([t, t[:-1][split] + 0.5 * step[split]]))
				if total + len(t) > _MAX_VERTICES:
					raise _refuse(f"this region needs more than {_MAX_VERTICES} polygon vertices "
					              f"to be within {TOLERANCE} of its boundary.")
			else:
				raise _refuse(f"the sides of a shape here cannot be followed to {TOLERANCE}.")
			outline.append(ends[:-1])
			total += len(ends) - 1
		if not outline:
			raise _refuse("a polygon here has no sides.")
		vertices = np.concatenate(outline)
		# a box side on a pole is a single vertex
		vertices = vertices[_angle(vertices, np.roll(vertices, -1, axis=0)) > 1e-10]
		if len(vertices) < 3:
			raise _refuse("a shape here is too small to write as a polygon.")
		return _Polygon(vertices)


def _require_sky_system(frame:Ast.SkyFrame):
	system = frame.get("System").upper()
	if system not in _SKY_SYSTEMS:
		raise _refuse(f"positions in the '{system}' system depend on where and when they were "
		              f"observed (or the system is unknown), so they are not written as ICRS.")


# ----------------------------------------------------------------------
# the tree: what is included, what is taken away
# ----------------------------------------------------------------------

@dataclass
class _Terms:
	'''
	The union of ``include`` without the union of ``exclude``; an ``include`` of
	``None`` is the whole sky.
	'''
	include: Optional[list]
	exclude: list

	def complement(self) -> "_Terms":
		if self.include is None:
			return _Terms(self.exclude, [])
		if not self.exclude:
			return _Terms(None, self.include)
		raise _refuse("the negation of a difference cannot be written with include and exclude lines.")


def _terms(node:Ast.Region, outer:list) -> _Terms:
	'''
	:param node: a region
	:param outer: the mappings from the current frame of ``node`` to ICRS
	'''
	if node.Class == "CmpRegion":
		frame_set = _frame_set_of(node)
		inner = outer if frame_set is None else [frame_set] + outer
		a, b, *_ = node.decompose()
		operation = RegionOperation(int(bridge.dump_value(node, "Operator")))
		if operation == RegionOperation.XOR:
			raise _refuse("a symmetric difference cannot be written; write 'a - b' and 'b - a' "
			              "separately.")
		first, second = _terms(a, inner), _terms(b, inner)
		if operation == RegionOperation.OR:
			if first.include is None or second.include is None or first.exclude or second.exclude:
				raise _refuse("only a union of shapes can be written: an exclude line would also "
				              "take from the other members of this union.")
			terms = _Terms(first.include + second.include, [])
		else:
			if first.include is not None and second.include is not None:
				raise _refuse("an intersection cannot be written as DS9 region lines.")
			include = first.include if first.include is not None else second.include
			terms = _Terms(include, first.exclude + second.exclude)
		return terms.complement() if node.get("Negated") == "1" else terms

	try:
		kind = _Kind(node.Class)
	except ValueError:
		raise _refuse(f"a '{node.Class}' region cannot be written (circles, boxes, polygons, "
		              f"their unions and differences can).") from None

	leaf = _Leaf(node, kind, outer)
	shape = leaf.shape()
	# the region is the shape, or everything but the shape (negated, or a polygon
	# wound the other way)
	inside = _positions(outer, shape.inside_point()[None, :])
	if node.pointinregion(inside[:, 0]):
		return _Terms([shape], [])
	return _Terms(None, [shape])


# ----------------------------------------------------------------------
# the text
# ----------------------------------------------------------------------

def _check_against_region(region:Ast.Region, to_icrs:list, include:list, exclude:list):
	'''
	Compare what the lines say with AST's membership: at positions beside the
	boundaries, in every shape and around the sky.

	:raises cornish.exc.SerializationNotPossible: they disagree
	'''
	distance = bridge.to_frame_distance(_PROBE_DISTANCE, _icrs())
	shapes = include + exclude
	around = [np.array(v, dtype=float) for v in np.ndindex(3, 3, 3) if v != (1, 1, 1)]
	groups = [(np.array([_unit(v - 1) for v in around]), distance)]
	for shape in shapes:
		points, near = shape.probes(distance)
		groups.append((points, near))
		groups.append((np.array([shape.inside_point(), -shape.middle()]), near))

	def said(points:np.ndarray) -> np.ndarray:
		inside = np.zeros(len(points), dtype=bool)
		for shape in include:
			inside |= shape.contains(points)
		for shape in exclude:
			inside &= ~shape.contains(points)
		return inside

	def differs(points:np.ndarray) -> list:
		native = _positions(to_icrs, points)
		expected = said(points)
		return [bool(region.pointinregion(native[:, i])) != expected[i] for i in range(len(points))]

	for probes, near in groups:
		for point, wrong in zip(probes, differs(probes)):
			# AST's polygon containment has isolated wrong answers: the neighbours must agree
			if wrong and all(differs(_ring(point, near / 4, np.arange(4) * np.pi / 2))):
				lon, lat = _degrees(point[None, :])[:, 0]
				raise _refuse(f"the text made for this region disagrees with it at ICRS "
				              f"({lon:.6f}, {lat:.6f}), so it is not returned.")


def to_ds9(region:Ast.Region) -> str:
	'''
	The DS9 region file text, in ``icrs``, of a pyast region.

	:raises cornish.exc.SerializationNotPossible: the region cannot be written
	'''
	if not bridge.is_sky(region) or region.Naxes != 2:
		raise _refuse("only a region on the sky can be written.")
	frame = region.getregionframe()
	_require_sky_system(frame)
	conversion = frame.convert(_icrs(), "")
	if conversion is None:
		raise _refuse("AST cannot convert this region's frame to ICRS.")
	to_icrs = [conversion]

	terms = _terms(region, to_icrs)
	if terms.include is None:
		raise _refuse("this region is everything outside one or more shapes (it is negated, or "
		              "a polygon wound the other way), and DS9 has no line for the whole sky to "
		              "take them from.")
	_check_against_region(region, to_icrs, terms.include, terms.exclude)

	lines = ["# Region file format: DS9", "icrs"]
	lines.extend(shape.line() for shape in terms.include)
	lines.extend("-" + shape.line() for shape in terms.exclude)
	return "\n".join(lines) + "\n"
