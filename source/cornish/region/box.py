
'''
Notes.

From the AST documentation: "The Box class does not define any new attributes beyond those
which are applicable to all Regions.", i.e. for AST, there is nothing special about a box
beyond a specific means to define it, i.e. a corner and center or two corner points.
'''

from __future__ import annotations # remove in Python 3.10

import math
import re
import logging
from typing import Union, Iterable

import numpy as np
import starlink
import starlink.Ast as Ast
import astropy
import astropy.units as u
from astropy.coordinates import SkyCoord

from .region import ASTRegion, DEFAULT_UNCERTAINTY
from ..mapping import ASTMapping
from ..mapping import ASTFrame, ASTFrameSet
from .. import _pyast_bridge as bridge
from .._registry import register_region

__all__ = ["ASTBox"]

CENTRE_CORNER = 0
CORNER_CORNER = 1

logger = logging.getLogger("cornish")

@register_region("Box")
class ASTBox(ASTRegion):
	'''
	ASTBox is an ASTRegion that represents a box with sides parallel to the axes of an ASTFrame.

	Boxes are created via the factory class methods:

	.. code-block:: python

		b = ASTBox.fromCentreAndCorner(frame, centre=..., corner=...)
		b = ASTBox.fromCorners(frame, corners=(c1, c2))
		b = ASTBox(ast_box)   # where ast_box is an existing Ast.Box object

	Points can be given in any of the bridge-accepted forms — SkyCoord, Quantity
	pairs, or two-element containers of bare values (read as degrees on sky
	frames, native units otherwise), e.g.

	.. code-block:: python

		(1,2)
		[1,2]
		np.array([1,2])

	The 'frame' parameter may be a cornish or ``starlink.Ast`` frame, frame set
	(the current frame governs), or region.

	A Box is similar to an Interval, the only real difference being that the Interval
	class allows some axis limits to be unspecified. Note, a Box will only look like a box
	if the Frame geometry is approximately flat. For instance, a Box centered close to a pole
	in a SkyFrame will look more like a fan than a box (the Polygon class can be used to
	create a box-like region close to a pole).

	:param ast_object: an existing object of type :class:`starlink.Ast.Box`
	'''
	def __init__(self, ast_object:starlink.Ast.Box=None):

		if not isinstance(ast_object, Ast.Box):
			raise TypeError(f"An ASTBox can only be initialized with a starlink.Ast.Box object (got '{type(ast_object)}'); use the fromCentreAndCorner/fromCorners factory methods to create new boxes.")

		super().__init__(ast_object=ast_object)

	@classmethod
	def fromCentreAndCorner(cls, frame:Union[Ast.Frame, ASTFrame], centre:Iterable=None, corner:Iterable=None, center:Iterable=None,
	                        uncertainty:Union[None, float, u.Quantity, ASTRegion, Ast.Region]=DEFAULT_UNCERTAINTY) -> ASTBox:
		'''
		Create a new ASTBox object defined by the provided corner and centre points.

		:param frame: the frame the provided points lie in; accepts cornish or ``starlink.Ast`` frames, frame sets (current frame governs), or regions
		:param centre: the coordinate of the point at the centre of the box in the frame provided
		:param corner: the coordinate of the point at any corner of the box in the frame provided
		:param center: synonym for 'centre', ignored if 'centre' is defined
		:param uncertainty: uncertainty of the boundary: a Quantity (angular, sky frames only), a number (degrees on sky frames), or a Region; omit for the 1 arcsec default (sky frames), or pass ``None`` explicitly for AST's internal default
		'''
		if center is not None and centre is None:
			centre = center

		if frame is None:
			raise ValueError("A frame the region is defined in must be provided.")
		elif not all([x is not None for x in [centre, corner]]):
			raise ValueError("Both a corner and centre coordinates must be provided to define this box region.")

		f = bridge._unwrap(frame) # frame sets and regions are legal: the current/encapsulated frame governs
		c = bridge.to_frame_units(centre, f, squeeze=True)
		k = bridge.to_frame_units(corner, f, squeeze=True)

		if uncertainty is DEFAULT_UNCERTAINTY and not bridge.is_sky(f):
			uncertainty = None # the angular 1 arcsec default is meaningless on a basic frame; AST's internal default governs
		unc_region = bridge.as_uncertainty_region(uncertainty, f, c)

		# pyast SILENTLY IGNORES the `unc=` keyword on region constructors and
		# rejects a positional None, so the uncertainty region must be appended
		# POSITIONALLY and only when non-None (SPEC-04A §8 / D15). Do not "clean
		# this up" into the kwarg form — it parses fine and silently drops the
		# uncertainty.
		args = (f, CENTRE_CORNER, c, k) + ((unc_region,) if unc_region is not None else ())
		box = ASTBox(ast_object=Ast.Box(*args))
		box._uncertainty = uncertainty
		return box

	@classmethod
	def fromCorners(cls, frame:Union[Ast.Frame, ASTFrame], corners:Iterable[Iterable]=None,
	                uncertainty:Union[None, float, u.Quantity, ASTRegion, Ast.Region]=DEFAULT_UNCERTAINTY) -> ASTBox:
		'''
		Create a new ASTBox object defined by two corner points.

		:param frame: the frame the provided points lie in; accepts cornish or ``starlink.Ast`` frames, frame sets (current frame governs), or regions
		:param corners: a collection (list, tuple, array, etc.) of coordinates of two opposite corners of the box in the frame provided
		:param uncertainty: uncertainty of the boundary: a Quantity (angular, sky frames only), a number (degrees on sky frames), or a Region; omit for the 1 arcsec default (sky frames), or pass ``None`` explicitly for AST's internal default
		'''
		if frame is None:
			raise ValueError("A frame the region is defined in must be provided.")
		if corners is None:
			raise ValueError("Two corner coordinates must be provided to define this box region.")

		c1 = corners[0]
		c2 = corners[1]

		if not all([x is not None for x in [c1, c2]]):
			raise ValueError("Two corner coordinates must be provided to define this box region.")

		f = bridge._unwrap(frame) # frame sets and regions are legal: the current/encapsulated frame governs
		p1 = bridge.to_frame_units(c1, f, squeeze=True)
		p2 = bridge.to_frame_units(c2, f, squeeze=True)

		if uncertainty is DEFAULT_UNCERTAINTY and not bridge.is_sky(f):
			uncertainty = None # the angular 1 arcsec default is meaningless on a basic frame; AST's internal default governs
		unc_region = bridge.as_uncertainty_region(uncertainty, f, p1)

		# pyast SILENTLY IGNORES the `unc=` keyword on region constructors and
		# rejects a positional None, so the uncertainty region must be appended
		# POSITIONALLY and only when non-None (SPEC-04A §8 / D15). Do not "clean
		# this up" into the kwarg form — it parses fine and silently drops the
		# uncertainty.
		args = (f, CORNER_CORNER, p1, p2) + ((unc_region,) if unc_region is not None else ())
		box = ASTBox(ast_object=Ast.Box(*args))
		box._uncertainty = uncertainty
		return box

	@property
	def centre(self) -> np.ndarray:
		'''
		Returns the location of the Box's centre as a coordinate pair, in degrees if a sky frame.

		:returns: a Numpy array of points (axis1, axis2)
		'''
		# 'getregionpoints' returns two points: (the centre, a corner)
		centre_point, corner_point = bridge.from_frame_units(self.astObject.getregionpoints(), self.astObject)
		return centre_point

	@property
	def center(self) -> np.ndarray:
		'''
		Returns "self.centre". This is a British library, after all.
		'''
		return self.centre

	@property
	def corner(self) -> np.ndarray:
		'''
		Returns the location of one of the box's corners as a coordinate pair, in degrees if a sky frame.

		:returns: a Numpy array of points (axis1, axis2)
		'''
		centre_point, corner_point = bridge.from_frame_units(self.astObject.getregionpoints(), self.astObject)
		return corner_point

	def corners(self, mapping=None) -> np.ndarray:
		'''
		Returns all four corners of the box, mapped through the provided frame set.

		The corners are computed in this box's own frame from its centre/corner
		definition, transformed with the frame set's forward mapping, and
		returned in the frame set's current frame units (degrees for sky).

		:param mapping: an :class:`ASTFrameSet` (or ``starlink.Ast.FrameSet``) whose base frame matches this box's frame
		:returns: an array of four points, shape (4, 2)
		'''
		if mapping is None:
			raise ValueError("A frame set must be provided to return a list of corner points.")
		ast_mapping = bridge._unwrap(mapping)
		if not isinstance(ast_mapping, Ast.FrameSet):
			raise TypeError(f"The 'mapping' parameter must be a frame set (an object with base and current frames); got '{type(mapping)}'.")

		base = ast_mapping.getframe(Ast.BASE)       # live pointers, used read-only (V2)
		current = ast_mapping.getframe(Ast.CURRENT)

		# build the four corners in this box's own frame
		centre_point, corner_point = bridge.from_frame_units(self.astObject.getregionpoints(), self.astObject)
		d_x, d_y = corner_point - centre_point
		corner_points = np.array([
			[centre_point[0] - d_x, centre_point[1] - d_y],
			[centre_point[0] - d_x, centre_point[1] + d_y],
			[centre_point[0] + d_x, centre_point[1] + d_y],
			[centre_point[0] + d_x, centre_point[1] - d_y]
		])

		pts = bridge.to_frame_units(corner_points, base)
		out = ast_mapping.tran(pts, True)
		return bridge.from_frame_units(out, current) # norm owns any wrapping

	def toPolygon(self, npoints=200, maxerr:astropy.units.Quantity=0.1*u.arcsec) -> ASTPolygon:
		'''
		Returns an ASTPolygon that describes this box in the same frame.

		The sides of a polygon on the sky are great circles, while two sides of a
		sky box are lines of constant latitude (in the frame the box was defined
		in). Vertices are added along those two sides until the polygon is within
		``maxerr`` of them. No vertices are added to the other two sides, which
		are great circles, nor where the corners are enough (a side on the
		equator, or a side short enough). The box itself is not changed. In a box
		mapped by more than a rotation of the sphere every side is followed, as far
		as points a quarter of the way along each arc show its shape.

		A box in a frame that is not on the sky, or mapped to the sky from such a
		frame, gives the polygon of its four corners.

		A NEGATED box polygonizes to the complement: the same vertices, wound
		the other way.

		:param npoints: ignored
		:param maxerr: the largest distance allowed between a constant latitude
			side and the polygon (an angle; sky boxes only)
		:raises ValueError: the box covers every longitude, or no polygon
			through these vertices reproduces it
		'''
		if bridge.is_sky(self.astObject):
			frame_set, frame, points = self._definingPoints()
			if bridge.is_sky(frame):
				if self.isNegated:
					return self._complementPolygon(maxerr)
				return self._orientedPolygon(self._outline(frame_set, frame, points, maxerr))

		return self._cornerPolygon()

	def _complementPolygon(self, maxerr) -> ASTPolygon:
		'''
		:meth:`toPolygon` of a negated sky box: the polygon of the box, wound the
		other way. Only the box itself can be checked against its polygon: every
		point outside its bounding circle is a member of the complement.
		'''
		from .polygon import ASTPolygon # avoid circular import
		ast_box = self.astObject.copy()
		ast_box.negate()
		box = ASTBox(ast_object=ast_box)
		polygon = ASTPolygon(frame=self, points=box.toPolygon(maxerr=maxerr).points[::-1])
		if polygon.astObject.pointinregion(box._interiorProbePoint()):
			raise ValueError("toPolygon: no polygon through the boundary points reproduces this region "
			                 "(AST takes its inside for part of it, wound either way).")
		polygon.wcs = self.wcs
		return polygon

	def _cornerPolygon(self) -> ASTPolygon:
		''' The polygon of the four corners, in the frame of this region. '''
		centre_point, corner_point = bridge.from_frame_units(self.astObject.getregionpoints(), self.astObject)
		d_x, d_y = centre_point - corner_point

		polygon_points = np.array([
			[centre_point[0] - d_x, centre_point[1] - d_y],
			[centre_point[0] - d_x, centre_point[1] + d_y],
			[centre_point[0] + d_x, centre_point[1] + d_y],
			[centre_point[0] + d_x, centre_point[1] - d_y]
		])

		return self._orientedPolygon(polygon_points)

	def _outline(self, frame_set, frame, points, maxerr) -> np.ndarray:
		'''
		The vertices of :meth:`toPolygon` for a sky box, in degrees in the frame
		of this region; the arguments are those of :meth:`_definingPoints`.
		'''
		if not isinstance(maxerr, u.Quantity):
			raise TypeError(f"'maxerr' must be an angular astropy Quantity (got '{type(maxerr).__name__}').")
		if not (maxerr.isscalar and maxerr.unit.physical_type == "angle"):
			raise ValueError(f"'maxerr' must be a scalar angular Quantity (got {maxerr!r}).")
		if not (np.isfinite(maxerr.value) and maxerr.value > 0):
			raise ValueError(f"'maxerr' must be positive and finite (got {maxerr!r}).")
		tolerance = bridge.to_frame_distance(maxerr, self.astObject)

		(centre_lon, centre_lat), (corner_lon, corner_lat) = points
		# AST takes the shorter way in longitude from the centre to the corner
		half_width = abs((corner_lon - centre_lon + math.pi) % (2*math.pi) - math.pi)
		half_height = abs(corner_lat - centre_lat)
		if half_width > math.pi - 1e-10:
			raise ValueError("toPolygon: a box covering every longitude has two separate edges, "
			                 "which one polygon cannot follow.")
		west, width = centre_lon - half_width, 2 * half_width

		def side(latitude:float) -> list:
			''' The vertices of the side at ``latitude``, west to east, as (lon, lat). '''
			distance = abs(latitude)
			if math.pi/2 - distance < 1e-10:
				return [(west, latitude), (west + width, latitude)] # both ends of the side are the pole
			# A great circle arc between two points of a parallel, dlon apart, is
			# furthest from it half way, at atan(tan(lat) / cos(dlon/2)).
			step = math.pi
			if distance + tolerance < math.pi/2:
				step = 2 * math.acos(math.tan(distance) / math.tan(distance + tolerance))
			if step == 0:
				raise ValueError(f"'maxerr' {maxerr} is too small to compute with.")
			# and no arc may reach half way round, where its great circle is undefined
			count = max(math.ceil(width / step), int(width // math.pi) + 1)
			return [(west + width * i / count, latitude) for i in range(count + 1)]

		north_latitude = min(centre_lat + half_height, math.pi/2)
		south_latitude = max(centre_lat - half_height, -math.pi/2)
		north, south = side(north_latitude), side(south_latitude)
		north_pole = math.pi/2 - abs(north_latitude) < 1e-10
		south_pole = math.pi/2 - abs(south_latitude) < 1e-10
		if north_pole and south_pole:
			# a lune: each meridian side needs a vertex between the poles
			middle = (north_latitude + south_latitude) / 2
			outline = np.array([north[0], (west + width, middle), south[-1], (west, middle)]).T
		else:
			outline = np.array(north + south[::-1]).T
		defined_latitude_first = int(frame.get("LatAxis")) == 1

		def mapped(vertices:np.ndarray) -> np.ndarray:
			''' (lon, lat) of the defining frame in the frame of this region, in its axis order. '''
			if defined_latitude_first:
				vertices = vertices[::-1]
			return vertices if frame_set is None else frame_set.tran(vertices, True)

		if frame_set is not None:
			outline = self._followMapping(outline, mapped, tolerance, maxerr)
		# a side on a pole is one vertex
		repeated = []
		if north_pole and not south_pole:
			repeated.append(1)
		if south_pole and not north_pole:
			repeated.append(outline.shape[1] - 1)
		if repeated:
			outline = np.delete(outline, repeated, axis=1)
		return bridge.from_frame_units(mapped(outline), self.astObject)

	def _followMapping(self, outline:np.ndarray, mapped, tolerance:float, maxerr) -> np.ndarray:
		'''
		Halve the sides of ``outline`` (in the defining frame, where each is linear
		in longitude and latitude) until the image of each is within ``tolerance``
		of the great circle between its ends. A rotation keeps great circles, so
		adds nothing to what the defining frame needs; another mapping need not.
		Each side is tested at its quarter points, so a mapping that wiggles on a
		scale shorter than that is not followed.
		'''
		latitude_first = int(self.astObject.get("LatAxis")) == 1

		def vectors(vertices:np.ndarray) -> np.ndarray:
			lon, lat = mapped(vertices)[::-1] if latitude_first else mapped(vertices)
			return np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)]).T

		for _ in range(30):
			step = np.roll(outline, -1, axis=1) - outline
			start = vectors(outline)
			normal = np.cross(start, np.roll(start, -1, axis=0))
			length = np.linalg.norm(normal, axis=1)
			split = np.zeros(outline.shape[1], dtype=bool)
			for fraction in (0.25, 0.5, 0.75):
				point = vectors(outline + fraction * step)
				away = np.abs(np.sum(point * normal, axis=1)) / np.where(length > 1e-12, length, 1)
				away = np.where(length > 1e-12, away, np.linalg.norm(point - start, axis=1))
				split |= away > tolerance * (1 + 1e-6) + 1e-12
			if not split.any():
				return outline
			where = np.nonzero(split)[0]
			outline = np.insert(outline, where + 1, outline[:, where] + 0.5 * step[:, where], axis=1)
			if outline.shape[1] > 10**6:
				break
		raise ValueError(f"toPolygon: the sides of this mapped box can't be followed to {maxerr}.")

	def _definingPoints(self) -> tuple:
		'''
		The box as it was defined, the only place where its sides follow the axes:
		``(frame_set, frame, points)``, with ``frame`` the defining frame,
		``frame_set`` the mapping from it to the frame of this region (None for a
		box never mapped), and ``points`` the centre and a corner, one per row,
		longitude first on a sky frame.
		'''
		try:
			frame_set_dump = bridge.dump_value(self.astObject, "FrmSet")
		except KeyError:
			# never mapped: the current frame is the defining one
			frame_set = None
			frame = self.astObject.getregionframe()
			points = self.astObject.getregionpoints().T
		else:
			# pyast has no astGetRegionFrameSet, and getregionpoints() answers in
			# the current frame, so both are read from the dump
			from ..channel.channel_io import ListSource # avoid circular import
			frame_set = Ast.Channel(ListSource(frame_set_dump), None).read()
			frame = frame_set.getframe(Ast.BASE)
			values = re.findall(r"X(\d+) = (\S+)", bridge.dump_value(self.astObject, "Points"))
			points = np.array([float(value) for _, value in sorted(values, key=lambda v: int(v[0]))]).reshape(2, 2)
		if bridge.is_sky(frame) and int(frame.get("LatAxis")) == 1:
			points = points[:, ::-1]
		return frame_set, frame, points

	@property
	def area(self) -> u.Quantity:
		'''
		The area of the box within its frame (e.g. on a Cartesian plane or sphere).

		On a sky frame, the area of what :meth:`containsPoint` calls inside (the
		full sky minus the box, if negated). Two sides of a box are lines of
		constant latitude, in the frame the box was defined in, so this differs
		from the area of :meth:`toPolygon`.
		'''
		frame = self.frame() # create variable here as frame() creates a copy

		if frame.isSkyFrame:
			_, defining_frame, points = self._definingPoints()
			if not bridge.is_sky(defining_frame):
				raise NotImplementedError("The area of a box mapped to the sky from a frame that is not "
				                          "a sky frame has not been written.")
			(centre_lon, centre_lat), (corner_lon, corner_lat) = points
			# AST takes the shorter way in longitude from the centre to the corner
			half_width = abs((corner_lon - centre_lon + math.pi) % (2*math.pi) - math.pi)
			half_height = abs(corner_lat - centre_lat)
			south = max(centre_lat - half_height, -math.pi/2)
			north = min(centre_lat + half_height, math.pi/2)
			area = 2 * half_width * (math.sin(north) - math.sin(south))
			if self.isNegated:
				area = 4 * math.pi - area
			return (area * u.sr).to(u.deg * u.deg)

		elif frame.system == 'Cartesian' and frame.domain == "GRID":

			centre_point, corner_point = self.astObject.getregionpoints().T # native units; no conversion
			half_dx, half_dy = centre_point - corner_point
			return abs(2 * half_dx) * abs(2 * half_dy) * u.pixel * u.pixel

		else:
			raise NotImplementedError(f"The area computation and units for a frame with .system='{frame.system}' and/or .domain='{frame.domain}' has not been written.")
