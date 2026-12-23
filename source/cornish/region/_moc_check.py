
'''
The check every MOC made from a region passes before it is returned.

AST's ``astAddRegion`` can return nearly the whole sky, or too much of it,
instead of the region (a side on or near longitude 0, 90, 180 or 270), or an
empty map (a region covering all but a part too small to hold a cell centre),
with no error.
'''

from __future__ import annotations # remove in Python 3.10

import math
from typing import Callable

import numpy as np
import astropy.units as u
import starlink.Ast as Ast

from .. import _pyast_bridge as bridge
from ..exc import IncorrectMOC, UnsupportedASTClass
from .._registry import region_from_ast

#: how far, in degrees of longitude, the second attempt moves the sides inward (36 mas)
_INWARD_DEGREES = 1e-5
#: positions spread over the whole sky; a map of the wrong part of it shows on them
_SKY_POINTS = 4096
#: points asked of AST along the boundary, and how many of them positions are taken beside
_MESH_POINTS = 2000
_BESIDE = 200

def checked_cells(ast_region:Ast.Region, make:Callable[[Ast.Region], Ast.Moc]) -> Ast.Moc:
	'''
	``make(ast_region)``, the MOC of a region, checked against the region.

	A map that fails is made again from the part of the region that is also
	inside two copies of it, moved east and west by 1e-5 degrees, so every side
	along a meridian lies that far inward. ``ast_region`` is not changed.

	:raises cornish.exc.IncorrectMOC: both maps disagree with the region
	'''
	cells = make(ast_region) # first: this is where AST refuses a region not on the sky
	region = _sky_part(ast_region)
	if _agrees(region, cells):
		return cells

	failure = None
	try:
		cells = make(_moved_inward(region))
	except Ast.AstError as e:
		failure = e # AST cannot make the map of this copy; reported below
	else:
		# for a region with no width the copy is empty, which no check can fault
		if cells.MocLength and _agrees(region, cells):
			return cells

	raise IncorrectMOC(
		f"No MOC was made of this {_describe(region)}: AST's astAddRegion returned a map that does "
		f"not match the region, and no better one with its sides moved {_INWARD_DEGREES} degrees inward. "
		"It is known to do this for a side on or near longitude 0, 90, 180 or 270, and for a "
		"region covering all but a part smaller than a cell. (A 'min_order' coarser than the "
		"default can also miss parts of a region.)") from failure

def _moved_inward(region:Ast.Region) -> Ast.Region:
	''' The part of ``region`` also inside two copies of it, moved east and west. '''
	icrs = Ast.SkyFrame("System=ICRS")
	in_icrs = region.mapregion(region.getregionframe().convert(icrs), icrs)
	shift = bridge.to_frame_distance(_INWARD_DEGREES, icrs)
	east, west = (in_icrs.mapregion(Ast.ShiftMap([d, 0.0]), icrs) for d in (shift, -shift))
	return Ast.CmpRegion(in_icrs, Ast.CmpRegion(east, west, Ast.AND), Ast.AND)

def _sky_part(ast_region:Ast.Region) -> Ast.Region:
	''' The region on its two sky axes alone, which is what AST makes a MOC of. '''
	if ast_region.Naxes == 2:
		return ast_region
	axes = []
	for name in ("IsLonAxis", "IsLatAxis"):
		for axis in range(1, ast_region.Naxes + 1):
			try:
				if int(ast_region.get(f"{name}({axis})")):
					axes.append(axis)
					break
			except Ast.BADAT:
				pass # only the axes of a sky frame have this attribute
	return ast_region.pickaxes(axes)[0]

def _agrees(region:Ast.Region, cells:Ast.Moc) -> bool:
	'''
	Whether ``cells`` is a map of ``region``, to within what its cell size explains:
	the area, where the region has one, and positions clear of the boundary.
	'''
	cell = math.sqrt(4 * math.pi / (12 * 4**cells.MaxOrder)) # radians
	to_region = Ast.SkyFrame("System=ICRS").convert(region.getregionframe())

	def inside(points:np.ndarray) -> np.ndarray:
		return region.tran(to_region.tran(points))[0] != Ast.BAD

	# equally spaced in area (a Fibonacci lattice)
	k = np.arange(_SKY_POINTS) + 0.5
	points = [np.array([(k * math.pi * (3 - math.sqrt(5))) % (2 * math.pi), np.arcsin(1 - 2 * k / _SKY_POINTS)])]

	mesh = _boundary(region)
	if mesh is not None:
		mesh = to_region.tran(mesh, False)
		# both sides of the boundary, for a region too small for the lattice
		points.append(_around(mesh[:, ::max(mesh.shape[1] // _BESIDE, 1)], (2.5 * cell, 6 * cell), 4))
		area = _area(region)
		if area is not None:
			mapped = (float(cells.MocArea) * u.arcmin**2).to_value(u.sr)
			# only the cells the boundary passes through may be judged either way
			if abs(mapped - area) > _length(region, mesh) * cell + 4 * cell**2:
				# a polygon whose sides cross has no area to compare with
				if not (region.Class == "Polygon" and _sides_cross(region)):
					return False

	points = np.hstack(points)
	in_region = inside(points)
	differ = in_region != (cells.tran(points)[0] != Ast.BAD)
	# Along the boundary the map may rightly differ, so a difference counts only
	# two cells or more from it: no mesh point that near, and the region the same
	# all round the position (which also passes over the isolated positions that
	# AST's polygons test wrongly).
	points, in_region = points[:, differ], in_region[differ]
	if mesh is not None and points.size:
		clear = ~_near(points, mesh, 2 * cell)
		points, in_region = points[:, clear], in_region[clear]
	if not points.size:
		return True
	radii = tuple(f * cell for f in (0.25, 0.5, 1.0, 1.5, 2.0))
	ring = _around(points, radii, 16)
	same = inside(ring).reshape(len(radii) * 16, -1) == in_region
	return not same.all(axis=0).any()

def _boundary(region:Ast.Region) -> np.ndarray:
	''' Points along the boundary, in the region's frame, or None for one that has no mesh. '''
	fine = region.copy()
	fine.MeshSize = _MESH_POINTS
	try:
		return fine.getregionmesh(True)
	except Ast.AstError:
		return None # an empty or unbounded region has no boundary to look along

def _sides_cross(polygon:Ast.Region) -> bool:
	''' Whether any two sides of a sky polygon cross. '''
	vertices = polygon.getregionpoints()
	if int(polygon.get("LatAxis")) == 1:
		vertices = vertices[::-1]
	start = _vectors(vertices)
	end = np.roll(start, -1, axis=0)
	normal = np.cross(start, end)
	count = len(start)
	for i in range(0, count, 100):
		rows = slice(i, i + 100)
		# great circle arcs AB and CD cross when these four have one sign
		acb, bda = -normal[rows] @ start.T, normal[rows] @ end.T
		cbd, dac = -(end[rows] @ normal.T), start[rows] @ normal.T
		cross = (acb * bda > 0) & (acb * cbd > 0) & (acb * dac > 0)
		# sides that share a vertex touch there and do not cross
		apart = (np.arange(count) - np.arange(count)[rows, None]) % count
		if np.any(cross & (apart > 1) & (apart < count - 1)):
			return True
	return False

def _length(region:Ast.Region, mesh:np.ndarray) -> float:
	'''
	The length in radians of the boundary, erring high: from the spacing of the
	mesh points (2, n), and no less than the circumference of the bounding circle,
	since across a thin region the nearest mesh point is on the other side.
	'''
	vectors = _vectors(mesh)
	nearest = []
	for i in range(0, len(vectors), max(len(vectors) // _BESIDE, 1)): # a sample of the spacings
		distance = np.linalg.norm(vectors - vectors[i], axis=1)
		distance[i] = np.inf
		nearest.append(distance.min())
	length = len(vectors) * float(np.median(nearest))
	radius = region.getregiondisc()[1]
	if radius == Ast.BAD:
		return length
	return max(length, 2 * math.pi * math.sin(min(radius, math.pi / 2)))

def _near(points:np.ndarray, mesh:np.ndarray, radius:float) -> np.ndarray:
	''' Which of ``points`` (2, n) are within ``radius`` radians of a point of ``mesh``. '''
	vectors, boundary = _vectors(points), _vectors(mesh)
	near = np.zeros(len(vectors), dtype=bool)
	for start in range(0, len(boundary), 100):
		separation = np.linalg.norm(vectors[:, None, :] - boundary[start:start + 100], axis=2)
		near |= (separation < radius).any(axis=1)
	return near

def _area(region:Ast.Region) -> float:
	''' The area of the region in steradians, or None for one whose area cornish does not compute. '''
	try:
		return region_from_ast(region).area.to_value(u.sr)
	except (NotImplementedError, UnsupportedASTClass):
		return None

def _vectors(points:np.ndarray) -> np.ndarray:
	''' Unit vectors (n, 3) of (2, n) longitudes and latitudes in radians. '''
	lon, lat = points
	return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]).T

def _around(points:np.ndarray, radii:tuple, directions:int) -> np.ndarray:
	'''
	The positions at each of ``radii`` (radians) from each of ``points`` (2, n),
	in ``directions`` equally spaced directions: (2, len(radii)*directions*n),
	the points varying fastest.
	'''
	lon, lat = points
	centre = _vectors(points)
	east = np.array([-np.sin(lon), np.cos(lon), np.zeros_like(lon)]).T
	north = np.cross(centre, east)
	found = []
	for radius in radii:
		for i in range(directions):
			angle = 2 * math.pi * i / directions
			found.append(math.cos(radius) * centre +
			             math.sin(radius) * (math.cos(angle) * east + math.sin(angle) * north))
	x, y, z = np.vstack(found).T
	return np.array([np.arctan2(y, x) % (2 * math.pi), np.arcsin(np.clip(z, -1, 1))])

def _describe(region:Ast.Region) -> str:
	''' The class and bounding circle of a region, to say which one it is. '''
	centre, radius = region.getregiondisc()
	if radius == Ast.BAD:
		return f"{region.Class} region"
	lon, lat = bridge.from_frame_units(np.array(centre).reshape(2, 1), region)[0]
	return (f"{region.Class} region (bounding circle at ({lon:.6f}, {lat:.6f}), radius "
	        f"{bridge.from_frame_distance(radius, region):.6g} degrees)")
