
from __future__ import annotations # remove in Python 3.10

import os
import math
import itertools
import logging
import numbers
import warnings
from typing import Union, Iterable

import starlink.Ast as Ast
import astropy.units as u
import astropy
import numpy as np

from .box import ASTBox
from .region import ASTRegion
from ._footprint_check import check_footprint, check_image_on_sky
from ..mapping import ASTFrame, ASTSkyFrame, ASTFrameSet
from .. import _pyast_bridge as bridge
from .._validation import as_integer
from .._registry import register_region
from ..exc import CornishError

__all__ = ["ASTPolygon"]

logger = logging.getLogger('cornish')

@register_region("Polygon")
class ASTPolygon(ASTRegion):
	'''
	ASTPolygon is an ASTRegion that represents a polygon, a collection of vertices on a sphere in a 2D plane.

	Accepted signatures for creating an ASTPolygon:

	.. code-block:: python

		p = ASTPolygon(frame=frame, points=points)
		p = ASTPolygon(fits_header=fits_header, points=points)  # get the frame from the FITS header provided
		p = ASTPolygon(ast_object)           # where ast_object is a starlink.Ast.Polygon object

	Points may be provided in any of the bridge-accepted forms — SkyCoords,
	Quantities, bare arrays (read as degrees on sky frames, native units
	otherwise) — as a list of coordinate points, e.g.

	.. code-block:: python

		[(x1, y1), (x2, y2), ... , (xn, yn)]

	or as two parallel arrays, e.g.

	.. code-block:: python

		[[x1, x2, x3, ..., xn], [y1, y2, y3, ..., yn]]

	A string format that can be parsed as above is also accepted, e.g.:

	.. code-block::

	    "((131.758,5.366),(131.759,3.766),(132.561,3.767),(133.363,3.766),(133.364,5.366),(132.577,5.367))"

	:param ast_object: create a new ASTPolygon from an existing :class:`starlink.Ast.Polygon` object
	:param frame: the frame the provided points lie in — a cornish or ``starlink.Ast`` frame, frame set (current frame governs), or region
	:param points: points that describe the polygon, may be a list of pairs of points or two parallel arrays of axis points
	:param fits_header: a FITS header whose WCS frame set defines the polygon's frame (the points are then sky coordinates in degrees)
	:returns: Returns a new ``ASTPolygon`` object.
	'''
	def __init__(self, ast_object:Ast.Polygon=None,
				 frame:Union[ASTFrame, Ast.Frame, ASTRegion, Ast.Region]=None,
				 points=None,
				 fits_header=None):

		if ast_object is not None:
			if any([frame is not None, points is not None, fits_header is not None]):
				raise ValueError("Cannot specify 'ast_object' along with any other parameter.")
			# test object
			if isinstance(ast_object, Ast.Polygon):
				super().__init__(ast_object=ast_object)
				return
			else:
				raise TypeError("The 'ast_object' provided was not of type starlink.Ast.Polygon.")

		if points is None:
			raise ValueError("A list of points must be provided to create a polygon. This doesn't seem like an unreasonable request.")

		# Get the frame from the FITS header
		wcs_frameset = None
		if fits_header is not None:
			if frame is not None:
				raise ValueError("Provide the frame via the 'frame' parameter or the FITS header, but not both.")
			wcs_frameset = ASTFrameSet.fromFITSHeader(fits_header=fits_header) # raises FrameNotFoundException
			frame = wcs_frameset # the current (sky) frame governs point interpretation

		if frame is None:
			raise ValueError("A frame must be provided (via 'frame' or 'fits_header').")

		ast_frame = bridge._unwrap(frame) # frame sets and regions are legal: the current/encapsulated frame governs

		pts = bridge.to_frame_units(points, ast_frame) # -> (naxes, npoints), the parallel form Ast.Polygon wants

		# A polygon needs at least three vertices: two points do not a polygon
		# make, and the square two-point case is inherently ambiguous (D3 note —
		# polygons refuse it rather than interpret it).
		if pts.shape[1] < 3:
			raise ValueError(f"A polygon requires at least 3 vertices ({pts.shape[1]} provided); "
			                 f"note that two points are ambiguous (pairs vs. parallel axes) and are always refused.")

		super().__init__(ast_object=Ast.Polygon(ast_frame, pts))
		if wcs_frameset is not None:
			self.wcs = wcs_frameset # SPEC-04 §2

	@staticmethod
	def fromFITSFilepath(path:Union[str,os.PathLike]=None, hdu:int=1):
		'''
		Create a polygon bounding the region of a 2D image.

		:param path: the path to the FITS file
		:param hdu: the HDU to open, 1-based: first HDU = 1
		'''
		hdu = as_integer(hdu, "hdu")
		if hdu < 1:
			# guard the 0-based-indexing guess: hdu-1 == -1 would silently
			# wrap around to the LAST extension via Python list indexing
			raise ValueError(f"'hdu' is 1-based — the first HDU is 1 (got {hdu}).")
		with astropy.io.fits.open(path) as hdu_list:
			if hdu > len(hdu_list):
				raise ValueError(f"'hdu' is {hdu} but the file contains only {len(hdu_list)} HDU(s).")
			polygon = ASTPolygon.fromFITSHeader(hdu_list[hdu-1].header)
		return polygon

	@staticmethod
	def fromFITSHeader(header=None, maxerr:astropy.units.Quantity=1.0*u.arcsec, maxvert:int=200):
		'''
		Creates an ASTPolygon in a sky frame that bounds the field described by
		a FITS header. The header must describe a 2D image and contain WCS
		information.

		Implementation (SPEC-04 §3): the pixel bounding box is mapped directly
		into the sky frame with ``astMapRegion``; when AST returns an exact
		polygon that validates against probe points along the pixel boundary,
		that (typically 4-vertex) polygon is returned. For pathological WCS
		(all-sky projections, discontinuity-crossing fields, heavy distortion)
		the method falls back to the boundary-mesh + downsize recipe.

		The returned polygon carries the pixel<->world frame set in ``.wcs``.

		The polygon is checked against the header's WCS: it holds the image, and
		nothing else, to within 1% of each image side (on sampled positions).

		:param header: a FITS header (astropy, fitsio, an array of cards, a dict, or a string)
		:param maxerr: (fallback path) maximum deviation of the polygon from the true field outline
		:param maxvert: (fallback path) maximum number of vertices in the returned polygon

		:raises ValueError: no such polygon can be made: the image goes all the
		  way round the sky, runs past a pole or off its projection, or has
		  edges too far from great circles (typically a wide field of a
		  projection other than TAN).

		On a latitude-first sky frame (a DEC, RA header) a field narrower than
		about an arcminute may be refused (``ValueError``). ``bounds`` and
		``boundingCircle()`` can be silently wrong there.
		'''
		if header is None:
			raise ValueError("A FITS header must be provided.")

		from ..channel import ASTFITSChannel # avoids circular import

		fitsChannel = ASTFITSChannel(header=header)

		# create an ASTFrameSet that contains two frames (pixel grid, WCS) and the mapping between them
		wcsFrameSet = fitsChannel.frameSet          # raises FrameNotFoundException when no WCS
		dims = fitsChannel.dimensions               # raises IncompleteHeader when NAXIS cards are missing

		return ASTPolygon._fromParsedWCS(wcsFrameSet, dims, maxerr=maxerr, maxvert=maxvert)

	@staticmethod
	def _fromParsedWCS(wcsFrameSet:ASTFrameSet, dims, maxerr:astropy.units.Quantity=1.0*u.arcsec, maxvert:int=200,
	                   _force_fallback:bool=False):
		'''
		Internal implementation behind :meth:`fromFITSHeader` (and
		:meth:`ASTFITSChannel.boundingPolygon`), taking an already-parsed
		pixel<->world frame set and the pixel dimensions.

		``_force_fallback`` skips the fast path; it exists so tests can exercise
		the mesh recipe on headers whose fast path would validate.
		'''
		if len(dims) != 2:
			raise ValueError(f"Only 2D images are supported (got {len(dims)} dimensions).")
		# validate up front rather than crash deep in the fallback path: maxerr
		# is a NEW parameter of this API, so an angular Quantity is simply
		# required (no bare-number legacy meaning exists to honor here)
		if not isinstance(maxerr, u.Quantity):
			raise TypeError(f"'maxerr' must be an angular astropy Quantity, e.g. 1*u.arcsec "
			                f"(got '{type(maxerr).__name__}').")
		if not maxerr.isscalar or maxerr.unit.physical_type != 'angle':
			raise ValueError(f"'maxerr' must be a scalar angular Quantity (got {maxerr!r}).")
		if not (np.isfinite(maxerr.value) and maxerr.value > 0):
			raise ValueError(f"'maxerr' must be positive and finite (got {maxerr!r}).")

		# before any AST region: AST can crash the process on an image that
		# runs off the sky or over itself
		check_image_on_sky(wcsFrameSet.astObject, dims)

		sky_frame = wcsFrameSet.astObject.getframe(Ast.CURRENT)
		if sky_frame.isaskyframe() and int(sky_frame.get("LatAxis")) == 1:
			footprint = ASTPolygon._fromLatitudeFirstWCS(wcsFrameSet, dims, maxerr, maxvert, _force_fallback)
			check_footprint(wcsFrameSet.astObject, dims, footprint.astObject)
			return footprint

		# Create a Box describing the extent of the image in pixel coordinates.
		#
		# From David Berry:
		#       "Because of the FITS-WCS standard, the base Frame in a FrameSet read
		#       from a FITS header will always represent FITS pixel coordinates, which
		#       are defined by the FITS-WCS standard so that the bottom left (i.e.
		#       first) pixel in a 2D array is centered at (1,1). That means that
		#       (0.5,0.5) is the bottom left corner of the bottom left pixel, and
		#       (dim1+0.5,dim2+0.5) is the top right corner of the top right pixel.
		#       This results in the Box covering the whole image area."
		#
		corner1 = [0.5, 0.5] # outer corner of lower left pixel
		corner2 = [dims[0] + 0.5, dims[1] + 0.5]
		pixelbox = ASTBox.fromCorners(frame=wcsFrameSet.baseFrame, corners=(corner1, corner2),
		                              uncertainty=None) # pixel frame: AST's internal default uncertainty

		# the image's central pixel, which the footprint must contain.
		# pyast-internal radians end-to-end: this centre never crosses a
		# constructor/user boundary, so no bridge call is inserted (M20 rule)
		# the pixels span 0.5 to dims + 0.5
		(a, b) = wcsFrameSet.astObject.tran( [[(dims[0] + 1)/2], [(dims[1] + 1)/2]] )
		center = wcsFrameSet.astObject.norm(np.array([a, b]))

		# ------------------------------------------------------------------
		# Fast path (SPEC-04 §3.1): map the pixel box directly into the sky.
		# On AST 9.3 a plain mapregion returns an exact (typically 4-vertex)
		# sky polygon for well-behaved WCS in milliseconds.
		# ------------------------------------------------------------------
		fast_path_region = None
		if not _force_fallback:
			mapping = wcsFrameSet.astObject.getmapping()
			current_frame = wcsFrameSet.astObject.getframe(Ast.CURRENT)
			mapped = pixelbox.astObject.mapregion(mapping, current_frame)

			if isinstance(mapped, Ast.Polygon):
				fast_path_region = ASTPolygon(ast_object=mapped)
			elif isinstance(mapped, Ast.Box):
				# four corners, not toPolygon(): a footprint keeps to 'maxvert'
				# (check_footprint refuses a field whose sides they cannot follow)
				fast_path_region = ASTBox(ast_object=mapped)._cornerPolygon()
			# a Circle (or anything else) cannot represent the field as an exact
			# polygon; fall through to the mesh path with its controlled maxerr

		if fast_path_region is not None:
			# Validate (SPEC-04 §3.1): probe boundary-mesh points of the pixel
			# box, mapped to the sky, for membership. Any failure — including
			# unmappable (Ast.BAD) boundary pixels — falls back to the mesh
			# recipe. check_footprint() judges whichever polygon results.
			K = 32
			old_mesh_size = pixelbox.astObject.get("MeshSize")
			pixelbox.astObject.set(f"MeshSize={K}")
			try:
				probe_mesh_px = pixelbox.astObject.getregionmesh(1) # boundary mesh, pixel coords
			finally:
				pixelbox.astObject.set(f"MeshSize={old_mesh_size}")
			# pyast-internal radians end-to-end: these values never cross a
			# constructor/user boundary, so no bridge call is inserted (M20 rule)
			probe_sky = wcsFrameSet.astObject.tran(probe_mesh_px, True)
			values_ok = bool(np.all(np.isfinite(probe_sky)) and not np.any(probe_sky == Ast.BAD))
			# boundary points are members of the outside too, so the central
			# pixel settles the side
			if values_ok and fast_path_region.astObject.pointinregion(center) \
					and all(mapped.pointinregion(probe_sky[:, i]) for i in range(probe_sky.shape[1])):
				check_footprint(wcsFrameSet.astObject, dims, fast_path_region.astObject)
				fast_path_region.wcs = wcsFrameSet # SPEC-04 §2
				return fast_path_region

		# ------------------------------------------------------------------
		# Fallback (SPEC-04 §3.2 / SPEC-04A M19): boundary mesh + downsize.
		# The code below is adapted from code originally provided by David Berry.
		# ------------------------------------------------------------------

		#  Map the box into (RA,Dec) and get the (RA,Dec) at a large number of
		#  points evenly distributed around the boundary.
		skybox = pixelbox.regionWithMapping(map=wcsFrameSet, frame=wcsFrameSet)
		mesh_deg = skybox.boundaryPointMesh() # np.array of point pairs in degrees

		#  A field straddling RA=0 would produce a self-crossing flat-frame
		#  polygon; unwrap the longitudes onto a continuous branch first
		#  (SPEC-04 §3.2 discontinuity-awareness). The flat frame is unit-blind,
		#  so out-of-range longitudes are fine; the final sky polygon normalizes.
		lon = mesh_deg[:, 0]
		if lon.max() - lon.min() > 180.0:
			mesh_deg = mesh_deg.copy()
			mesh_deg[:, 0] = np.where(lon > 180.0, lon - 360.0, lon)

		#  Create a polygon using the vertices in the mesh. This polygon is
		#  defined in a basic Frame (flat geometry) - not a SkyFrame (spherical
		#  geometry). If we used a SkyFrame, then all the mesh points along each
		#  edge of the box would fall exactly on a geodesic (i.e. a great circle),
		#  and so the subsequent call to the downsize function would remove them all
		#  (except the corners). Using a basic Frame means that the downsize function
		#  will use geodesics that are Cartesian straight lines. So points that
		#  deviate by more than the required error form a Cartesian straight line
		#  will be retained by the downsize function.
		#
		degFlatFrame = ASTFrame(naxes=2)
		degFlatFrame.setUnitForAxis(axis=1, unit="deg")
		degFlatFrame.setUnitForAxis(axis=2, unit="deg")

		# basic frame -> native pass-through: the flat frame HONESTLY holds degrees (M19)
		flatpoly = ASTPolygon(frame=degFlatFrame, points=mesh_deg)

		#  Remove mesh points where the polygon is close to a Cartesian straight
		#  line, and retain them where it deviates from a straight line.
		#  The flat frame is a degree frame, so degrees ARE its native maxerr
		#  units — this .to(u.deg) is a unit read-out, not a hidden conversion (M19).
		downsizedpoly = flatpoly.downsize(maxerr=maxerr.to(u.deg).value, maxvert=maxvert) # -> ASTPolygon

		# "downsizedpoly" is a polygon in a frame with axes in degrees, but is not a sky frame.
		# The bridge converts its degree points into the frame set's sky frame.
		sky_frame_polygon = ASTPolygon(frame=wcsFrameSet, points=downsizedpoly.points)

		#  The order in which the vertices are supplied to the polygon constructor above
		#  defines which side of the polygon boundary is the inside and which is the
		#  outside. Since we do not know the order of the points returned by the
		#  getregionpoints or boundarypointmesh methods, we check now that the
		#  central pixel in the FITS image is "inside" the polygon, and negate
		#  the polygon if it is not.
		if not sky_frame_polygon.astObject.pointinregion( center ):
			# The region as constructed covers all points *outside* the FITS area
			# (and is unbounded); rather than negate a flag, recreate the region
			# by reversing the order of the points.
			sky_frame_polygon = ASTPolygon(frame=wcsFrameSet, points=np.flip(downsizedpoly.points, axis=0))

		check_footprint(wcsFrameSet.astObject, dims, sky_frame_polygon.astObject)
		sky_frame_polygon.wcs = wcsFrameSet # SPEC-04 §2

		# Return a polygon with the same vertices but defined in a SkyFrame
		# rather than a flat Frame.
		return sky_frame_polygon

	@staticmethod
	def _fromLatitudeFirstWCS(wcsFrameSet:ASTFrameSet, dims, maxerr, maxvert, _force_fallback) -> ASTPolygon:
		'''
		:meth:`_fromParsedWCS` for a (latitude, longitude) sky frame. AST's mapped
		polygons are unreliable in that order (the outside, a lost side, or a
		"degenerate" refusal), so the footprint is found on a longitude-first copy
		and its vertices are turned back.
		'''
		swapped = wcsFrameSet.astObject.copy()
		swapped.permaxes([2, 1])
		footprint = ASTPolygon._fromParsedWCS(ASTFrameSet(ast_object=swapped), dims, maxerr, maxvert, _force_fallback)
		vertices = np.ascontiguousarray(footprint.astObject.getregionpoints()[::-1])

		# image positions, as fractions of each side, that must be in and out of
		# it; kept well off the edges, where the region's uncertainty decides
		within = [(x, y) for x in (0.25, 0.5, 0.75) for y in (0.25, 0.5, 0.75)]
		beyond = [(x, y) for x in (-1.0, 0.5, 2.0) for y in (-1.0, 0.5, 2.0) if (x, y) != (0.5, 0.5)]
		inside, outside = (wcsFrameSet.astObject.tran((np.array(points) * dims[:2] + 0.5).T)
		                   for points in (within, beyond))
		polygon = ASTPolygon._onLatitudeFirstFrame(wcsFrameSet.astObject.getframe(Ast.CURRENT),
		                                            vertices, inside, outside)
		polygon.wcs = wcsFrameSet # SPEC-04 §2
		return polygon

	@staticmethod
	def _onLatitudeFirstFrame(sky_frame:Ast.SkyFrame, vertices:np.ndarray, inside:np.ndarray, outside:np.ndarray) -> ASTPolygon:
		'''
		The polygon with these ``vertices`` that holds the ``inside`` points and
		not the ``outside`` ones (all in frame units, (2, n)).

		On a (latitude, longitude) frame AST's idea of a polygon's side is not to
		be trusted: for some polygons both windings give the outside. So each
		winding, as it is and negated, is tried against known points.

		:raises ValueError: none of them has the right side
		'''
		inside = inside[:, np.all(inside != Ast.BAD, axis=0)]
		outside = outside[:, np.all(outside != Ast.BAD, axis=0)]
		for negated in (False, True):
			for points in (vertices, vertices[:, ::-1]):
				candidate = Ast.Polygon(sky_frame, np.ascontiguousarray(points))
				if negated:
					candidate.negate()
				if all(candidate.pointinregion(inside[:, i]) for i in range(inside.shape[1])) \
						and not any(candidate.pointinregion(outside[:, i]) for i in range(outside.shape[1])):
					return ASTPolygon(ast_object=candidate)
		raise ValueError("AST cannot make a polygon with the right inside on this latitude-first frame; "
		                 "use a header or frame with longitude first.")

	@staticmethod
	def fromPointsOnSkyFrame(frame:ASTSkyFrame=None, points:np.ndarray=None, expand_by:astropy.units.quantity.Quantity=20*u.pix): # astropy.coordinates.BaseRADecFrame
		'''
		Create an ``ASTPolygon`` specifically in a sky frame from an array of points.

		The hull is found on a grid of 10 arcsec pixels, so an input point on its edge
		can fall a few arcsec outside the result, even with the default expansion.

		Points can be provided in any of the bridge-accepted forms — SkyCoords,
		Quantities, bare values in degrees — either as coordinate pairs, e.g.

		.. code-block:: python

		    np.array([[1,2], [3,4], [5,6]])

		or as parallel arrays of ra,dec:

		.. code-block:: python

		    np.array([[1,3,5], [2,4,6]])

		:param points: coordinate points, either as a list of coordinate pairs or two parallel ra,dec arrays
		:param frame: the frame the points lie in, specified as an ``ASTSkyFrame`` object
		:param expand_by: number of pixels (of 10 arcsec) by which each hull vertex is moved away from the centroid
		:raises ValueError: the points lie on one great circle, span less than one grid pixel,
		  have fewer than 3 hull vertices on the grid, or span a hemisphere or more

		:returns: new ``ASTPolygon`` object

		On a latitude-first sky frame the polygon's side is checked against points
		of the hull, and a hull with a side under about an arcminute may be refused
		(``ValueError``). ``bounds`` and ``boundingCircle()`` can be silently wrong
		there.
		'''
		if points is None:
			raise ValueError("Coordinate points must be provided to create a polygon.")
		if frame is None:
			raise ValueError("A sky frame must be provided.")

		ast_frame = bridge._unwrap(frame)
		if not bridge.is_sky(ast_frame):
			from ..exc import NotASkyRegion
			raise NotASkyRegion(f"The frame provided to fromPointsOnSkyFrame must be a sky frame (got '{ast_frame.Class}').")

		# the code below requires two parallel arrays of ra, dec in radians
		ra_list, dec_list = bridge.to_frame_units(points, ast_frame)
		# The method below works in (longitude, latitude). A latitude-first frame
		# gets a permuted copy to work in, and its vertices are turned back.
		working_frame = ast_frame
		sky = bridge.current_frame_of(ast_frame, copy=True)
		latitude_first = int(sky.get("LatAxis")) == 1
		if latitude_first:
			working_frame = sky.copy()
			working_frame.permaxes([2, 1])
			ra_list, dec_list = dec_list, ra_list

		# author: David Berry (any errors are Demitri Muna's)
		#
		#  This method uses astConvex to find the shortest polygon enclosing a
		#  set of positions on the sky. The astConvex method determines the
		#  required polygon by examining an array of pixel values, so we first
		#  need to create a suitable pixel array. An (M,M) integer array is first
		#  created and initialised to hold zero axt every pixel. A tangent plane
		#  projection is then determined that maps the smallest circle containing
		#  the specified (RA,Dec) positions onto the grid of (M,M) pixels. This
		#  projection is then used to convert each (RA,Dec) position into a pixel
		#  position and a value of 1 is poked into the array at each such pixel
		#  position. The astConvex method is then used to determine the shortest
		#  polygon that encloses all pixels that have value 1 in the array.
		#
		#  This polygon is then modified by moving each vertex `expand_by` pixels
		#  radially away from the centroid of the vertices.
		#
		#  Finally, the resulting polygon is mapping from pixel coordinates to
		#  (RA,Dec).

		#  Set the required positional accuracy for the polygon vertices, given
		#  as an arc-distance in radians. The following value corresponds to 10
		#  arc-seconds. The size of the array (M) is selected to give pixels
		#  that have this size. Alternatively, specify a non-zero value for M
		#  explicitly, in which case the pixel size will be determined from M.
		ACC = 4.85E-5
		M = 0

		#  Create a PointList holding the (RA,Dec) positions.
		plist = Ast.PointList( working_frame, np.array([ra_list, dec_list]) )

		#  Get the centre and radius of the circle that bounds the points (in
		#  radians).
		(centre,radius) = plist.getregiondisc()

		#  A TAN projection puts a point at angle r from its centre at tan(r),
		#  so the grid is sized from the tangent of the radius; it cannot show
		#  points 90 degrees or more away.
		if radius >= math.pi / 2:
			raise ValueError("The points span a hemisphere or more; their hull cannot be found.")
		radius = math.tan(radius) # from here on: the half-width of the tangent plane

		#  Determine the number of pixels (M) along each size of the grid that
		#  will produce pixels equal is size of ACC. If a non-zero value for M
		#  has already been set, use it.
		if M == 0 :
		   if 2.0*radius < ACC:
		      raise ValueError("The points span less than the 10 arcsec grid used to find "
		                       "their hull.")
		   M = int( 2 + 2.0*radius/ACC )

		#  Create a minimal set of FITS-WCS headers that describe a TAN
		#  projection that projects the above circle into a square of M.M
		#  pixels. The reference point is the centre of the circle and is put
		#  at the centre of the square grid. Put the headers into a FitsChan.
		#  (Ast.DR2D is AST's own radians->degrees constant: FITS cards are
		#  pyast-internal here, never crossing a user boundary.)
		fc = Ast.FitsChan()
		fc["NAXIS1"] = M
		fc["NAXIS2"] = M
		fc["CRPIX1"] = 0.5*( 1 + M )
		fc["CRPIX2"] = 0.5*( 1 + M )
		fc["CRVAL1"] = centre[0]*Ast.DR2D
		fc["CRVAL2"] = centre[1]*Ast.DR2D
		fc["CDELT1"] = 2.0*radius*Ast.DR2D/( M - 1 )
		fc["CDELT2"] = 2.0*radius*Ast.DR2D/( M - 1 )
		fc["CTYPE1"] = 'RA---TAN'
		fc["CTYPE2"] = 'DEC--TAN'

		#  Re-wind the FitsChan and read the FrameSet corresponding to the above
		#  FITS headers.
		fc.clear("Card")
		wcs = fc.read()

		#  Use this FrameSet to transform all the (RA,Dec) positions into pixel
		#  coordinates within the grid.
		( x_list, y_list ) = wcs.tran( [ra_list, dec_list], False )

		#  Great circles are straight lines in a TAN projection, so points on one
		#  have no width here. Rounding to pixels would give them some.
		offsets = np.array([x_list, y_list])
		offsets -= offsets.mean(axis=1, keepdims=True)
		if np.linalg.svd(offsets, compute_uv=False)[-1] < 1e-3: # pixels
			raise ValueError("The points lie on one great circle; they do not enclose an area.")

		#  Create an integer numpy array of the same shape, filled with zeros.
		ar = np.zeros( shape=(M,M), dtype=int )

		#  Poke a value 1 into the above array at each pixel position, checking
		#  each such position is inside the array.
		for (x,y) in zip( x_list, y_list ):
		   ix = int( round( x ) )
		   iy = int( round( y ) )
		   if not (1 <= ix <= M and 1 <= iy <= M):
		      raise CornishError(f"A point fell outside the {M} pixel grid used to find the hull "
		                         f"(pixel {ix}, {iy}).")
		   ar[ iy - 1, ix - 1 ] = 1

		#  Create a Polygon representing the convex hull that encloses the
		#  positions. This Polygon is defined in pixel coordinates within the
		#  grid defined by the above FITS headers.
		pix_poly = Ast.convex( 1, Ast.EQ, ar, [1,1], [M,M], False )


		if expand_by.to_value(u.pix) > 0:

			n_pixels = expand_by.to_value(u.pix)

			#  Now expand the above polygon a bit. First get the vertex positions
			#  from the Polygon.
			(x_list, y_list ) = pix_poly.getregionpoints()

			#  Expand about the centroid of the vertices, which is inside the
			#  hull. (The centre of the bounding disc can lie outside it, and
			#  pushing vertices away from there moves the near edge inward.)
			( x_cen, y_cen ) = ( [np.mean(x_list)], [np.mean(y_list)] )

			#  For each vertex, extend its radial vector by n pixels. Create lists
			#  of extended x and y vertex positions.
			x_new = []
			y_new = []
			for (x,y) in zip( x_list, y_list ):
			   dx = x - x_cen[0]
			   dy = y - y_cen[0]
			   old_radius = math.sqrt( dx*dx + dy*dy )
			   new_radius = old_radius + n_pixels
			   factor = new_radius/old_radius
			   dx *= factor
			   dy *= factor
			   x_new.append( dx + x_cen[0] )
			   y_new.append( dy + y_cen[0] )

			#  Create a new polygon in pixel coordinates using the extended vertex positions.
			big_poly = Ast.Polygon( wcs.getframe( Ast.BASE ), [ x_new, y_new ] )

			# Transform the Polygon into (RA,Dec).
			new_ast_polygon = big_poly.mapregion( wcs, working_frame )

		else:
			# Transform the Polygon into (RA,Dec)
			new_ast_polygon = pix_poly.mapregion( wcs, working_frame )

		# astConvex can return each hull vertex twice (seen for a three-point
		# input). AST then reports wrong bounds, disc and interior mesh, so
		# remove the zero-length edges.
		vertices = new_ast_polygon.getregionpoints()   # (2, n), frame units
		repeated = np.all(np.abs(vertices - np.roll(vertices, 1, axis=1)) < 1e-12, axis=0)
		vertices = vertices[:, ~repeated]

		if vertices.shape[1] < 3:
			raise ValueError("The points do not enclose an area at the 10 arcsec grid resolution "
			                 "(they give fewer than 3 distinct hull vertices).")

		# The winding decides which side is inside, and AST reports the outside
		# as Negated. Reverse the vertices rather than negating the region: AST's
		# bounds machinery ignores negation. (The centre of the bounding disc is
		# no test of the side: it can lie outside the hull.)
		if not latitude_first:
			polygon = ASTPolygon(ast_object=Ast.Polygon(ast_frame, vertices))
			if polygon.isNegated:
				polygon = ASTPolygon(ast_object=Ast.Polygon(ast_frame, vertices[:, ::-1]))
			return polygon

		# Back to the given frame's axis order, choosing the side by points half
		# way from the vertex centroid to each vertex, and as far again beyond.
		x_hull, y_hull = pix_poly.getregionpoints()
		corners = np.array([x_hull, y_hull])
		centroid = corners.mean(axis=1, keepdims=True)
		inside = np.hstack([centroid, centroid + 0.5 * (corners - centroid)])
		reach = corners - centroid
		outside = centroid + reach * (2 + 2 * expand_by.to_value(u.pix) / np.hypot(*reach))
		inside, outside = (wcs.tran(points, True)[::-1] for points in (inside, outside))
		return ASTPolygon._onLatitudeFirstFrame(sky, vertices[::-1], inside, outside)


	def downsize(self, maxerr=None, maxvert=0):
		'''
		Returns a new ASTPolygon that contains a subset of the vertices of this polygon.

		The subset is chosen so that the returned polygon is a good approximation of this polygon,
		within the limits specified. The density of points in the new polygon is greater
		where the curvature of the boundary is greater.

		The 'maxerr' parameter sets the maximum allowed discrepancy between the original and
		new polygons as a geodesic distance within the polygon's coordinate frame:

		* an :class:`astropy.units.Quantity` (angular) — sky-frame polygons only;
		* a bare number on a NON-sky (e.g. flat degree) frame — the frame's native units;
		* a bare number on a SKY frame — currently read as RADIANS for backward
		  compatibility, which is DEPRECATED: pass a Quantity instead (this form
		  will become a ValueError in a future release).

		Setting maxerr to zero returns a polygon with exactly "maxvert" vertices.

		The 'maxvert' parameter sets the maximum number of vertices the new polygon can have. If this is
		less than 3, the number of vertices in the returned polygon will be the minimum needed
		to achieve the maximum discrepancy specified by "maxerr".

		:param maxerr: maximum allowed discrepancy between the original and new polygons (see above)
		:param maxvert: maximum allowed number of vertices in the returned polygon
		:returns: a new ASTPolygon.
		'''
		if maxerr is None or maxvert is None:
			raise ValueError("Both 'maxerr' and 'maxvert' must be specified.")
		maxvert = as_integer(maxvert, "maxvert")

		# pyast's own downsize silently accepts NaN/BAD/negative/bool maxerr
		# values, so the validation must live here (M33): bool -> TypeError;
		# NaN/inf/Ast.BAD/negative -> ValueError; zero stays legal (AST-documented
		# meaning: "return a polygon with exactly maxvert vertices").
		if isinstance(maxerr, bool):
			raise TypeError("A bool cannot be interpreted as a 'maxerr' distance.")
		if isinstance(maxerr, u.Quantity):
			# sky frames: converted to radians; basic frames: ValueError (native units unknowable, D12)
			maxerr_frame_units = bridge.to_frame_distance(maxerr, self.astObject)
		elif isinstance(maxerr, numbers.Real):
			value = float(maxerr)
			if not math.isfinite(value) or value == Ast.BAD:
				raise ValueError(f"'maxerr' must be finite (got {value!r}).")
			if bridge.is_sky(self.astObject):
				# NEVER silently reinterpret: a bare float here has always meant
				# radians (a documented, working meaning — unlike `unc`, D15's
				# no-compat argument does not apply). Deprecate toward Quantity.
				warnings.warn("Passing a bare number as 'maxerr' to downsize() on a sky-frame "
				              "polygon is read as RADIANS; this will raise a ValueError in a "
				              "future release — pass an astropy Quantity (e.g. maxerr * u.rad) instead.",
				              DeprecationWarning, stacklevel=2)
			# sky frames: legacy radians; basic frames: native frame units, permanently
			maxerr_frame_units = value
		else:
			raise TypeError(f"Cannot interpret an object of type '{type(maxerr).__name__}' as 'maxerr'.")
		if maxerr_frame_units < 0:
			raise ValueError(f"'maxerr' must be non-negative (got {maxerr!r}).")

		ast_polygon = self.astObject.downsize(maxerr_frame_units, maxvert)
		new_polygon = ASTPolygon(ast_object=ast_polygon)
		new_polygon.wcs = self.wcs # propagate the originating WCS, when known (SPEC-04 §2)
		return new_polygon

	@property
	def area(self) -> astropy.units.quantity.Quantity:
		'''
		The area of the polygon as an :class:`astropy.units.quantity.Quantity`
		in steradians: the area of what :meth:`containsPoint` calls inside, so for
		a polygon that is the outside of a shape, the full sky minus the shape.
		The sides are great circles. [Not yet implemented for non-sky frames.]
		'''
		if not self.frame().isSkyFrame:
			# Ref: https://mathworld.wolfram.com/PolygonArea.html
			raise NotImplementedError("The area calculation for a polygon in a non-sky frame has not been implemented.")

		vertices = self.astObject.getregionpoints() # (2, n), frame units: radians
		if int(self.astObject.get("LatAxis")) == 1:
			vertices = vertices[::-1]
		if self.isNegated:
			vertices = vertices[:, ::-1]

		# The signed solid angles of a fan of triangles from one apex, a to b to c
		# (Van Oosterom and Strackee 1983). AST's angle() is not used: it loses
		# polygons of a few arcseconds.
		lon, lat = vertices
		points = np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)]).T
		# The fan is undefined if a vertex is opposite its apex. Should every
		# vertex have its opposite in the polygon, one of n + 1 other directions
		# is free, since n vertices cannot be opposite them all.
		others = (np.array([math.cos(k), math.sin(k), 0.3]) / math.hypot(1, 0.3) for k in range(len(points) + 1))
		apex = next(a for a in itertools.chain(points, others) if np.min(1 + points @ a) > 1e-9)

		total = 0.0
		for b, c in zip(points, np.roll(points, -1, axis=0)):
			# the differences keep the triple product accurate for small triangles
			total += 2 * math.atan2(np.dot(apex, np.cross(b - apex, c - apex)),
			                        1 + apex @ b + b @ c + c @ apex)
		# the inside is to the right of the sides, seen from outside the sphere
		return (-total % (4 * math.pi)) * u.sr

	def toPolygon(self, npoints=200, maxerr:astropy.units.Quantity=1.0*u.arcsec) -> ASTPolygon:
		'''
		Common interface to return a polygon from a region; here 'self' is returned.

		The parameters 'npoints' and 'maxerr' are ignored.
		'''
		return self
