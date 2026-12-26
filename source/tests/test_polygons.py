
import pickle
import tracemalloc
import pytest
import numpy as np

import starlink.Ast as Ast
from cornish import ASTPolygon, ASTBox, ASTICRSFrame
import astropy.units as u
from astropy.io import fits
from cornish import ASTRegion, ASTFrameSet
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS

# points generated from:
#center = SkyCoord(ra="12d42m22s", dec="-32d18m58s")
#circle = ASTCircle(center=center, radius=2.0*u.deg)
#polygon = circle.toPolygon(npoints=20)

# center ~ [12.70611111, -32.31611111] deg

points = np.array([[ 12.70611111, -30.31611111],
				   [ 13.42262189, -30.41196836],
				   [ 14.07300863, -30.69069244],
				   [ 14.59623325, -31.12642801],
				   [ 14.94134955, -31.67835614],
				   [ 15.07227821, -32.29403528],
				   [ 14.97204342, -32.91392471],
				   [ 14.6459242 , -33.47688136],
				   [ 14.12273328, -33.92626054],
				   [ 13.4533703 , -34.21603194],
				   [ 12.70611111, -34.31611111],
				   [ 11.95885193, -34.21603194],
				   [ 11.28948894, -33.92626054],
				   [ 10.76629802, -33.47688136],
				   [ 10.4401788 , -32.91392471],
				   [ 10.33994401, -32.29403528],
				   [ 10.47087267, -31.67835614],
				   [ 10.81598897, -31.12642801],
				   [ 11.3392136 , -30.69069244],
				   [ 11.98960033, -30.41196836]])

def test_polygon_creation_coordinate_pairs():
	'''
	Test the creation of a polygon using points as coordinate pairs.
	'''
	polygon = ASTPolygon(frame=ASTICRSFrame(), points=points)

def test_polygon_creation_parallel_arrays():
	'''
	Test the creation of a polygon using parallel arrays of ra,dec.
	'''
	polygon = ASTPolygon(frame=ASTICRSFrame(), points=points.T)

def test_polygon_correct_boundedness():
	'''
	Check that a newly created polygon is not unbounded.
	'''
	polygon = ASTPolygon(frame=ASTICRSFrame(), points=points)

	assert polygon.isBounded == True, "Polygon is not bounded."

	assert polygon.containsPoint([12.70611111, -32.31611111]), "Center point of polygon not inside polygon."

def _sky_frame(latitude_first):
	frame = Ast.SkyFrame("System=ICRS")
	if latitude_first:
		frame.permaxes([2, 1])
	return frame

def _enclosed_area(vertices):
	'''
	The area in sr enclosed by a great-circle polygon (vertices in degrees) that
	is smaller than a hemisphere, independent of the code under test: by the
	turning of its sides (Gauss-Bonnet), or in the tangent plane if it is tiny.
	'''
	lon, lat = np.radians(vertices).T
	if np.ptp(lon) < 1e-4 and np.ptp(lat) < 1e-4:
		x, y = (lon - lon[0]) * np.cos(lat.mean()), lat - lat[0]
		return abs(x @ np.roll(y, -1) - y @ np.roll(x, -1)) / 2
	v = np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)]).T
	sides = np.cross(v, np.roll(v, -1, axis=0)) # the normal of each side's great circle
	turning = sum(np.arctan2(corner @ np.cross(before, after), before @ after)
	              for corner, before, after in zip(v, np.roll(sides, 1, axis=0), sides))
	return 2*np.pi - abs(turning)

# vertices (lon, lat), a point of the shape they outline
sky_polygon_area_tests = {
	"octant": ([(0, 0), (90, 0), (90, 90)], (45, 30)),
	"small": ([(10, 20), (10.01, 20), (10.01, 20.01), (10, 20.01)], (10.005, 20.005)),
	"wide": ([(0, -40), (100, -40), (100, 40), (0, 40)], (50, 0)),
	"concave": ([(0, 0), (60, 0), (60, 60), (30, 10), (0, 60)], (30, 5)),
	"contains_pole": ([(0, 60), (90, 60), (180, 60), (270, 60)], (0, 89)),
	"crosses_ra0": ([(350, -10), (10, -10), (10, 10), (350, 10)], (0, 0)),
	"closed_ring": ([(0, 0), (10, 0), (10, 10), (0, 0)], (7, 3)),
	# half an arcsecond across, away from the equator
	"arcsec": ([(10, 45), (10.0002, 45), (10.0002, 45.00014), (10, 45.00014)], (10.0001, 45.00007)),
	# each vertex has its opposite among the others
	"antipodal_vertices": ([(0, 10), (90, 50), (180, -10), (270, -50)], (0, 89)),
	# a hemisphere, with the opposite of every vertex, and of every side's pole
	"octahedron_vertices": ([(0, 0), (90, 0), (180, 0), (0, 90), (270, 0), (0, -90)], (45, 30)),
}

@pytest.mark.parametrize("latitude_first", [False, True])
@pytest.mark.parametrize("shape", sky_polygon_area_tests)
def test_polygon_area(shape, latitude_first):
	'''
	The area is that of what containsPoint calls inside, in both windings and
	both axis orders.
	'''
	vertices, interior = sky_polygon_area_tests[shape]
	distinct = vertices[:-1] if vertices[0] == vertices[-1] else vertices
	enclosed = _enclosed_area(distinct)
	rel = 1e-3 if shape == "arcsec" else 1e-6
	sides = []
	for winding in (vertices, vertices[::-1]):
		points = [v[::-1] for v in winding] if latitude_first else winding
		polygon = ASTPolygon(frame=_sky_frame(latitude_first), points=points)
		holds_shape = polygon.containsPoint(interior[::-1] if latitude_first else interior)
		sides.append(holds_shape)
		expected = enclosed if holds_shape else 4*np.pi - enclosed
		assert polygon.area.to_value(u.sr) == pytest.approx(expected, rel=rel, abs=0)
		polygon.negate()
		assert polygon.area.to_value(u.sr) == pytest.approx(4*np.pi - expected, rel=rel, abs=0)
	assert sorted(sides) == [False, True]

# two opposite corners (lon, lat); width in longitude of what lies between them
sky_box_area_tests = {
	"small": ((10, 20), (10.01, 20.01), 0.01),
	"wide": ((0, 40), (60, 60), 60),
	"over_half_way": ((0, -30), (160, 30), 160),
	"reaches_pole": ((0, 60), (120, 90), 120),
	# AST takes the box from longitude 10 to 350 through 180, not through 0
	"corners_either_side_of_ra0": ((350, -10), (10, 10), 340),
}

@pytest.mark.parametrize("latitude_first", [False, True])
@pytest.mark.parametrize("box", sky_box_area_tests)
def test_box_area(box, latitude_first):
	'''
	A box's area is width * (sin b2 - sin b1), also after it is mapped to
	another sky system, where its sides are no longer lines of constant latitude.
	'''
	corner1, corner2, width = sky_box_area_tests[box]
	expected = np.radians(width) * (np.sin(np.radians(corner2[1])) - np.sin(np.radians(corner1[1])))
	corners = [c[::-1] if latitude_first else c for c in (corner1, corner2)]
	region = ASTBox.fromCorners(_sky_frame(latitude_first), corners=corners)
	galactic = Ast.SkyFrame("System=Galactic")
	mapped = region.regionWithMapping(region.frame().astObject.convert(galactic), galactic)
	# AST replaces a small box by a polygon when it maps it, which is as close
	# to the box as its great circles are
	assert isinstance(mapped, ASTPolygon if box == "small" else ASTBox)
	for each in (region, mapped):
		rel = 1e-3 if isinstance(each, ASTPolygon) else 1e-9
		assert each.area.to_value(u.sr) == pytest.approx(expected, rel=rel)
		each.negate()
		assert each.area.to_value(u.sr) == pytest.approx(4*np.pi - expected, rel=1e-9 if rel == 1e-9 else 1e-6)

def _unit(lon, lat):
	lon, lat = np.radians(lon), np.radians(lat)
	return np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)]).T

def _sides(vertices):
	''' Points along the great circle sides of a polygon, one row of points per side, as (lon, lat). '''
	a = _unit(*vertices.T)
	t = np.linspace(0, 1, 201)[:, None, None]
	p = (1 - t) * a + t * np.roll(a, -1, axis=0)
	p /= np.linalg.norm(p, axis=2, keepdims=True)
	lon = np.degrees(np.arctan2(p[..., 1], p[..., 0])) % 360
	return np.stack([lon, np.degrees(np.arcsin(p[..., 2]))], axis=-1).transpose(1, 0, 2)

# corners (lon, lat), the width in longitude of what lies between them, and the
# number of vertices at 0.1 arcsec where it is not the computed one. A side of
# latitude b and width w needs the fewest n for which atan(tan b / cos(w/2n)) - b
# is within 0.1 arcsec (n = 1 on the equator); the polygon has one more vertex
# than arcs on each side.
box_outlines = {
	"high": ((10, 60), (20, 70), 10, None),
	"on_equator": ((10, 0), (20, 30), 10, None),
	"tiny": ((10, 20), (10.001, 20.001), 0.001, 4),
	"wide_thin": ((0, 40), (170, 40.01), 170, None),
	# AST takes the box from longitude 10 to 350 through 180, not through 0
	"southern_over_half_way": ((10, -80), (350, -75), 340, None),
}

def _arcs(width, latitude):
	b, n = np.radians(abs(latitude)), 1
	while np.arctan2(np.tan(b), np.cos(np.radians(width) / (2*n))) - b > np.radians(0.1/3600):
		n += 1
	return n

@pytest.mark.parametrize("latitude_first", [False, True])
@pytest.mark.parametrize("name", box_outlines)
def test_box_outline_follows_the_parallels(name, latitude_first):
	'''
	A box's polygon stays within 0.1 arcsec of the box, with vertices added
	only along the parallels and only as many as that takes.
	'''
	(lon1, lat1), (lon2, lat2), width, count = box_outlines[name]
	south, north = sorted([lat1, lat2])
	if count is None:
		count = _arcs(width, south) + _arcs(width, north) + 2
	corners = [(lon1, lat1), (lon2, lat2)]
	box = ASTBox.fromCorners(_sky_frame(latitude_first), corners=[c[::-1] if latitude_first else c for c in corners])
	polygon = box.toPolygon()
	assert box.points.shape == (2, 2) # the box gets no points

	vertices = polygon.points[:, ::-1] if latitude_first else polygon.points
	assert len(vertices) == count
	meridians = 0
	for side in _sides(vertices):
		if np.ptp(np.cos(np.radians(side[:, 0] - side[0, 0]))) < 1e-12: # a meridian side
			meridians += 1
			assert side[:, 1].min() == pytest.approx(south) and side[:, 1].max() == pytest.approx(north)
		else:
			parallel = north if abs(side[0, 1] - north) < abs(side[0, 1] - south) else south
			assert np.abs(side[:, 1] - parallel).max() * 3600 <= 0.1 + 1e-6
	assert meridians == 2

def test_box_outline_tolerance():
	''' Four corners are 5.7 arcmin from this box; the tolerance asked for is what sets the vertices. '''
	box = ASTBox.fromCorners(ASTICRSFrame(), corners=[(10, 60), (20, 70)])
	corners = np.array([(10, 60), (10, 70), (20, 70), (20, 60)], dtype=float)
	assert (_sides(corners)[3, :, 1].min(), _sides(corners)[1, :, 1].max()) != (60, 70)
	assert (_sides(corners)[1, :, 1].max() - 70) * 60 == pytest.approx(4.2, abs=0.2)
	assert len(box.toPolygon(maxerr=10*u.arcmin).points) == 4
	assert len(box.toPolygon(maxerr=1*u.arcsec).points) < len(box.toPolygon().points)
	for bad, error in ((0.1, TypeError), (0*u.arcsec, ValueError), (1*u.m, ValueError)):
		with pytest.raises(error):
			box.toPolygon(maxerr=bad)

# test-gate: allow TG9 — the changed literal is an input, the box's width: past 180 degrees is where a winding chosen by probes alone is wrong
def test_box_outline_to_the_pole_across_ra0_and_mapped():
	'''
	A side on the pole is one vertex, a box across RA=0 stays across it, and a box
	mapped to another system keeps its shape.
	'''
	across = ASTBox.fromCentreAndCorner(ASTICRSFrame(), centre=(0, -55), corner=(5, -50)).toPolygon()
	assert len(across.points) == _arcs(10, 60) + _arcs(10, 50) + 2
	assert across.containsPoint((0, -55)) and not across.containsPoint((180, 55))

	polar = ASTBox.fromCorners(ASTICRSFrame(), corners=[(0, 60), (90, 90)])
	polygon = polar.toPolygon()
	assert len(polygon.points) == _arcs(90, 60) + 2
	assert polygon.area.to_value(u.sr) == pytest.approx(np.pi/2 * (1 - np.sin(np.pi/3)), rel=1e-5)

	lune = ASTBox.fromCorners(ASTICRSFrame(), corners=[(0, -90), (90, 90)]).toPolygon()
	assert len(lune.points) == 4
	assert lune.area.to_value(u.sr) == pytest.approx(np.pi)

	# the complement of a wide thin box, whose sides alone don't say which side is in
	thin = ASTBox.fromCorners(ASTICRSFrame(), corners=[(0, -0.002), (190, 0.002)])
	thin.negate()
	outside = thin.toPolygon()
	assert outside.containsPoint((85, 10)) and not outside.containsPoint((85, 0))

	box = ASTBox.fromCorners(ASTICRSFrame(), corners=[(10, 60), (20, 70)])
	galactic = Ast.SkyFrame("System=Galactic")
	mapped = box.regionWithMapping(box.frame().astObject.convert(galactic), galactic)
	outline = mapped.toPolygon()
	assert len(outline.points) == _arcs(10, 60) + _arcs(10, 70) + 2
	assert outline.area.to_value(u.sr) == pytest.approx(
		np.radians(10) * (np.sin(np.radians(70)) - np.sin(np.radians(60))), rel=1e-5)

def test_box_outline_follows_a_mapping_that_bends_meridians():
	'''
	Under x' = x + 2 y**2 (radians) every side of a box is a curve: at latitude 65
	the box from longitude 10 to 20 lies from 157.48 to 167.48.
	'''
	box = ASTBox.fromCorners(ASTICRSFrame(), corners=[(10, 60), (20, 70)])
	bend = Ast.MathMap(2, 2, ["u = x + 2*y*y", "v = y"], ["x = u - 2*v*v", "y = v"])
	bent = box.regionWithMapping(bend, Ast.SkyFrame("System=ICRS"))
	polygon = bent.toPolygon(maxerr=1*u.arcsec)
	shift = np.degrees(2 * np.radians(65)**2)
	for lon, inside in ((9.99, False), (10.01, True), (19.99, True), (20.01, False)):
		assert polygon.containsPoint((lon + shift, 65)) == inside

def car_image(nx, ny, scale=1.0, crval1=180.0, crpix1=None, crpix2=None):
	return fits.Header([("NAXIS", 2), ("NAXIS1", nx), ("NAXIS2", ny), ("CTYPE1", "RA---CAR"), ("CTYPE2", "DEC--CAR"),
	                    ("CRVAL1", crval1), ("CRVAL2", 0.0), ("CRPIX1", (nx + 1)/2 if crpix1 is None else crpix1),
	                    ("CRPIX2", (ny + 1)/2 if crpix2 is None else crpix2), ("CDELT1", -scale), ("CDELT2", 1.0)])


@pytest.mark.parametrize("header, why", [
	# AST 9.6.0 ends the process on the first two
	(car_image(1, 1, scale=360.0, crval1=0.001, crpix1=1.0), "not on the sky|cover the same sky"),
	(car_image(360, 40), "not on the sky|cover the same sky"),
	# latitude 65 to 105
	(car_image(20, 40, crval1=30.0, crpix2=-64.5), "not on the sky"),
	# latitude 35 to 45: the great circle through two corners passes the centre,
	# and the polygon AST makes of the corners holds most of the sky
	(car_image(70, 10, crpix2=-34.5), "of the image would be outside it"),
	# 150 x 60 degrees on the equator: the sides bulge past the image
	(car_image(150, 60), "off the image, would be inside it"),
	# latitude 35 to 45: the upper side bulges 1.09% of the height past the image
	(car_image(10, 10, crpix2=-34.5), "off the image, would be inside it"),
	# 200 degrees of longitude about the equator, whose sides are parallels
	(car_image(200, 40), "off the image, would be inside it"),
], ids=["one-pixel-360", "all-round", "past-the-pole", "70x10-at-40", "150x60", "10x10-at-40", "200x40"])
def test_footprint_that_cannot_be_right_is_refused(header, why):
	with pytest.raises(ValueError, match=why):
		ASTRegion.fromFITSHeader(header)


def _car(longitude="RA--", latitude="DEC-", latitude_first=False, **cards):
	''' a 100 x 100 CAR header with its reference point at CRVAL (40, 0) unless ``cards`` say otherwise '''
	names = [f"{longitude}-CAR", f"{latitude}-CAR"]
	if latitude_first:
		names.reverse()
	header = fits.Header([("NAXIS", 2), ("NAXIS1", 100), ("NAXIS2", 100), ("CTYPE1", names[0]), ("CTYPE2", names[1])])
	header.update({"CRVAL1": 0.0 if latitude_first else 40.0, "CRVAL2": 40.0 if latitude_first else 0.0,
	               "CRPIX1": 50.5, "CRPIX2": 50.5, **cards})
	return header


# The reference point of each is more than 180 degrees of longitude from the
# image, or at least that far along the latitude pixel axis, where AST moves
# the CRPIX of the wrong axis.
CAR_HEADERS = {
	"dec-first": _car(latitude_first=True, CRPIX2=-20000.0, CD1_2=0.001, CD2_1=-0.01),
	"turned-90": _car(CRPIX1=-20000.0, CD1_2=-0.01, CD2_1=0.001),
	"dec-first-crval--30": _car(latitude_first=True, CRVAL1=-30.0, CRPIX2=-10000.0, CD1_2=0.002, CD2_1=-0.02),
	"turned-90-at-ra-0": _car(CRVAL1=0.0, CRPIX1=-20000.0, CD1_2=-0.01, CD2_1=0.001),
	"turned-20": _car(CRPIX1=-18500.0, CDELT1=-0.01, CDELT2=0.01, CROTA2=20.0),
	"galactic": _car("GLON", "GLAT", latitude_first=True, CRPIX2=-20000.0, CD1_2=0.001, CD2_1=-0.01),
	"helioprojective": _car("HPLN", "HPLT", latitude_first=True, CRPIX2=-20000.0, CD1_2=0.001, CD2_1=-0.01),
}


def _sky_positions(header, pixels):
	''' astropy's (longitude, latitude) of 1-based ``pixels``, (n, 2) '''
	wcs = WCS(header)
	world = wcs.all_pix2world(np.asarray(pixels, dtype=float), 1)
	return world[:, [wcs.wcs.lng, wcs.wcs.lat]]


def _as_frame(header, lonlat):
	''' (longitude, latitude) in the axis order of the header '''
	return lonlat[::-1] if header["CTYPE1"].startswith(("DEC", "GLAT", "HPLT")) else lonlat


@pytest.mark.parametrize("name", CAR_HEADERS)
def test_car_positions_and_footprint_follow_the_header(name):
	header = CAR_HEADERS[name]
	edges = [(x, y) for x in (0.5, 25.0, 50.5, 75.0, 100.5) for y in (0.5, 25.0, 50.5, 75.0, 100.5)]
	truth = _sky_positions(header, edges)
	frames = ASTFrameSet.fromFITSHeader(header)
	for pixel, expected in zip(edges, truth):
		got = frames.convertPoints(list(pixel))
		separation = SkyCoord(*_as_frame(header, got), unit="deg").separation(SkyCoord(*expected, unit="deg"))
		assert separation.arcsec < 1e-3, pixel
		# and back to the same pixel, not one a turn away
		np.testing.assert_allclose(frames.convertPoints(list(got), forward=False), pixel, atol=1e-6)

	footprint = ASTPolygon.fromFITSHeader(header)
	for x, y, inside in ((3, 3, True), (98, 3, True), (3, 98, True), (98, 98, True), (50, 98, True),
	                     (-3, 50, False), (104, 50, False), (50, -3, False), (50, 104, False)):
		position = _as_frame(header, _sky_positions(header, [(x, y)])[0])
		assert footprint.containsPoint(position) is inside, (x, y)


def test_car_pixels_beyond_half_a_turn_have_no_wrong_position():
	''' a turned image straddling longitude -180 from its reference point: astropy gives some pixels no position '''
	header = _car(CRPIX1=-900.0, CDELT1=-0.2, CDELT2=0.2, CROTA2=20.0)
	pixels = [(x, y) for x in (0.5, 50.5, 100.5) for y in (0.5, 50.5, 100.5)]
	truth = _sky_positions(header, pixels)
	frames = ASTFrameSet.fromFITSHeader(header)
	assert 0 < np.isfinite(truth[:, 0]).sum() < len(pixels)
	for pixel, expected in zip(pixels, truth):
		if np.all(np.isfinite(expected)):
			got = frames.convertPoints(list(pixel))
			assert SkyCoord(*got, unit="deg").separation(SkyCoord(*expected, unit="deg")).arcsec < 1e-3, pixel
		else:
			with pytest.raises(ValueError, match="Ast.BAD"):
				frames.convertPoints(list(pixel))
	with pytest.raises(ValueError, match="not on the sky"):
		ASTPolygon.fromFITSHeader(header)


@pytest.mark.parametrize("centre", [183.0, 184.9, 185.0])
def test_car_move_that_covers_more_of_the_image_is_kept(centre):
	''' a 10 degree image centred just past half a turn, or with an edge at it: AST's move keeps the larger part, at the right places '''
	header = _plain_car(CDELT1=-0.1, CDELT2=0.1, CRVAL1=0.0, CRPIX1=50.5 + centre / 0.1)
	position = ASTFrameSet.fromFITSHeader(header).convertPoints([50.5, 50.5])
	assert SkyCoord(*position, unit="deg").separation(SkyCoord(centre, 0.0, unit="deg")).arcsec < 1e-3


def test_car_header_with_a_stored_frame_set_is_read_from_that():
	''' AST's own form of a frame set in the cards, next to the FITS-WCS cards of the same image '''
	header = _plain_car()
	stored = Ast.FitsChan(None, None, "Encoding=NATIVE")
	fits_wcs = Ast.FitsChan()
	for card in header.cards:
		fits_wcs.putfits(card.image, False)
	fits_wcs.clear("Card")
	frame_set = fits_wcs.read()
	# as Starlink tools do, with a second frame that has no name of its own
	frame_set.addframe(Ast.BASE, Ast.UnitMap(2), Ast.Frame(2, "Domain=PIXEL"))
	frame_set.Current = 2 # the sky
	stored.write(frame_set)
	stored.clear("Card")
	combined = header.copy()
	combined.extend(fits.Header.fromstring("".join(card.ljust(80) for card in stored)).cards)
	frames = ASTFrameSet.fromFITSHeader(combined)
	got = frames.convertPoints([10.0, 20.0])
	assert SkyCoord(*got, unit="deg").separation(SkyCoord(*_sky_positions(header, [(10.0, 20.0)])[0], unit="deg")).arcsec < 1e-3


@pytest.mark.parametrize("latitude_first", [False, True], ids=["ra-first", "dec-first"])
def test_footprint_area(latitude_first):
	''' a 0.49 degree TAN field: the solid angle of a rectangle on the tangent plane '''
	ctype, crval = ["RA---TAN", "DEC--TAN"], [150.0, 2.0]
	if latitude_first:
		ctype, crval = ctype[::-1], crval[::-1]
	header = fits.Header([("NAXIS", 2), ("NAXIS1", 1000), ("NAXIS2", 1000), ("CTYPE1", ctype[0]), ("CTYPE2", ctype[1]),
	                      ("CRVAL1", crval[0]), ("CRVAL2", crval[1]), ("CRPIX1", 500.5), ("CRPIX2", 500.5),
	                      ("CDELT1", -0.00049), ("CDELT2", 0.00049)])
	half = np.radians(0.00049) * 500
	solid_angle = 4 * np.arcsin(half**2 / (1 + half**2))
	assert ASTPolygon.fromFITSHeader(header).area.to_value(u.sr) == pytest.approx(solid_angle, rel=1e-6)


@pytest.mark.parametrize("latitude_first", [False, True], ids=["ra-first", "dec-first"])
@pytest.mark.parametrize("projection, dec, width", [
	# AST maps these pixel boxes to a sky box: the first one's interior mesh
	# starts on a corner, which rounding puts outside; the four corners of the
	# second do not reproduce its box
	("SIN", 45.0, 1.0),
	("SIN", -82.0, 5.0),
], ids=["sin-at-45", "sin-near-the-pole"])
def test_footprint_of_an_ordinary_image(projection, dec, width, latitude_first):
	ctype, crval = [f"RA---{projection}", f"DEC--{projection}"], [10.0, dec]
	if latitude_first:
		ctype, crval = ctype[::-1], crval[::-1]
	header = fits.Header([("NAXIS", 2), ("NAXIS1", 512), ("NAXIS2", 512), ("CTYPE1", ctype[0]), ("CTYPE2", ctype[1]),
	                      ("CRVAL1", crval[0]), ("CRVAL2", crval[1]), ("CRPIX1", 256.5), ("CRPIX2", 256.5),
	                      ("CDELT1", -width / 512), ("CDELT2", width / 512)])
	if latitude_first:
		header["CDELT1"], header["CDELT2"] = width / 512, -width / 512
	footprint = ASTPolygon.fromFITSHeader(header)

	wcs = WCS(header)
	for x, y in ((0.02, 0.02), (0.02, 0.98), (0.98, 0.02), (0.98, 0.98), (0.5, 0.5), (-0.02, 0.5), (1.02, 0.5),
	             (0.5, -0.02), (0.5, 1.02)):
		position = wcs.all_pix2world([[x * 512 + 0.5, y * 512 + 0.5]], 1)[0]
		assert footprint.containsPoint(tuple(position)) == (0 <= x <= 1 and 0 <= y <= 1), (x, y)


@pytest.mark.parametrize("latitude_first", [False, True], ids=["ra-first", "dec-first"])
@pytest.mark.parametrize("negate", [False, True], ids=["as-made", "negated"])
@pytest.mark.parametrize("step", [1, -1], ids=["one-winding", "other-winding"])
@pytest.mark.parametrize("south", [44.0, -1.0], ids=["north", "on-the-equator"])
def test_pickled_polygon_keeps_isNegated(latitude_first, negate, step, south):
	corners = np.array([[29.0, south], [31.0, south], [31.0, south + 2], [29.0, south + 2]])[::step]
	if latitude_first:
		corners = corners[:, ::-1]
	polygon = ASTPolygon(frame=_sky_frame(latitude_first), points=corners)
	if step == 1:
		polygon.astObject.ID = "footprint-42" # the other polygons have none
	if negate:
		polygon.negate()
	probes = [[30.0, south + 1], [35.0, south + 1], [210.0, -south - 1]]
	if latitude_first:
		probes = [p[::-1] for p in probes]

	restored = pickle.loads(pickle.dumps(polygon))

	assert restored.isNegated is polygon.isNegated
	assert restored.astObject.test("ID") == polygon.astObject.test("ID")
	assert restored.astObject.ID == polygon.astObject.ID
	assert [restored.containsPoint(p) for p in probes] == [polygon.containsPoint(p) for p in probes]


@pytest.mark.parametrize("scale", [10.0, 30.0])
def test_car_move_that_loses_the_reference_pixel_is_undone(scale):
	''' large pixels: AST's move leaves positions only where the header as written has none '''
	header = _car(CRPIX1=95.0, CD1_2=-scale, CD2_1=scale)
	position = ASTFrameSet.fromFITSHeader(header).convertPoints([95.0, 50.5])
	assert SkyCoord(*position, unit="deg").separation(SkyCoord(40.0, 0.0, unit="deg")).arcsec < 1e-3


def _plain_car(latitude_first=False, **cards):
	return _car(latitude_first=latitude_first, **{"CDELT1": -0.01, "CDELT2": 0.01, **cards})


def _without(header, keyword):
	del header[keyword]
	return header


@pytest.mark.parametrize("header", [
	_without(_plain_car(), "CRVAL1"),
	_without(_plain_car(latitude_first=True), "CRVAL1"),
	_plain_car(CRPIX1=""),
	_plain_car(CRVAL2=""),
	_plain_car(CTYPE1A="RA---CAR", CTYPE2A="DEC--CAR"), # AST makes no frame of this
	_plain_car(CTYPE1A="GLON-CAR", CTYPE2A="GLAT-CAR", CRVAL1A=3.0),
], ids=["no-crval1", "dec-first-no-crval1", "blank-crpix1", "blank-crval2", "bare-alternate", "partial-alternate"])
def test_car_header_with_cards_left_out_is_read(header):
	primary = header.copy()
	for keyword in list(primary):
		if keyword.endswith("A") or primary[keyword] == "":
			del primary[keyword]
	expected = _sky_positions(primary, [(10.0, 20.0)])[0]
	got = ASTFrameSet.fromFITSHeader(header).convertPoints([10.0, 20.0])
	assert SkyCoord(*_as_frame(header, got), unit="deg").separation(SkyCoord(*expected, unit="deg")).arcsec < 1e-3


def test_car_header_with_many_axes_is_read_in_little_memory():
	header = CAR_HEADERS["dec-first"].copy()
	header["NAXIS"] = 8
	for axis in range(3, 9):
		header.update({f"NAXIS{axis}": 4, f"CTYPE{axis}": f"AXIS{axis}", f"CRVAL{axis}": 1.0, f"CRPIX{axis}": 1.0,
		               f"CD{axis}_{axis}": 1.0})
	tracemalloc.start()
	try:
		frames = ASTFrameSet.fromFITSHeader(header)
		_, peak = tracemalloc.get_traced_memory()
	finally:
		tracemalloc.stop()
	assert peak < 50e6
	expected = _sky_positions(CAR_HEADERS["dec-first"], [(50.5, 50.5)])[0]
	position = np.degrees(frames.convertPoints([50.5, 50.5] + [1.0] * 6)) # not a sky frame: radians
	assert SkyCoord(position[1], position[0], unit="deg").separation(SkyCoord(*expected, unit="deg")).arcsec < 1e-3
