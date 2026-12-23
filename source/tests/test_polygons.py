
import pytest
import numpy as np

import starlink.Ast as Ast
from cornish import ASTPolygon, ASTBox, ASTICRSFrame
import astropy.units as u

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
	is smaller than a hemisphere: the signed solid angles of a triangle fan
	(Van Oosterom and Strackee 1983), independent of AST.
	'''
	lon, lat = np.radians(vertices).T
	v = np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)]).T
	a = v[0]
	return abs(sum(2 * np.arctan2(np.dot(a, np.cross(b, c)), 1 + a@b + b@c + c@a)
	               for b, c in zip(v[1:-1], v[2:])))

# vertices (lon, lat), a point of the shape they outline
sky_polygon_area_tests = {
	"octant": ([(0, 0), (90, 0), (90, 90)], (45, 30)),
	"small": ([(10, 20), (10.01, 20), (10.01, 20.01), (10, 20.01)], (10.005, 20.005)),
	"wide": ([(0, -40), (100, -40), (100, 40), (0, 40)], (50, 0)),
	"concave": ([(0, 0), (60, 0), (60, 60), (30, 10), (0, 60)], (30, 5)),
	"contains_pole": ([(0, 60), (90, 60), (180, 60), (270, 60)], (0, 89)),
	"crosses_ra0": ([(350, -10), (10, -10), (10, 10), (350, 10)], (0, 0)),
	"closed_ring": ([(0, 0), (10, 0), (10, 10), (0, 0)], (7, 3)),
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
	sides = []
	for winding in (vertices, vertices[::-1]):
		points = [v[::-1] for v in winding] if latitude_first else winding
		polygon = ASTPolygon(frame=_sky_frame(latitude_first), points=points)
		holds_shape = polygon.containsPoint(interior[::-1] if latitude_first else interior)
		sides.append(holds_shape)
		expected = enclosed if holds_shape else 4*np.pi - enclosed
		assert polygon.area.to_value(u.sr) == pytest.approx(expected, rel=1e-6)
		polygon.negate()
		assert polygon.area.to_value(u.sr) == pytest.approx(4*np.pi - expected, rel=1e-6)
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
