'''
``bounds`` and ``boundingCircle()`` of sky regions must hold the region, and no
more than it needs.

The expected values come from positions sampled from each shape with numpy
alone: great circle sides by interpolation, circles from their centre and
radius, boxes from their longitudes and latitudes, and membership from the side
of each great circle a position is on.
'''

import math

import numpy as np
import pytest
import astropy.units as u
import starlink.Ast as Ast

from cornish import ASTBox, ASTCircle, ASTICRSFrame, ASTPolygon
from cornish.mapping.frame.sky_frame import ASTSkyFrame

SAMPLES = 1500   # along each side of a sampled shape
HELD = 1e-7      # deg by which a sample may be outside, for rounding
LOOSE = 0.25     # deg by which bounds may pass the samples of a thin corner


def vec(lon, lat):
	lon, lat = np.radians(lon), np.radians(lat)
	return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1)


def lon_lat(points):
	return (np.degrees(np.arctan2(points[:, 1], points[:, 0])) % 360,
	        np.degrees(np.arcsin(np.clip(points[:, 2], -1, 1))))


def unit(points):
	return points / np.linalg.norm(points, axis=-1, keepdims=True)


def around(centre, distance, bearing):
	''' unit vectors ``distance`` degrees from the vector ``centre`` '''
	east = unit(np.cross([0, 0, 1.0], centre))
	north = np.cross(centre, east)
	distance, bearing = np.radians(distance), np.asarray(bearing)
	return (np.cos(distance)[..., None] * centre
	        + np.sin(distance)[..., None] * (np.cos(bearing)[..., None] * east + np.sin(bearing)[..., None] * north))


class Circle:
	def __init__(self, centre, radius):
		self.centre, self.radius, self.axis = centre, radius, vec(*centre)

	def region(self, frame):
		return ASTCircle(frame=frame, center=self.centre, radius=self.radius)

	def boundary(self):
		return around(self.axis, np.full(4 * SAMPLES, self.radius), np.linspace(0, 2 * np.pi, 4 * SAMPLES))

	def contains(self, points):
		return points @ self.axis >= math.cos(math.radians(self.radius))

	def inside(self, rng):
		return around(self.axis, self.radius * np.sqrt(rng.uniform(0, 1, 300)), rng.uniform(0, 2 * np.pi, 300))


class Polygon:
	''' star-shaped about ``centre`` (no two vertices 180 deg of bearing apart) '''

	def __init__(self, rng, centre, radius, sides):
		self.axis = vec(*centre)
		bearing = (np.arange(sides) + rng.uniform(0.3, 0.7, sides)) * 2 * np.pi / sides
		self.vertices = around(self.axis, radius * rng.uniform(0.4, 1, sides), bearing)

	def region(self, frame):
		points = np.array(lon_lat(self.vertices)).T
		polygon = ASTPolygon(frame=frame, points=points)
		if not polygon.containsPoint(np.array(lon_lat(self.axis[None])).ravel()):
			polygon = ASTPolygon(frame=frame, points=points[::-1])
		return polygon

	def boundary(self):
		following = np.roll(self.vertices, -1, axis=0)
		t = np.linspace(0, 1, SAMPLES)[:, None]
		sides = []
		for a, b in zip(self.vertices, following):
			angle = math.acos(a @ b)
			sides.append((np.sin((1 - t) * angle) * a + np.sin(t * angle) * b) / math.sin(angle))
		return np.concatenate(sides)

	def contains(self, points):
		''' in one of the triangles from the centre to a side '''
		found = np.zeros(len(points), dtype=bool)
		for a, b in zip(self.vertices, np.roll(self.vertices, -1, axis=0)):
			corners = (self.axis, a, b)
			signs = [points @ np.cross(corners[i], corners[(i + 1) % 3]) for i in range(3)]
			found |= np.all(np.array(signs) >= -1e-12, axis=0) | np.all(np.array(signs) <= 1e-12, axis=0)
		return found & (points @ self.axis > 0)

	def inside(self, rng):
		a = self.vertices
		b = np.roll(a, -1, axis=0)
		which = rng.integers(0, len(a), 300)
		weight = rng.dirichlet([1, 1, 1], 300)
		return unit(weight[:, :1] * self.axis + weight[:, 1:2] * a[which] + weight[:, 2:] * b[which])


class Box:
	def __init__(self, centre, half_width, half_height):
		self.centre, self.half_width, self.half_height = centre, half_width, half_height

	def region(self, frame):
		lon, lat = self.centre
		return ASTBox.fromCentreAndCorner(frame, centre=self.centre,
		                                  corner=(lon + self.half_width, lat + self.half_height))

	def _ranges(self):
		lon, lat = self.centre
		return lon - self.half_width, max(lat - self.half_height, -90), min(lat + self.half_height, 90)

	def boundary(self):
		west, south, north = self._ranges()
		lons = west + np.linspace(0, 2 * self.half_width, SAMPLES)
		lats = np.linspace(south, north, SAMPLES)
		return np.concatenate([vec(lons, np.full(SAMPLES, south)), vec(lons, np.full(SAMPLES, north)),
		                       vec(np.full(SAMPLES, west), lats), vec(np.full(SAMPLES, west + 2 * self.half_width), lats)])

	def contains(self, points):
		west, south, north = self._ranges()
		lon, lat = lon_lat(points)
		return ((lon - west) % 360 <= 2 * self.half_width) & (lat >= south) & (lat <= north)

	def inside(self, rng):
		west, south, north = self._ranges()
		return vec(west + rng.uniform(0, 2 * self.half_width, 300), rng.uniform(south, north, 300))


def shape(rng, centre, radius):
	kind = rng.integers(3)
	if kind == 0:
		return Circle(centre, radius)
	if kind == 1:
		return Polygon(rng, centre, radius, int(rng.integers(3, 9)))
	return Box(centre, radius, min(radius * rng.uniform(0.3, 1), 89 - abs(centre[1]) if abs(centre[1]) < 89 else 1))


def random_centre(rng):
	''' anywhere, with the poles and longitude 0 more often than their share '''
	which = rng.integers(4)
	if which == 0:
		return (rng.uniform(0, 360), rng.choice([-1, 1]) * rng.uniform(75, 89))
	if which == 1:
		return (rng.uniform(-5, 5) % 360, rng.uniform(-60, 60))
	return (rng.uniform(0, 360), math.degrees(math.asin(rng.uniform(-0.97, 0.97))))


POLES = np.array([[0, 0, 1.0], [0, 0, -1.0]])


def check(region, samples, poles=(False, False)):
	'''
	Every sample is in the bounds and the bounding circle; the bounds pass the
	samples by no more than LOOSE, and no nearby centre gives a smaller circle.
	'''
	# a pole inside is a sample too
	samples = np.concatenate([samples, POLES[np.array(poles)]])
	lon, lat = lon_lat(samples)
	lower, upper = region.bounds
	assert lat.min() >= lower[1] - HELD and lat.max() <= upper[1] + HELD
	assert lat.min() <= lower[1] + LOOSE and lat.max() >= upper[1] - LOOSE

	# a region with every longitude reads 0 to 0
	width = (upper[0] - lower[0]) % 360
	if width:
		east = (lon - lower[0]) % 360
		assert np.all((east <= width + HELD) | (east >= 360 - HELD))
		scale = math.cos(math.radians(min(np.abs(lat).max(), 89.9)))
		centred = (lon - (lower[0] + width / 2) + 180) % 360 - 180
		assert (width / 2 - np.abs(centred).max()) * scale <= LOOSE

	circle = region.boundingCircle()
	centre, radius = vec(*circle.center), circle.radius.to_value(u.deg)
	def reach(c):
		return math.degrees(math.acos(np.clip((samples @ c).min(), -1, 1)))
	assert reach(centre) <= radius + 1e-6
	if radius < 89:
		assert radius <= reach(centre) + LOOSE
		step = 0.3 + radius / 100
		moved = around(centre, np.full(8, step), np.arange(8) * np.pi / 4)
		assert min(reach(c) for c in moved) >= radius - LOOSE


@pytest.mark.parametrize("seed", range(10))
def test_random_polygons(seed):
	rng = np.random.default_rng(seed)
	frame = ASTICRSFrame()
	for _ in range(50):
		polygon = Polygon(rng, random_centre(rng), 10**rng.uniform(-2, 1.7), int(rng.integers(3, 12)))
		check(polygon.region(frame), np.concatenate([polygon.boundary(), polygon.inside(rng)]),
		      polygon.contains(POLES))


@pytest.mark.parametrize("seed", range(10))
def test_random_intersections_and_differences(seed):
	rng = np.random.default_rng(1000 + seed)
	frame = ASTICRSFrame()
	done = 0
	while done < 55:
		centre, radius = random_centre(rng), 10**rng.uniform(-1, 1.5)
		first = shape(rng, centre, radius)
		bearing = rng.uniform(0, 2 * np.pi)
		near = around(vec(*centre), np.array(radius * rng.uniform(0.2, 1.2)), bearing)
		near = tuple(float(x[0]) for x in lon_lat(near[None]))
		if abs(near[1]) > 89:
			continue
		second = shape(rng, near, radius * rng.uniform(0.3, 1.5))
		subtract = done % 5 == 4
		edges = [a[b.contains(a) != subtract] for a, b in
		         ((first.boundary(), second), (second.boundary(), first))]
		if subtract:
			edges[1] = second.boundary()[first.contains(second.boundary())]
		samples = np.concatenate(edges)
		points = first.inside(rng)
		inner = points[second.contains(points) != subtract]
		if len(inner) < 10 or len(samples) < 100:
			continue # little or nothing in common
		a, b = first.region(frame), second.region(frame)
		check(a - b if subtract else a & b, np.concatenate([samples, inner]),
		      first.contains(POLES) & (second.contains(POLES) != subtract))
		done += 1


def test_a_side_reaches_past_its_vertices():
	polygon = ASTPolygon(frame=ASTICRSFrame(), points=[(40, 60), (60, 50), (80, 60)])
	if not polygon.containsPoint((60, 55)):
		polygon = ASTPolygon(frame=ASTICRSFrame(), points=[(80, 60), (60, 50), (40, 60)])
	lower, upper = polygon.bounds
	# the middle of a great circle arc between two points of one parallel
	expected = math.degrees(math.atan(math.tan(math.radians(60)) / math.cos(math.radians(20))))
	assert upper[1] == pytest.approx(expected, abs=1e-9)
	assert (lower[0], upper[0], lower[1]) == pytest.approx((40, 80, 50), abs=1e-9)


@pytest.mark.parametrize("sign", [1, -1])
def test_a_pole_inside(sign):
	frame = ASTICRSFrame()
	points = [(0, sign * 80), (120, sign * 80), (240, sign * 80)]
	polygon = ASTPolygon(frame=frame, points=points)
	if not polygon.containsPoint((0, sign * 89)):
		polygon = ASTPolygon(frame=frame, points=points[::-1])
	lower, upper = polygon.bounds
	edge, pole = (lower[1], upper[1]) if sign > 0 else (upper[1], lower[1])
	assert edge == pytest.approx(sign * 80, abs=1e-9)
	assert pole == pytest.approx(sign * 90)
	assert (lower[0], upper[0]) == (0, 0)
	with pytest.raises(ValueError):
		polygon.boundingBox()


def test_across_longitude_zero_and_latitude_first():
	points = [(350, 10), (10, 10), (10, 20), (350, 20)]
	for order in (points, points[::-1]):
		polygon = ASTPolygon(frame=ASTICRSFrame(), points=order)
		if polygon.containsPoint((0, 15)):
			break
	lower, upper = polygon.bounds
	top = math.degrees(math.atan(math.tan(math.radians(20)) / math.cos(math.radians(10))))
	assert (lower[0], upper[0], lower[1], upper[1]) == pytest.approx((350, 10, 10, top), abs=1e-9)

	turned = ASTSkyFrame()
	turned.astObject.permaxes([2, 1])
	for order in (points, points[::-1]):
		other = ASTPolygon(frame=turned, points=[p[::-1] for p in order])
		if other.containsPoint((15, 0)):
			break
	lower, upper = other.bounds
	assert (lower[1], upper[1], lower[0], upper[0]) == pytest.approx((350, 10, 10, top), abs=1e-9)


@pytest.mark.parametrize("accessor", [lambda r: r.bounds, lambda r: r.boundingCircle()])
def test_nothing_in_common_raises(accessor):
	frame = ASTICRSFrame()
	with pytest.raises(ValueError, match="empty"):
		accessor(ASTCircle(frame=frame, center=(10, 0), radius=1) & ASTCircle(frame=frame, center=(20, 0), radius=1))


@pytest.mark.parametrize("system", ["Galactic", "FK5", "FK4"])
def test_a_mapped_intersection(system):
	''' an intersection mapped into another sky system, against astropy '''
	from astropy.coordinates import SkyCoord

	frame = ASTICRSFrame()
	first, second = Circle((30, 40), 8), Circle((38, 42), 6)
	compound = first.region(frame) & second.region(frame)
	destination = Ast.SkyFrame(f"System={system}")
	mapped = compound.regionWithMapping(frame.astObject.convert(destination), destination)

	edges = np.concatenate([first.boundary()[second.contains(first.boundary())],
	                        second.boundary()[first.contains(second.boundary())]])
	name = {"Galactic": "galactic", "FK5": "fk5", "FK4": "fk4"}[system]
	there = SkyCoord(*lon_lat(edges), unit="deg").transform_to(name).spherical
	lower, upper = mapped.bounds
	lon, lat = there.lon.deg, there.lat.deg
	assert (lower[0], upper[0], lower[1], upper[1]) == pytest.approx(
		(lon.min(), lon.max(), lat.min(), lat.max()), abs=0.01) # the samples' spacing


@pytest.mark.parametrize("seed", range(10))
def test_random_nested_regions_are_held(seed):
	''' unions, intersections, differences and symmetric differences of each other, many round a pole '''
	rng = np.random.default_rng(2000 + seed)
	frame = ASTICRSFrame()

	def tree(centre, depth):
		if depth == 0 or rng.random() < 0.3:
			radius = rng.uniform(2, 15)
			near = (centre[0] + rng.uniform(-radius, radius), float(np.clip(centre[1] + rng.uniform(-radius, radius), -89, 89)))
			leaf = shape(rng, near, radius)
			return leaf.region(frame), leaf.contains
		(a, in_a), (b, in_b) = tree(centre, depth - 1), tree(centre, depth - 1)
		operation = rng.integers(4)
		if operation == 0:
			return a & b, lambda p: in_a(p) & in_b(p)
		if operation == 1:
			return a | b, lambda p: in_a(p) | in_b(p)
		if operation == 2:
			return a - b, lambda p: in_a(p) & ~in_b(p)
		return a ^ b, lambda p: in_a(p) != in_b(p)

	held = 0
	while held < 8:
		centre = random_centre(rng)
		region, contains = tree(centre, 3)
		points = unit(vec(*centre) + 0.3 * rng.normal(size=(20000, 3)))
		points = points[contains(points)]
		if not len(points):
			continue
		lon, lat = lon_lat(points)
		lower, upper = region.bounds
		assert lat.min() >= lower[1] - HELD and lat.max() <= upper[1] + HELD
		width = (upper[0] - lower[0]) % 360
		if width:
			east = (lon - lower[0]) % 360
			assert np.all((east <= width + HELD) | (east >= 360 - HELD))
		circle = region.boundingCircle()
		assert np.degrees(np.arccos(np.clip(points @ vec(*circle.center), -1, 1))).max() <= circle.radius.to_value(u.deg) + 1e-6
		held += 1


@pytest.mark.parametrize("centre", [(10, 0), (200, -35), (80, 89.9)])
@pytest.mark.parametrize("arcsec", [0.01, 1, 60])
def test_small_circles_that_cross(centre, arcsec):
	''' a lens of two circles one radius apart: its corners are 0.866 of a radius off the line between them '''
	radius = arcsec / 3600
	frame = ASTICRSFrame()
	second = (centre[0], centre[1] - radius)
	lens = (ASTCircle(frame=frame, center=centre, radius=radius)
	        & ASTCircle(frame=frame, center=second, radius=radius))
	lower, upper = lens.bounds
	assert (lower[1], upper[1]) == pytest.approx((centre[1] - radius, centre[1]), abs=radius * 1e-4)
	half_width = math.sqrt(0.75) * radius / math.cos(math.radians(centre[1] - radius / 2))
	# (flat geometry: within 1% this near the pole)
	assert ((upper[0] - lower[0]) % 360) / 2 == pytest.approx(half_width, rel=1e-2)
	assert lens.boundingCircle().radius.to_value(u.deg) == pytest.approx(math.sqrt(0.75) * radius, rel=1e-4)


@pytest.mark.parametrize("sign", [1, -1])
@pytest.mark.parametrize("arcsec", [0.001, 0.01, 1])
def test_a_small_circle_on_a_pole(sign, arcsec):
	radius = arcsec / 3600
	circle = ASTCircle(frame=ASTICRSFrame(), center=(0, sign * 90), radius=radius)
	lower, upper = circle.bounds
	assert sorted([lower[1], upper[1]]) == pytest.approx(sorted([sign * 90, sign * (90 - radius)]), abs=radius * 1e-4)
	assert (lower[0], upper[0]) == (0, 0)


def test_a_small_polygon_intersection():
	frame = ASTICRSFrame()
	side = 1 / 3600
	def square(lon, lat):
		points = [(lon, lat), (lon, lat + side), (lon + side, lat + side), (lon + side, lat)]
		polygon = ASTPolygon(frame=frame, points=points)
		return polygon if polygon.area.value < 1 else ASTPolygon(frame=frame, points=points[::-1])
	lower, upper = (square(50, 0) & square(50 + side / 2, side / 2)).bounds
	assert [*lower, *upper] == pytest.approx([50 + side / 2, side / 2, 50 + side, side], abs=side * 1e-4)


def test_a_polygon_whose_sides_cross_raises_in_an_intersection():
	frame = ASTICRSFrame()
	bowtie = ASTPolygon(frame=frame, points=[(0, 0), (10, 10), (10, 0), (0, 10)])
	with pytest.raises(ValueError, match="sides that cross"):
		(bowtie & ASTCircle(frame=frame, center=(5, 5), radius=4)).bounds
