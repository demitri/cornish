'''
DS9 region text and AST native text (SPEC-02).

The DS9 text is judged by astropy-regions, which parses it, against the region
it was written from. A side of a DS9 polygon is a great circle: its membership
is taken in a tangent-plane projection, where great circles are straight lines.
'''

import numpy as np
import pytest
import starlink.Ast as Ast
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from regions import Regions, CircleSkyRegion, PolygonSkyRegion, PixCoord

from cornish import (ASTBox, ASTCircle, ASTPolygon, ASTCompoundRegion, ASTRegion, ASTMoc,
                     ASTICRSFrame, ASTFrame)
from cornish.exc import SerializationNotPossible
from conftest import GOLDEN_TAN_CARDS

ARCSEC = 1 / 3600


def icrs():
	return ASTICRSFrame()

def sky_frame(system):
	return Ast.SkyFrame(f"System={system}")


class DS9:
	''' DS9 text as astropy-regions reads it: the include lines without the exclude lines '''

	def __init__(self, text):
		assert text.startswith("# Region file format: DS9\nicrs\n")
		self.regions = list(Regions.parse(text, format="ds9"))
		assert len(self.regions) == len(text.splitlines()) - 2
		self.include = [r for r in self.regions if r.meta.get("include", 1) in (1, True)]
		self.exclude = [r for r in self.regions if r not in self.include]
		assert [line.startswith("-") for line in text.splitlines()[2:]] == [r in self.exclude for r in self.regions]

	def _one(self, region, points:SkyCoord) -> np.ndarray:
		if isinstance(region, CircleSkyRegion):
			return region.center.separation(points) <= region.radius
		assert isinstance(region, PolygonSkyRegion)
		vertices = region.vertices
		xyz = vertices.cartesian.xyz.value.sum(axis=1)
		middle = SkyCoord(x=xyz[0], y=xyz[1], z=xyz[2], representation_type="cartesian", frame="icrs")
		middle = SkyCoord(middle.spherical.lon, middle.spherical.lat)
		wcs = WCS(naxis=2)
		wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
		wcs.wcs.crval = [middle.ra.deg, middle.dec.deg]
		wcs.wcs.cdelt = [-0.01, 0.01]
		wcs.wcs.crpix = [1, 1]
		x, y = wcs.world_to_pixel(points)
		front = middle.separation(points) < 89.5 * u.deg
		flat = region.to_pixel(wcs)
		return front & flat.contains(PixCoord(np.nan_to_num(x), np.nan_to_num(y)))

	def contains(self, lon, lat) -> np.ndarray:
		points = SkyCoord(lon, lat, unit="deg", frame="icrs")
		inside = np.zeros(points.shape, dtype=bool)
		for region in self.include:
			inside |= self._one(region, points)
		for region in self.exclude:
			inside &= ~self._one(region, points)
		return inside

	def boundary_points(self, rng, spread):
		'''
		ICRS positions on both sides of every written boundary, at right angles
		to it and between 0.3 and 1 times ``spread`` degrees from it.
		'''
		lons, lats = [], []
		for region in self.regions:
			if isinstance(region, CircleSkyRegion):
				ring = region.center.directional_offset_by(rng.uniform(0, 360, 150) * u.deg, region.radius)
				across = ring.position_angle(region.center)
			else:
				start = region.vertices
				end = SkyCoord(np.roll(start.ra, -1), np.roll(start.dec, -1))
				pick = rng.integers(0, len(start), 150)
				position_angle = start[pick].position_angle(end[pick])
				along = start[pick].separation(end[pick]) * rng.uniform(0.02, 0.98, 150)
				ring = start[pick].directional_offset_by(position_angle, along)
				across = ring.position_angle(end[pick]) + 90 * u.deg
			moved = ring.directional_offset_by(across, rng.choice([-1, 1], 150)
			                                   * rng.uniform(0.3, 1.0, 150) * spread * u.deg)
			lons.extend(moved.ra.deg)
			lats.extend(moved.dec.deg)
		return np.array(lons), np.array(lats)


def random_sky(rng, count):
	return rng.uniform(0, 360, count), np.degrees(np.arcsin(rng.uniform(-1, 1, count)))


def near(rng, lon, lat, radius, count):
	centre = SkyCoord(lon, lat, unit="deg")
	points = centre.directional_offset_by(rng.uniform(0, 360, count) * u.deg,
	                                      radius * np.sqrt(rng.uniform(0, 1, count)) * u.deg)
	return points.ra.deg, points.dec.deg


def assert_same(region, ds9, lon, lat, mixed=True):
	''' ``region`` (in ICRS) and the DS9 text agree at every position '''
	said = ds9.contains(lon, lat)
	truth = np.array([region.containsPoint((a, b)) for a, b in zip(lon, lat)])
	# positions about a boundary must fall on both sides of it
	assert not mixed or (truth.any() and not truth.all())
	wrong = np.nonzero(said != truth)[0]
	assert len(wrong) == 0, [(lon[i], lat[i], bool(truth[i])) for i in wrong[:5]]


def box_truth(lon, lat, west, east, south, north):
	return ((lon - west) % 360 <= (east - west) % 360) & (lat >= south) & (lat <= north)


def star(centre, radius):
	return ASTCircle(frame=icrs(), center=centre, radius=radius)


def footprint():
	return ASTPolygon.fromFITSHeader(dict(GOLDEN_TAN_CARDS, NAXIS=2))


REGIONS = {
	"circle": lambda: star((30, 45), 2),
	"circle at longitude 0": lambda: star((0, 0), 3),
	"circle over the north pole": lambda: star((100, 89), 3),
	"circle over the south pole": lambda: star((0, -90), 1.5),
	"small circle": lambda: star((200, -30), 0.001),
	"box": lambda: ASTBox.fromCorners(icrs(), corners=([10, 60], [20, 70])),
	"box across longitude 0": lambda: ASTBox.fromCentreAndCorner(icrs(), centre=[0, -40], corner=[5, -37]),
	"box to the pole": lambda: ASTBox.fromCorners(icrs(), corners=([10, 85], [50, 90])),
	"wide box": lambda: ASTBox.fromCentreAndCorner(icrs(), centre=[180, 30], corner=[240, 40]),
	"polygon": lambda: ASTPolygon(frame=icrs(), points=[[10, 10], [9, 11], [11, 11]]),
	"polygon at longitude 0": lambda: ASTPolygon(frame=icrs(), points=[[2, -1], [358, -1], [358, 1], [0, 0.2], [2, 1]]),
	"polygon at the pole": lambda: ASTPolygon(frame=icrs(), points=[[0, 85], [90, 85], [180, 85], [270, 85]][::-1]),
	"union": lambda: star((10, 10), 2) | star((13, 10), 2),
	"union of three": lambda: star((359, 0), 2).union(ASTBox.fromCorners(icrs(), corners=([1, -1], [4, 1])),
	                                                 ASTPolygon(frame=icrs(), points=[[10, 10], [9, 11], [11, 11]])),
	"difference": lambda: star((10, 10), 3) - star((12, 10), 2),
	"ring": lambda: star((0, 89), 4) - star((0, 89), 2),
	"footprint": lambda: footprint(),
	"circle and the outside of a polygon": lambda: star((10, 10.5), 3) & ASTPolygon(
		frame=icrs(), points=[[10, 10], [11, 11], [9, 11]]),
	"difference of unions": lambda: (star((10, 10), 3) | star((15, 10), 3)) - (star((12, 10), 1) | star((16, 11), 1)),
	"two differences": lambda: star((10, 10), 3) - star((10, 11), 1) - star((10, 9), 1),
	"box without a circle": lambda: ASTBox.fromCentreAndCorner(icrs(), centre=[0, 0], corner=[5, 5]) - star((0, 0), 2),
	# two corners ten degrees apart in longitude with the box the long way round
	"box round the pole": lambda: ASTBox.fromCorners(icrs(), corners=([350, -70], [10, -60])),
}


@pytest.mark.parametrize("name", REGIONS)
def test_ds9_names_the_same_region(name):
	region = REGIONS[name]()
	before = region.toAstString()
	ds9 = DS9(region.toDS9())
	assert region.toAstString() == before

	rng = np.random.default_rng(20261223)
	lon, lat = random_sky(rng, 300)
	assert_same(region, ds9, lon, lat, mixed=False)
	# about the shapes, and within 3 arcsec of every written boundary
	lon, lat = ds9.boundary_points(rng, 3 * ARCSEC)
	assert_same(region, ds9, lon, lat)
	middle = region.boundaryPointMesh()[0] if name != "small circle" else (200, -30)
	lon, lat = near(rng, *middle, 0.002 if name == "small circle" else 6, 600)
	assert_same(region, ds9, lon, lat)


@pytest.mark.parametrize("corners, limits", [
	(([10, 60], [20, 70]), (10, 20, 60, 70)),
	(([350, -70], [10, -60]), (10, 350, -70, -60)),
	(([10, 85], [50, 90]), (10, 50, 85, 90)),
])
def test_box_sides_of_constant_declination_are_followed(corners, limits):
	''' Four DS9 corners would be 5.7 arcmin from the Dec 70 side of the first box. '''
	box = ASTBox.fromCorners(icrs(), corners=corners)
	ds9 = DS9(box.toDS9())
	west, east, south, north = limits
	rng = np.random.default_rng(1)
	for latitude in (south, north):
		lon = (west + rng.uniform(0.001, 0.999, 500) * ((east - west) % 360)) % 360
		for offset in (-0.2, 0.2):  # arcsec: twice the tolerance
			lat = np.full(500, latitude + offset * ARCSEC)
			if lat[0] < 90:
				assert np.array_equal(ds9.contains(lon, lat), box_truth(lon, lat, *limits))
	# the box is still a box
	assert box.astObject.Class == "Box"


def test_ds9_text():
	text = (star((30, 45), 2) - star((30, 45), 0.5)).toDS9()
	assert text == ('# Region file format: DS9\n'
	                'icrs\n'
	                'circle(30.0000000000,45.0000000000,7200.0000000")\n'
	                '-circle(30.0000000000,45.0000000000,1800.0000000")\n')
	polygon = ASTPolygon(frame=icrs(), points=[[10, 10], [9, 11], [11, 11]]).toDS9().splitlines()
	assert polygon[2].startswith("polygon(") and polygon[2].count(",") == 5


@pytest.mark.parametrize("system", ["GALACTIC", "FK5", "FK4", "ECLIPTIC"])
def test_other_sky_systems_are_converted(system):
	frame = sky_frame(system)
	regions = [ASTCircle(frame=frame, center=(120, 20), radius=8),
	           ASTBox.fromCorners(frame, corners=([100, 40], [130, 50])),
	           ASTPolygon(frame=frame, points=[[10, -10], [9, 31], [41, 11]])]
	to_native = sky_frame("ICRS").convert(frame, "")
	rng = np.random.default_rng(2)
	for region in regions:
		ds9 = DS9(region.toDS9())
		lon, lat = ds9.boundary_points(rng, 3 * ARCSEC)
		native = np.degrees(to_native.tran(np.radians([lon, lat])))
		truth = np.array([region.containsPoint((a, b)) for a, b in native.T])
		assert truth.any() and not truth.all()
		assert np.array_equal(ds9.contains(lon, lat), truth)


def test_union_across_sky_systems():
	galactic = ASTCircle(frame=sky_frame("GALACTIC"), center=(120, -50), radius=1)
	text = (star((10, 10), 2) | galactic).toDS9()
	ds9 = DS9(text)
	position = SkyCoord(120, -50, unit="deg", frame="galactic").icrs
	circle = ds9.include[1]
	assert circle.center.separation(position) < 0.1 * u.arcsec
	assert abs(circle.radius - 1 * u.deg) < 0.1 * u.arcsec


def test_region_mapped_from_pixels():
	''' a circle mapped to the sky through a sheared scale is not a circle there '''
	pixels = Ast.Frame(2)
	# sheared, and moved away from longitude 0: AST's answers for a linear map are not periodic
	shear = Ast.CmpMap(Ast.MatrixMap([[0.001, 0.0005], [0.0, 0.001]]), Ast.ShiftMap([1.0, 0.3]), 1)
	frame = sky_frame("ICRS")
	circle = Ast.Circle(pixels, 1, [10, 10], [20])
	box = Ast.Box(pixels, 1, [0, 0], [30, 30])
	polygon = Ast.Polygon(pixels, [[0, 40, 10], [0, 5, 30]])
	for pixel_region in (circle, box, polygon,
	                     Ast.CmpRegion(box, Ast.Circle(pixels, 1, [50, 0], [10]), Ast.OR)):
		mapped = ASTRegion.fromAstObject(pixel_region.mapregion(shear, frame))
		ds9 = DS9(mapped.toDS9())
		assert all(isinstance(written, PolygonSkyRegion) for written in ds9.include)
		lon, lat = ds9.boundary_points(np.random.default_rng(3), 3 * ARCSEC)
		assert_same(mapped, ds9, lon, lat)


def test_latitude_first_frame():
	frame = sky_frame("ICRS")
	frame.permaxes([2, 1])
	box = ASTBox.fromCorners(frame, corners=([60, 10], [70, 20]))
	polygon = ASTPolygon(frame=frame, points=[[10, 30], [11, 29], [11, 31]])
	rng = np.random.default_rng(5)
	for region in (box, box - ASTCircle(frame=frame, center=(65, 15), radius=2), polygon):
		ds9 = DS9(region.toDS9())
		lon, lat = ds9.boundary_points(rng, 3 * ARCSEC)
		truth = np.array([region.containsPoint((b, a)) for a, b in zip(lon, lat)])
		assert truth.any() and not truth.all()
		assert np.array_equal(ds9.contains(lon, lat), truth)


SECOND_OF_ARC = np.radians(ARCSEC)


@pytest.mark.parametrize("make, mapping", [
	(lambda pixels: Ast.Circle(pixels, 1, [10, 10], [20]), Ast.MatrixMap([[0.001, 0.0005], [0.0, 0.001]])),
	# smaller than the distance from a boundary at which the text is usually compared
	(lambda pixels: Ast.Circle(pixels, 1, [0, 0.3], [SECOND_OF_ARC]), Ast.UnitMap(2)),
], ids=["sheared", "one arcsec circle"])
def test_region_that_answers_differently_round_the_sky_raises(make, mapping):
	''' a linear map to the sky across longitude 0: containsPoint sees only half of it '''
	mapped = ASTRegion.fromAstObject(make(Ast.Frame(2)).mapregion(mapping, sky_frame("ICRS")))
	with pytest.raises(SerializationNotPossible, match="disagrees"):
		mapped.toDS9()


def raw_ellipse():
	return Ast.Ellipse(sky_frame("ICRS"), 0, [0.2, 0.2], [0.22, 0.2], [0.2, 0.21])


@pytest.mark.parametrize("make, message", [
	(lambda: star((10, 10), 2) & star((11, 10), 2), "intersection"),
	(lambda: star((10, 10), 2) ^ star((11, 10), 2), "symmetric difference"),
	(lambda: ~star((10, 10), 2), "outside"),
	(lambda: ~(star((10, 10), 2) | star((20, 10), 2)), "outside"),
	(lambda: ~(star((10, 10), 3) - star((11, 10), 1)), "negation of a difference"),
	(lambda: (star((10, 10), 3) - star((11, 10), 1)) | star((11, 10), 0.5), "union of shapes"),
	(lambda: star((10, 10), 3) | ~star((11, 10), 1), "union of shapes"),
	(lambda: star((10, 10), 3) - ~star((11, 10), 1), "intersection"),
	(lambda: star((10, 10), 3) | raw_ellipse(), "'Ellipse' region cannot"),
	(lambda: ASTPolygon(frame=icrs(), points=[[10, 10], [11, 11], [9, 11]]), "outside"),
	(lambda: ASTPolygon(frame=icrs(), points=[[10, 10], [12, 12], [12, 10], [10, 13]]), "crosses itself"),
	(lambda: ASTBox.fromCentreAndCorner(icrs(), centre=[180, 0], corner=[280, 10]), "half the sky"),
	(lambda: ASTCircle(frame=Ast.Frame(2), center=(5, 5), radius=2), "on the sky"),
	(lambda: ASTCircle(frame=sky_frame("AZEL"), center=(5, 5), radius=2), "'AZEL' system"),
	# longitude is measured from the Sun, so it means a different place each day
	(lambda: ASTCircle(frame=sky_frame("HELIOECLIPTIC"), center=(5, 5), radius=2), "'HELIOECLIPTIC' system"),
	(lambda: ASTMoc.fromString("5/100"), "'Moc' region cannot"),
])
def test_what_ds9_cannot_say_raises(make, message):
	region = make()
	with pytest.raises(SerializationNotPossible, match=message):
		region.toDS9()


# ----------------------------------------------------------------------
# AST native text
# ----------------------------------------------------------------------

AST_REGIONS = dict(REGIONS)
AST_REGIONS.update({
	"negated circle": lambda: ~star((10, 10), 2),
	"intersection": lambda: star((10, 10), 2) & star((11, 10), 2),
	"symmetric difference": lambda: star((10, 10), 2) ^ star((11, 10), 2),
	"galactic polygon": lambda: ASTPolygon(frame=sky_frame("GALACTIC"), points=[[10, -10], [9, 31], [41, 11]]),
	"no uncertainty": lambda: ASTCircle(frame=icrs(), center=(1, 2), radius=1, uncertainty=None),
	"wide uncertainty": lambda: ASTCircle(frame=icrs(), center=(1, 2), radius=1, uncertainty=0.05),
	"negated polygon": lambda: ~ASTPolygon(frame=icrs(), points=[[10, 10], [9, 11], [11, 11]]),
	"negated union": lambda: ~(star((10, 10), 2) | star((20, 10), 2)),
	"footprint": lambda: footprint(),
	"pixels": lambda: ASTCircle(frame=Ast.Frame(2), center=(5, 5), radius=2),
})


@pytest.mark.parametrize("name", AST_REGIONS)
def test_ast_text_round_trip(name):
	region = AST_REGIONS[name]()
	text = region.toAstString()
	back = ASTRegion.fromAstString(text)
	assert type(back) is type(region)
	assert region.isIdenticalTo(back)
	# AST may read a polygon back with its vertices reversed and Negated flipped:
	# the same region, so neither the text nor the flag is compared; membership
	# is, after one pass and after two
	twice = ASTRegion.fromAstString(back.toAstString())
	assert region.isIdenticalTo(twice)
	if region.astObject.getregionframe().isaskyframe():
		rng = np.random.default_rng(4)
		lon, lat = random_sky(rng, 300)
		centre, radius = region.astObject.getregiondisc()
		lon2, lat2 = near(rng, *np.degrees(centre), min(np.degrees(radius), 90) * 1.5, 500)
		for point in zip(np.concatenate([lon, lon2]), np.concatenate([lat, lat2])):
			assert back.containsPoint(point) == region.containsPoint(point), point
			assert twice.containsPoint(point) == region.containsPoint(point), point


def test_ast_text_of_a_moc():
	moc = ASTMoc.fromString("5/100-120 6/7")
	back = ASTMoc.fromAstString(moc.toAstString())
	assert back.toString() == moc.toString()


def test_ast_text_subclass_is_checked():
	text = star((10, 10), 2).toAstString()
	assert isinstance(ASTCircle.fromAstString(text), ASTCircle)
	with pytest.raises(TypeError, match="ASTBox"):
		ASTBox.fromAstString(text)
	with pytest.raises(TypeError, match="expects a string"):
		ASTRegion.fromAstString(None)


@pytest.mark.parametrize("make", [
	lambda text: "",
	lambda text: "not a region",
	lambda text: text[:len(text) // 2],
	lambda text: text + "\n" + text,
	lambda text: text + "\njunk",
	lambda text: str(Ast.SkyFrame()),
], ids=["empty", "words", "cut short", "two objects", "junk after", "a frame"])
def test_ast_text_that_is_not_one_region_raises(make):
	text = make(star((10, 10), 2).toAstString())
	with pytest.raises(ValueError):
		ASTRegion.fromAstString(text)
