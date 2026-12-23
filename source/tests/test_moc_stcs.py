'''
Tests for ASTMoc and STC-S serialization (reference implementation of SPEC-01/SPEC-02 subsets).
'''

import io
import json

import numpy as np
import pytest
import astropy.units as u
import starlink.Ast as Ast
from astropy.coordinates import ICRS, SkyCoord
from astropy.io import fits
from astropy.wcs import WCS, DistortionLookupTable
from astropy.wcs.utils import proj_plane_pixel_area

from cornish import ASTCircle, ASTFrameSet, ASTICRSFrame, ASTMoc, ASTPolygon, ASTRegion, ASTCompoundRegion
from cornish.exc import IncorrectMOC, NoWCSFound, NotASkyRegion


@pytest.fixture
def circle():
	return ASTCircle(center=[30.0, 45.0], radius=2.0 * u.deg)


def test_moc_from_region_area(circle):
	moc = ASTMoc.fromRegion(circle, max_order=10)
	analytic = 2 * np.pi * (1 - np.cos(np.deg2rad(2.0))) * (180 / np.pi) ** 2
	assert moc.area.to(u.deg * u.deg).value == pytest.approx(analytic, rel=2e-3)
	# SPEC-01's verified order-10 numbers
	assert moc.area.to_value(u.deg**2) == pytest.approx(12.5763, abs=5e-5)
	assert moc.resolution.to_value(u.arcsec) == pytest.approx(206.13, abs=5e-3)


def test_moc_containment(circle):
	moc = circle.toMoc(max_order=12)
	assert moc.pointInRegion([30.0, 45.0])
	assert not moc.pointInRegion([35.0, 45.0])


def test_moc_string_round_trip(circle):
	moc = circle.toMoc(max_order=8)
	serialized = moc.toString()
	restored = ASTMoc.fromString(serialized)
	assert restored.toString() == serialized
	assert restored.area.value == pytest.approx(moc.area.value)


def test_moc_json_form(circle):
	moc = circle.toMoc(max_order=8)
	json_string = moc.toString(json=True)
	assert json_string.startswith("{")


def test_moc_union_of_regions(circle):
	other = ASTCircle(center=[130.0, -20.0], radius=1.0 * u.deg)
	moc = ASTMoc.fromRegions([circle, other], max_order=10)
	assert moc.pointInRegion([30.0, 45.0])
	assert moc.pointInRegion([130.0, -20.0])
	area_circle = 2 * np.pi * (1 - np.cos(np.deg2rad(2.0))) * (180 / np.pi) ** 2
	area_other = 2 * np.pi * (1 - np.cos(np.deg2rad(1.0))) * (180 / np.pi) ** 2
	assert moc.area.to(u.deg * u.deg).value == pytest.approx(area_circle + area_other, rel=5e-3)


def test_moc_bounding_circle_of_compound_region(circle):
	'''The wish-list scenario: a finite bounding circle for a compound region, via MOC.'''
	other = ASTCircle(center=[32.0, 44.0], radius=1.0 * u.deg)
	compound = ASTCompoundRegion(regions=[circle, other], operation=Ast.OR)
	bounding = compound.toMoc(max_order=9).boundingCircle()
	assert np.isfinite(bounding.radius.value)
	assert bounding.radius < 5 * u.deg


def test_stcs_write_circle(circle):
	stcs = circle.toSTCS()
	assert stcs.startswith("Circle ICRS")
	assert "30" in stcs and "45" in stcs and "2" in stcs


def test_stcs_read_circle():
	region = ASTRegion.fromSTCS("Circle ICRS 30.0 45.0 2.0")
	assert isinstance(region, ASTCircle)
	assert region.radius.to(u.deg).value == pytest.approx(2.0)
	assert region.pointInRegion([30.0, 45.0])


def test_stcs_round_trip_polygon():
	polygon = ASTPolygon.fromFITSHeader({
		"NAXIS": 2, "NAXIS1": 512, "NAXIS2": 512,
		"CRPIX1": 256.5, "CRPIX2": 256.5, "CRVAL1": 30.0, "CRVAL2": 45.0,
		"CDELT1": -0.001, "CDELT2": 0.001,
		"CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN"})
	stcs = polygon.toSTCS()
	assert stcs.startswith("Polygon ICRS")
	restored = ASTRegion.fromSTCS(stcs)
	assert restored.isIdenticalTo(polygon)


def test_stcs_compound_region(circle):
	other = ASTCircle(center=[32.0, 44.0], radius=1.0 * u.deg)
	compound = ASTCompoundRegion(regions=[circle, other], operation=Ast.OR)
	stcs = compound.toSTCS()
	assert stcs.startswith("Union ICRS")
	restored = ASTRegion.fromSTCS(stcs)
	assert restored.pointInRegion([30.0, 45.0])
	assert restored.pointInRegion([32.0, 44.0])


def test_stcs_invalid_string_raises():
	with pytest.raises(ValueError):
		ASTRegion.fromSTCS("This is not a region")


def test_moc_to_polygon_not_implemented(circle):
	'''MOC boundary meshes are unordered; toPolygon must refuse rather than return bad geometry.'''
	with pytest.raises(NotImplementedError):
		circle.toMoc(max_order=8).toPolygon()


def test_moc_from_invalid_string_raises():
	with pytest.raises(ValueError):
		ASTMoc.fromString("this is not a MOC")


def test_moc_add_non_sky_region_raises():
	'''Adding a region in a non-sky frame to a MOC raises NotASkyRegion, not a raw AST error.'''
	from cornish.exc import NotASkyRegion
	from cornish.mapping import ASTFrame
	import starlink.Ast as Ast
	pixel_frame = Ast.Frame(2)
	pixel_circle = Ast.Circle(pixel_frame, 1, [50, 50], [10])
	with pytest.raises(NotASkyRegion):
		ASTMoc(max_order=8).add(pixel_circle)


def test_moc_from_string_none_raises_typeerror():
	with pytest.raises(TypeError):
		ASTMoc.fromString(None)


def test_stcs_from_none_raises_typeerror():
	with pytest.raises(TypeError):
		ASTRegion.fromSTCS(None)


def test_moc_max_order_must_be_integer():
	with pytest.raises(TypeError):
		ASTMoc(max_order=2.5)


def test_empty_moc_bounding_circle_raises():
	'''An empty MOC has no bounding circle; must raise rather than return NaN values.'''
	c1 = ASTCircle(center=[30.0, 45.0], radius=1.0 * u.deg)
	c2 = ASTCircle(center=[130.0, -40.0], radius=1.0 * u.deg)
	empty = ASTMoc(max_order=8)
	empty.add(c1)
	empty.add(c2, operation=Ast.AND)  # AND of disjoint regions -> empty coverage
	with pytest.raises(ValueError):
		empty.boundingCircle()


def test_box_stcs_documented_limitation():
	'''AST 9.3's STC-S reader cannot parse the PositionInterval form its writer emits for
	a Box; cornish surfaces this as ValueError (documented in toSTCS). If this test ever
	fails because the round-trip WORKS, AST fixed it upstream: update toSTCS's docstring.'''
	from cornish import ASTBox, ASTICRSFrame
	box = ASTBox.fromCorners(frame=ASTICRSFrame(), corners=([10, 10], [12, 12]))
	stcs = box.toSTCS()
	assert stcs.startswith("PositionInterval")
	with pytest.raises(ValueError):
		ASTRegion.fromSTCS(stcs)


def test_moc_max_order_rejects_bool():
	with pytest.raises(TypeError):
		ASTMoc(max_order=True)


def test_moc_uncertainty_property_accessible():
	'''Opus F1: ASTMoc skipped super().__init__, leaving inherited .uncertainty broken.'''
	assert ASTMoc(max_order=8).uncertainty is None
	assert ASTMoc().uncertainty is None


def test_moc_add_wrong_type_raises_typeerror():
	'''Opus F2: wrong type -> TypeError (policy: TypeError for types, ValueError for values).'''
	with pytest.raises(TypeError):
		ASTMoc(max_order=8).add(123)
	with pytest.raises(TypeError):
		ASTMoc(ast_object=123)


def test_empty_moc_max_order_is_none():
	assert ASTMoc().maxOrder is None
	assert ASTMoc(max_order=9).maxOrder == 9


# ----------------------------------------------------------------------
# SPEC-01 completion: FITS, cells, set operations, fromImageMask.
# The expected values come from mocpy and astropy-healpix, not from AST.
# ----------------------------------------------------------------------

def cell_set(cells, order):
	''' The order ``order`` pixel numbers covered by (order, npix) cells. '''
	covered = set()
	for cell_order, npix in cells:
		shift = 2 * (order - int(cell_order))
		covered.update(range(int(npix) << shift, (int(npix) + 1) << shift))
	return covered


def cone_moc(mocpy, ra, dec, radius, order):
	return mocpy.MOC.from_cone(ra * u.deg, dec * u.deg, radius=radius * u.deg, max_depth=order)


def assert_same_cells(moc, reference):
	assert moc.toString().split() and moc.area.value > 0
	assert np.array_equal(np.sort(moc.toFITS().data["UNIQ"].astype(np.int64)),
	                      np.sort(mocpy_uniq(reference)))


def mocpy_uniq(moc):
	cells = []
	for order, pixels in moc.serialize("json").items():
		cells += [4 ** (int(order) + 1) + p for p in pixels]
	return np.array(cells, dtype=np.int64)


@pytest.mark.parametrize("ra,dec,radius,order", [
	(0.0, 10.0, 3.0, 9),     # crosses RA 0
	(40.0, 90.0, 4.0, 9),    # holds the north pole
	(200.0, -90.0, 4.0, 9),  # holds the south pole
	(30.0, 45.0, 0.01, 18),  # 64-bit cell numbers
], ids=["ra0", "north", "south", "order18"])
def test_moc_file_from_mocpy_keeps_every_cell(tmp_path, ra, dec, radius, order):
	mocpy = pytest.importorskip("mocpy")
	reference = cone_moc(mocpy, ra, dec, radius, order)
	path = tmp_path / "reference.fits"
	reference.save(path, format="fits", v1_compatible=True) # NUNIQ; mocpy's default is RANGE

	moc = ASTMoc.fromFITS(path)
	assert moc.maxOrder == order
	assert_same_cells(moc, reference)
	assert cell_set(moc.cells(), order) == set(reference.flatten().tolist())
	assert moc.nCells == len(moc.cells())
	assert moc.area.to_value(u.deg**2) == pytest.approx(reference.sky_fraction * 41252.96125, rel=1e-6)

	# what cornish writes, mocpy and cornish read back cell for cell
	written = tmp_path / "written.fits"
	moc.writeTo(written)
	assert np.array_equal(np.sort(mocpy_uniq(mocpy.MOC.from_fits(written))), np.sort(mocpy_uniq(reference)))
	with fits.open(written) as hdu_list:
		assert np.array_equal(ASTMoc.fromFITS(hdu_list[1]).toFITS().data["UNIQ"], hdu_list[1].data["UNIQ"])
		assert hdu_list[1].header["TFORM1"] == ("1K" if order > 13 else "1J")


def test_moc_string_and_json_agree_with_mocpy():
	mocpy = pytest.importorskip("mocpy")
	reference = cone_moc(mocpy, 0.0, -30.0, 5.0, 8)
	for encoding in ("str", "json"):
		serialized = reference.serialize(encoding)
		if encoding == "json":
			serialized = json.dumps(serialized)
		moc = ASTMoc.fromString(serialized)
		assert_same_cells(moc, reference)
		back = moc.toString(json=encoding == "json")
		back = json.loads(back) if encoding == "json" else back
		parsed = mocpy.MOC.from_str(back) if encoding == "str" else mocpy.MOC.from_json(back)
		assert np.array_equal(np.sort(mocpy_uniq(parsed)), np.sort(mocpy_uniq(reference)))
		assert ASTMoc.fromString(moc.toString(json=encoding == "json")).toString() == moc.toString()


def moc_hdu(values, fmt="1J", **cards):
	hdu = fits.BinTableHDU.from_columns([fits.Column(name="UNIQ", format=fmt, array=np.array(values))])
	for key, value in dict({"ORDERING": "NUNIQ", "COORDSYS": "C", "MOCORDER": 8}, **cards).items():
		if value is not None:
			hdu.header[key] = value
	return hdu


@pytest.mark.parametrize("hdu", [
	moc_hdu([4 * 4**8], fmt="1K", ORDERING="RANGE"),                     # an odd number of rows
	moc_hdu([0, 4**21 + 1], fmt="1K", ORDERING="RANGE"),                 # finer than declared
	moc_hdu([4**21, 0], fmt="1K", ORDERING="RANGE"),                     # backwards
	moc_hdu([4 * 4**8], MOCORDER=29),                                    # AST holds at most 27
	moc_hdu([4 * 4**8], ORDERING=None),
	moc_hdu([4 * 4**8], COORDSYS="G"),
	moc_hdu([4 * 4**8], MOCDIM="TIME.SPACE"),
	moc_hdu([4 * 4**8], MOCORDER=None),
	moc_hdu([4 * 4**8], MOCORD_S=9),           # disagrees with MOCORDER
	moc_hdu([4 * 4**9]),                       # a cell finer than declared: AST would widen it
	moc_hdu([3]),                              # not a NUNIQ number
	moc_hdu([4 * 4**28], fmt="1K", MOCORDER=29),  # finer than AST holds
	moc_hdu([1.5e6], fmt="1D"),
], ids=["range-odd", "range-fine", "range-backwards", "order-29", "no-ordering", "galactic", "stmoc", "no-order", "two-orders",
        "too-fine", "bad-uniq", "order-28", "float"])
def test_moc_from_fits_refuses(hdu):
	with pytest.raises(ValueError):
		ASTMoc.fromFITS(hdu)


def test_moc_from_fits_wide_and_empty_columns():
	# an unsigned 32 bit column, with a cell number beyond the signed range
	high = 4 * 4**14 + 5
	unsigned = moc_hdu(np.array([high], dtype=np.uint32), MOCORDER=14)
	assert ASTMoc.fromFITS(unsigned).toFITS().data["UNIQ"].tolist() == [high]
	empty = ASTMoc.fromFITS(moc_hdu(np.array([], dtype=np.int32), MOCORDER=12))
	assert (empty.maxOrder, empty.nCells, empty.area.value) == (12, 0, 0)


@pytest.mark.parametrize("ra,dec,radius,order", [
	(0.0, 10.0, 3.0, 9), (40.0, 90.0, 4.0, 9), (30.0, 45.0, 0.001, 27),
], ids=["ra0", "north", "order27"])
def test_moc_range_file_from_mocpy_keeps_every_cell(tmp_path, ra, dec, radius, order):
	'''RANGE is what mocpy writes by default.'''
	mocpy = pytest.importorskip("mocpy")
	reference = cone_moc(mocpy, ra, dec, radius, order)
	path = tmp_path / "range.fits"
	reference.save(path, format="fits")
	assert fits.getheader(path, 1)["ORDERING"] == "RANGE"
	moc = ASTMoc.fromFITS(path)
	assert moc.maxOrder == order
	assert_same_cells(moc, reference)


def test_moc_set_operations_agree_with_mocpy():
	mocpy = pytest.importorskip("mocpy")
	a_ref = cone_moc(mocpy, 359.0, 2.0, 3.0, 8)
	b_ref = cone_moc(mocpy, 1.5, 2.5, 2.0, 11)   # finer than a, across RA 0
	a = ASTMoc.fromString(a_ref.serialize("str"))
	b = ASTMoc.fromString(b_ref.serialize("str"))
	before = (a.toString(), b.toString())

	for result, reference in ((a.union(b), a_ref.union(b_ref)),
	                          (a.intersection(b), a_ref.intersection(b_ref)),
	                          (a.subtract(b), a_ref.difference(b_ref)),
	                          (b.subtract(a), b_ref.difference(a_ref)),
	                          (a.union(~b), a_ref.union(b_ref.complement())),
	                          ((~a).intersection(b), a_ref.complement().intersection(b_ref))):
		assert result.maxOrder == 11
		assert_same_cells(result, reference)
	assert (a.toString(), b.toString()) == before
	# nothing intersected with something is nothing (AST alone returns the something)
	far = ASTMoc.fromString("11/100")
	empty = a.intersection(far)
	assert empty.nCells == 0
	for result in (a.intersection(far, b), empty.intersection(b), empty.subtract(b), ASTMoc().intersection(b)):
		assert (result.nCells, result.maxOrder) == (0, 11)
	with pytest.raises(ValueError):
		a.union()


def test_moc_intersection_and_subtraction_with_a_region_that_gets_no_cell():
	'''AST's AND of such a region leaves a MOC of one range as it was.'''
	one_cell = ASTMoc.fromString("6/2463")
	disjoint = ASTCircle(center=[200.0, -60.0], radius=5.0 * u.deg)
	speck = ASTCircle(center=[200.0, -60.0], radius=0.001 * u.deg)
	for other in (disjoint, speck):
		assert one_cell.intersection(other).nCells == 0
		assert one_cell.subtract(other).toString() == one_cell.toString()
		added = ASTMoc.fromString("6/2463")
		added.add(other, Ast.AND)
		assert added.nCells == 0


def test_negated_moc_describes_the_complement():
	'''AST's Negated flag alone would serialize the cells the MOC excludes.'''
	mocpy = pytest.importorskip("mocpy")
	reference = cone_moc(mocpy, 10.0, 20.0, 5.0, 7)
	moc = ASTMoc.fromString(reference.serialize("str"))
	complement = ~moc
	assert cell_set(complement.cells(), 7) == set(reference.complement().flatten().tolist())
	assert_same_cells(complement, reference.complement())
	assert complement.area.to_value(u.deg**2) == pytest.approx(41252.96125 - moc.area.to_value(u.deg**2))
	nothing = ASTMoc(max_order=3)
	assert (~nothing).area.to_value(u.deg**2) == pytest.approx(41252.96125)
	assert ASTMoc.fromRegions([~nothing], max_order=3).nCells == 12
	# the complement of an empty MOC with no order is of order 0: no region may be added
	everything = ~ASTMoc()
	with pytest.raises(ValueError):
		everything.add(ASTCircle(center=[10.0, 20.0], radius=1.0 * u.deg))
	assert everything.isNegated # a refused add changes nothing
	with pytest.raises(NotASkyRegion):
		(holed := ~moc).add(Ast.Circle(Ast.Frame(2), 1, [50, 50], [10]))
	assert holed.isNegated
	sampled = ~ASTMoc(max_order=10, min_order=9)
	sampled.add(ASTMoc(max_order=10))
	assert sampled.minOrder == 9


def centre_cells(order, lon, lat, radius, inside):
	''' The order ``order`` cells near (lon, lat) whose centres satisfy ``inside`` (unit vectors -> bool). '''
	astropy_healpix = pytest.importorskip("astropy_healpix")
	healpix = astropy_healpix.HEALPix(nside=2**order, order="nested")
	coarse = astropy_healpix.HEALPix(nside=2**max(order - 6, 0), order="nested")
	cells = coarse.cone_search_lonlat(lon * u.deg, lat * u.deg, radius * u.deg + 2 * coarse.pixel_resolution)
	children = (healpix.nside // coarse.nside)**2
	cells = (cells[:, None] * children + np.arange(children)).ravel()
	centre_lon, centre_lat = healpix.healpix_to_lonlat(cells)
	return set(cells[inside(unit_vectors(centre_lon.deg, centre_lat.deg))].tolist())


def unit_vectors(lon, lat):
	lon, lat = np.radians(lon), np.radians(lat)
	return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1)


POSITIONS = [(30.0, 45.0), (31.3, 44.2), (0.0, 0.0), (359.999, 33.0), (12.0, 90.0), (200.0, -90.0), (266.1, -28.9)]


@pytest.mark.parametrize("order", [3, 6, 8, 10, 14, 20])
def test_moc_of_a_circle_is_every_cell_whose_centre_is_inside(order):
	'''AST's own starting grid leaves small circles empty.'''
	cell = (41252.96125 / (12 * 4**order))**0.5 # degrees
	for size in (1, 5, 100):
		if size * cell > 60:
			continue
		for lon, lat in POSITIONS:
			circle = ASTCircle(center=[lon, lat], radius=size * cell * u.deg)
			expected = centre_cells(order, lon, lat, size * cell * 1.2,
			                        lambda v: v @ unit_vectors(lon, lat) >= np.cos(np.radians(size * cell)))
			assert cell_set(circle.toMoc(max_order=order).cells(), order) == expected, (size, lon, lat)
	# the same through add(), and with the order AST picks
	added = ASTMoc(max_order=order)
	added.add(ASTCircle(center=[31.3, 44.2], radius=cell * u.deg))
	assert added.nCells > 0 and added.minOrder == order - 1


@pytest.mark.parametrize("order", [6, 10, 20])
def test_moc_of_a_polygon_two_cells_wide_or_more_is_complete(order):
	cell = (41252.96125 / (12 * 4**order))**0.5
	random = np.random.default_rng(order)
	for lon, lat in POSITIONS:
		for length, width in ((60, 2), (40, 17)):
			middle = SkyCoord(lon * u.deg, lat * u.deg)
			turn = random.uniform(0, 2 * np.pi)
			x = np.array([-1, 1, 1, -1]) * length * cell / 2
			y = np.array([-1, -1, 1, 1]) * width * cell / 2
			corners = middle.directional_offset_by((np.arctan2(x, y) + turn) * u.rad, np.hypot(x, y) * u.deg)
			points = np.column_stack([corners.ra.deg, corners.dec.deg])
			polygon = ASTPolygon(frame=ASTICRSFrame(), points=points)
			if not polygon.pointInRegion([lon, lat]):
				polygon = ASTPolygon(frame=ASTICRSFrame(), points=points[::-1])
			vertices = unit_vectors(points[:, 0], points[:, 1])
			sides = np.cross(vertices, np.roll(vertices, -1, axis=0))

			def inside(v):
				s = v @ sides.T
				return (np.all(s >= 0, axis=1) | np.all(s <= 0, axis=1)) & (v @ unit_vectors(lon, lat) > 0)

			expected = centre_cells(order, lon, lat, length * cell * 0.7, inside)
			got = cell_set(polygon.toMoc(max_order=order).cells(), order)
			# a centre within rounding of an edge may fall either way
			assert len(got ^ expected) <= 1, (length, width, lon, lat, len(expected - got), len(got - expected))


def test_moc_resolution_and_min_order(circle):
	# order 9 cells are 412", order 10 are 206"
	assert circle.toMoc(resolution=5 * u.arcmin).maxOrder == 10
	assert ASTMoc.fromRegion(circle, resolution=412.4 * u.arcsec).maxOrder == 9
	assert circle.mocString(max_order=8) == circle.toMoc(max_order=8).toString()
	fine = ASTMoc.fromString("18/12345")
	assert fine.mocString() == fine.toMoc().toString() == fine.toString()
	assert fine.toMoc(max_order=17).toString() == "17/3086"
	assert ASTMoc(max_order=10, min_order=9).minOrder == 9
	for bad, error in ((dict(max_order=8, resolution=1 * u.deg), ValueError),
	                   (dict(resolution=1 * u.m), TypeError),
	                   (dict(resolution=1e-9 * u.arcsec), ValueError)):
		with pytest.raises(error):
			circle.toMoc(**bad)
	for bad in (dict(min_order=3), dict(max_order=8, min_order=8)):
		with pytest.raises(ValueError):
			ASTMoc(**bad)


def test_moc_refuses_a_region_too_small_to_choose_an_order_for():
	'''AST segfaults on this.'''
	speck = ASTCircle(center=[30.0, 45.0], radius=1.0 * u.arcsec)
	point = Ast.PointList(Ast.SkyFrame("System=ICRS"), [[0.5], [0.8]])
	for region in (speck, point):
		with pytest.raises(ValueError):
			ASTMoc().add(region)
	moc = ASTMoc(max_order=21)
	moc.add(speck)
	assert moc.pointInRegion([30.0, 45.0])


def test_moc_order_zero_refuses_a_region(circle):
	'''AST segfaults on this; ``max_order`` 0 is refused for the same reason.'''
	with pytest.raises(ValueError):
		ASTMoc(max_order=0)
	with pytest.raises(ValueError):
		ASTMoc.fromString("0/3").add(circle)


# -- fromImageMask -------------------------------------------------------

def image_header(nx=300, ny=200, ctype=("RA---TAN", "DEC--TAN"), crval=(30.0, 45.0),
                 scale=2e-3, angle=30.0, **extra):
	c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
	cards = dict(NAXIS=2, NAXIS1=nx, NAXIS2=ny, CTYPE1=ctype[0], CTYPE2=ctype[1],
	             CRPIX1=nx / 2, CRPIX2=ny / 2, CRVAL1=crval[0], CRVAL2=crval[1],
	             CD1_1=-scale * c, CD1_2=scale * s, CD2_1=scale * s, CD2_2=scale * c)
	cards.update(extra)
	return fits.Header(list(cards.items()))


def patchy_mask(nx=300, ny=200):
	''' A disc, two islands and a hole, the small ones a few pixels across. '''
	y, x = np.mgrid[0:ny, 0:nx]
	mask = (x - 0.3 * nx)**2 + (y - 0.5 * ny)**2 < (0.2 * ny)**2
	mask[int(0.1 * ny):int(0.1 * ny) + 3, int(0.8 * nx):int(0.8 * nx) + 3] = True
	mask[ny - 5:ny - 2, 4:7] = True
	mask[ny // 2:ny // 2 + 3, int(0.3 * nx):int(0.3 * nx) + 3] = False
	return mask


def true_cells(wcs, mask, order):
	''' The cells whose centre falls on a True pixel, by astropy-healpix and astropy.wcs. '''
	astropy_healpix = pytest.importorskip("astropy_healpix")
	healpix = astropy_healpix.HEALPix(nside=2**order, order="nested", frame=ICRS())
	ny, nx = mask.shape
	middle = wcs.pixel_to_world((nx - 1) / 2, (ny - 1) / 2)
	edge_x = np.r_[np.linspace(0, nx - 1, 20), np.linspace(0, nx - 1, 20), np.zeros(20), np.full(20, nx - 1)]
	edge_y = np.r_[np.zeros(20), np.full(20, ny - 1), np.linspace(0, ny - 1, 20), np.linspace(0, ny - 1, 20)]
	radius = middle.separation(wcs.pixel_to_world(edge_x, edge_y)).max() * 1.05
	# (searched on a coarse grid and split: a direct cone search is very slow)
	coarse_order = max(order - 7, 0)
	coarse = astropy_healpix.HEALPix(nside=2**coarse_order, order="nested", frame=ICRS())
	cells = coarse.cone_search_skycoord(middle, radius=radius + 2 * coarse.pixel_resolution)
	children = 4**(order - coarse_order)
	cells = (cells[:, None] * children + np.arange(children)).ravel()
	x, y = wcs.world_to_pixel(healpix.healpix_to_skycoord(cells))
	i, j = np.rint(x).astype(int), np.rint(y).astype(int)
	inside = (i >= 0) & (i < nx) & (j >= 0) & (j < ny)
	return set(cells[inside][mask[j[inside], i[inside]]].tolist())


def degraded(cells, from_order, to_order):
	return {cell >> 2 * (from_order - to_order) for cell in cells}


def assert_coverage(moc, expected, order):
	got = cell_set(moc.cells(), order)
	# a centre within rounding of a pixel edge may fall either way
	assert len(got ^ expected) <= max(2, len(expected) // 5000), (len(got - expected), len(expected - got))


SIP = dict(A_ORDER=2, B_ORDER=2, A_2_0=2e-4, A_0_2=1e-4, B_1_1=-1.5e-4)


@pytest.mark.parametrize("header", [
	image_header(),
	image_header(crval=(0.01, 2.0), angle=70.0),
	image_header(crval=(10.0, 89.9)),
	image_header(ctype=("RA---TAN-SIP", "DEC--TAN-SIP"), **SIP),
	image_header(ctype=("RA---TPV", "DEC--TPV"), PV1_1=1.0, PV2_1=1.0, PV1_4=0.02, PV2_6=-0.02),
	image_header(ctype=("GLON-CAR", "GLAT-CAR"), crval=(120.0, 0.0)),
	image_header(ctype=("DEC--TAN", "RA---TAN"), crval=(-20.0, 150.0)),
], ids=["rotated", "ra0", "pole", "sip", "tpv", "galactic", "dec-first"])
def test_moc_from_image_mask(header):
	mask = patchy_mask()
	wcs = WCS(header)
	moc = ASTMoc.fromImageMask(mask, header)
	order = moc.maxOrder
	# the default order: cells no larger than half a pixel (3.6" x 2)
	pixel = proj_plane_pixel_area(wcs)**0.5 * 3600
	assert moc.resolution.to_value(u.arcsec) <= pixel / 2 * 1.01
	expected = true_cells(wcs, mask, order)
	assert_coverage(moc, expected, order)
	for i, j, covered in ((90, 100, False), (90, 130, True), (241, 21, True), (5, 196, True)):
		assert moc.pointInRegion(wcs.pixel_to_world(i + 0.5 * (i == 90 and j == 100), j)) is covered


@pytest.mark.parametrize("nx,ny,scale,ra,dec,angle", [
	(300, 200, 2e-3, 150.0, 20.0, 0.0),
	(300, 200, 2e-3, 0.0, 20.0, 30.0),
	# here AST gives the outside for both windings of the polygon
	(217, 855, 0.004891263504899612, 133.92273232513236, -34.65494227117523, 270.62762227485496),
], ids=["plain", "ra0-rotated", "both-windings-outside"])
def test_footprint_and_hull_of_a_latitude_first_header(nx, ny, scale, ra, dec, angle):
	'''AST's mapped footprint of a DEC/RA header is the sky outside the image.'''
	header = image_header(nx=nx, ny=ny, scale=scale, ctype=("DEC--TAN", "RA---TAN"), crval=(dec, ra), angle=angle)
	wcs = WCS(header)
	inside = wcs.pixel_to_world([0.1 * nx, 0.5 * nx, 0.9 * nx], [0.1 * ny, 0.5 * ny, 0.9 * ny])
	outside = wcs.pixel_to_world(2 * nx, ny / 2)
	corners = wcs.pixel_to_world([0, nx - 1, nx - 1, 0], [0, 0, ny - 1, ny - 1])
	footprint = ASTRegion.fromFITSHeader(header)
	hull = ASTPolygon.fromPointsOnSkyFrame(frame=footprint.frame(), points=corners)
	for region in (footprint, hull):
		assert all(region.pointInRegion(point) for point in inside) and not region.pointInRegion(outside)
		assert region.toMoc(max_order=12).area.to_value(u.deg**2) < 1.5 * nx * ny * scale**2 # the hull is expanded
	# one pixel wide: the tested centre must not sit on the edge, a member of both sides
	strip = header.copy()
	strip["NAXIS1"], strip["CRPIX1"] = 1, 0.5
	assert not ASTRegion.fromFITSHeader(strip).pointInRegion(outside)


def test_moc_from_image_mask_order_wcs_forms_and_values():
	header = image_header()
	mask = patchy_mask()
	wcs = WCS(header)
	# 14 is coarser than these pixels are sampled at (16)
	at_pixel_scale = true_cells(wcs, mask, 16)
	expected = degraded(at_pixel_scale, 16, 14)
	as_nan = np.where(mask, np.nan, 1.0)
	cards = [card.image for card in header.cards]
	long_string = header.copy() # calibrated HST headers carry CONTINUE cards
	long_string["S_REGION"] = "POLYGON ICRS " + "5.5542762595277635 " * 12
	for moc in (ASTMoc.fromImageMask(mask, wcs, max_order=14),
	            ASTMoc.fromImageMask(mask, long_string, max_order=14),
	            ASTMoc.fromImageMask(mask, dict(header), max_order=14),
	            ASTMoc.fromImageMask(mask, "".join(cards), max_order=14),
	            ASTMoc.fromImageMask(mask, ASTFrameSet.fromFITSHeader(header), max_order=14),
	            ASTMoc.fromImageMask(np.where(mask, 7, 2), header, value=7, max_order=14),
	            ASTMoc.fromImageMask(as_nan, header, value=np.nan, max_order=14)):
		assert moc.maxOrder == 14
		assert_coverage(moc, expected, 14)
	assert ASTMoc.fromImageMask(np.zeros((200, 300), bool), header).nCells == 0
	# latitude first, as an astropy WCS
	swapped = image_header(ctype=("DEC--TAN", "RA---TAN"), crval=(-20.0, 150.0))
	assert_coverage(ASTMoc.fromImageMask(mask, WCS(swapped)), true_cells(WCS(swapped), mask, 16), 16)

	# coarser than the pixels: every cell that holds a covered one, so the small
	# islands and a lone pixel stay
	assert ASTMoc.fromImageMask(mask, header).maxOrder == 16
	for order in (15, 13, 10):
		moc = ASTMoc.fromImageMask(mask, header, max_order=order)
		assert moc.maxOrder == order
		assert cell_set(moc.cells(), order) == degraded(at_pixel_scale, 16, order)
	lone = np.zeros((200, 300), bool)
	lone[10, 10] = True
	assert ASTMoc.fromImageMask(lone, header, max_order=5).pointInRegion(wcs.pixel_to_world(10, 10))


def test_moc_from_image_mask_blocks_join():
	'''A mask wider than a block, filled: no seam, nothing outside.'''
	header = image_header(nx=700, ny=600, scale=5e-4)
	mask = np.ones((600, 700), bool)
	moc = ASTMoc.fromImageMask(mask, header)
	assert_coverage(moc, true_cells(WCS(header), mask, moc.maxOrder), moc.maxOrder)


def test_moc_from_image_mask_keeps_pixels_smaller_than_the_central_one():
	'''Near the pole of a cylindrical projection pixels are slivers.'''
	header = fits.Header(list(dict(NAXIS=2, NAXIS1=720, NAXIS2=360, CTYPE1="RA---CAR", CTYPE2="DEC--CAR",
	                               CRPIX1=360.5, CRPIX2=180.5, CRVAL1=0.0, CRVAL2=0.0,
	                               CDELT1=-0.5, CDELT2=0.5).items()))
	mask = np.zeros((360, 720), bool)
	mask[180, 360] = mask[357, 100] = True
	with pytest.raises(ValueError, match="max_order"):
		ASTMoc.fromImageMask(mask, header)
	moc = ASTMoc.fromImageMask(mask, header, max_order=13)
	assert moc.pointInRegion(WCS(header).pixel_to_world(100, 357))


def test_moc_from_image_mask_all_sky():
	header = fits.Header(list(dict(NAXIS=2, NAXIS1=720, NAXIS2=360, CTYPE1="RA---AIT", CTYPE2="DEC--AIT",
	                               CRPIX1=360.5, CRPIX2=180.5, CRVAL1=0.0, CRVAL2=0.0,
	                               CDELT1=-0.5, CDELT2=0.5).items()))
	moc = ASTMoc.fromImageMask(np.ones((360, 720), bool), header, max_order=6)
	assert moc.area.to_value(u.deg**2) == pytest.approx(41252.96125, rel=1e-3)


def test_moc_from_image_mask_refuses():
	header = image_header()
	mask = patchy_mask()
	lookup = WCS(header)
	lookup.cpdis1 = DistortionLookupTable(np.zeros((2, 2), np.float32), (1, 1), (1, 1), (1, 1))
	for bad_mask, wcs, kwargs, error in (
			(mask.T, header, {}, ValueError),                    # not the header's shape
			(mask * np.uint8(255), header, {}, ValueError),      # 0/255 with the default value
			(mask * np.uint8(255), header, dict(value=np.True_), ValueError),
			(mask, image_header(ctype=("TLON-TAN", "TLAT-TAN")), {}, NoWCSFound),
			(mask, image_header(ctype=("RA---SIN", "DEC--SIN"), CRPIX1=1e5), {}, ValueError), # centre off the sky
			(mask, WCS(header), dict(max_order=28), ValueError),
			(mask, lookup, {}, ValueError),
			(mask, image_header(CPDIS1="Lookup"), {}, ValueError),
			(mask, image_header(**SIP), {}, ValueError),         # SIP without the CTYPE suffix
			(mask, image_header(ctype=("X", "Y")), {}, NoWCSFound),
			(mask[None], header, {}, ValueError),
			(np.ma.masked_array(mask), header, {}, TypeError),
			(mask, 12, {}, TypeError)):
		with pytest.raises(error):
			ASTMoc.fromImageMask(bad_mask, wcs, **kwargs)


# longitude 30 to 90, latitude 14 to 54: AST's own map of it is most of the sky
BOX_AREA = 60 * np.rad2deg(np.sin(np.deg2rad(54)) - np.sin(np.deg2rad(14)))


def meridian_box(east=90.0):
	return Ast.Box(Ast.SkyFrame("System=ICRS"), 1, np.deg2rad([30.0, 14.0]), np.deg2rad([east, 54.0]))


def car_header():
	''' An image of longitude 74 to 90, latitude 14 to 54. '''
	# test-gate: allow TG9 — an input image, not an expected value: narrow enough that great circle sides follow it
	return fits.Header([("NAXIS", 2), ("NAXIS1", 16), ("NAXIS2", 40), ("CTYPE1", "RA---CAR"), ("CTYPE2", "DEC--CAR"),
	                    ("CRVAL1", 82.0), ("CRVAL2", 0.0), ("CRPIX1", 8.5), ("CRPIX2", -13.5),
	                    ("CDELT1", -1.0), ("CDELT2", 1.0)])


@pytest.mark.parametrize("make, area", [
	(lambda: ASTRegion.fromAstObject(meridian_box()), BOX_AREA),
	(lambda: ASTRegion.fromSTCS("Polygon ICRS 30 14 30 54 90 54 90 14"), None),
	(lambda: ASTRegion.fromFITSHeader(car_header()), None),
	(lambda: ASTRegion.fromAstObject(meridian_box()) | ASTCircle(center=[200.0, -30.0], radius=5 * u.deg),
	 BOX_AREA + 2 * np.pi * (1 - np.cos(np.deg2rad(5))) * (180 / np.pi)**2),
	(lambda: Ast.Prism(meridian_box(), Ast.Interval(Ast.SpecFrame(), [1.0], [2.0])), BOX_AREA),
], ids=["box", "stcs-polygon", "fits-header", "compound", "with-a-spectral-axis"])
def test_moc_of_a_side_on_a_meridian(make, area):
	''' AST returns some 37000 deg^2 or more for each of these; the region is left as it was. '''
	region = make()
	if area is None:
		area = region.area.to_value(u.deg**2) # the polygon's own, from its vertices
	ast_region = getattr(region, "astObject", region)
	before = str(ast_region)
	moc = ASTMoc(max_order=9)
	moc.add(region)
	assert moc.area.to_value(u.deg**2) == pytest.approx(area, rel=5e-3)
	assert str(ast_region) == before


def test_moc_that_cannot_be_made_is_refused():
	''' A side 0.001 degrees past a meridian, and a hole too small to hold a cell centre. '''
	tiny_hole = ~ASTCircle(center=[30.1, 20.3], radius=2 * u.arcmin)
	# positions alone have no width, so the copy moved inward is empty
	dots = Ast.PointList(Ast.SkyFrame("System=ICRS"), [[0.5, 1.0, 2.0], [0.1, 0.2, 0.3]])
	for region in (ASTRegion.fromAstObject(meridian_box(east=90.001)), tiny_hole, dots):
		moc = ASTMoc(max_order=9)
		moc.add(ASTCircle(center=[200.0, -30.0], radius=5 * u.deg))
		before = moc.toString()
		makers = [lambda: moc.add(region)]
		if region is not dots: # a raw pyast region, which cornish does not wrap
			makers += [lambda: region.toMoc(max_order=9), lambda: region.mocString(max_order=9)]
		for make in makers:
			with pytest.raises(IncorrectMOC, match="astAddRegion"):
				make()
		assert moc.toString() == before


@pytest.mark.parametrize("make, order, largest", [
	# a strip narrower than a cell, whose map may miss much of it
	(lambda: Ast.Box(Ast.SkyFrame("System=ICRS"), 1, np.deg2rad([31.0, -0.005]), np.deg2rad([89.0, 0.005])), 8, 30),
	# sides that cross: the polygon's signed area is near zero
	(lambda: ASTRegion.fromSTCS("Polygon ICRS 10 0 40 30 40 0 10 30").astObject, 9, 500),
], ids=["thin", "sides-cross"])
def test_moc_of_an_unusual_region_is_not_refused(make, order, largest):
	moc = ASTMoc.fromRegion(ASTRegion.fromAstObject(make()), max_order=order)
	assert 0 < moc.area.to_value(u.deg**2) < largest
