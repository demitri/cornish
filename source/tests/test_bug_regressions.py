'''
Regression tests for bugs found and fixed in the 2026-07-09 review.
Each test names the bug it guards against.
'''

import io
import contextlib

import fitsio
import numpy as np
import pytest
import astropy.units as u
import starlink.Ast as Ast
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from cornish import (ASTCircle, ASTPolygon, ASTICRSFrame, ASTCompoundRegion, ASTFrameSet,
                     ASTSkyFrame, ASTFITSChannel)
from cornish.mapping import ASTMapping
from cornish.exc import CoordinateSystemsCouldNotBeMapped


def test_circle_from_ast_object():
	'''B1: ASTCircle(ast_object=...) raised unconditionally due to inverted validation.'''
	c1 = ASTCircle(center=[30, 45], radius=2.0)
	c2 = ASTCircle(ast_object=c1.astObject)
	assert c2.radius.to(u.deg).value == pytest.approx(2.0)


def test_compound_region_component_regions():
	'''B2: componentRegions() called the list it was returning.'''
	c1 = ASTCircle(center=[30, 45], radius=2.0)
	c2 = ASTCircle(center=[32, 44], radius=1.0)
	compound = ASTCompoundRegion(regions=[c1, c2], operation=Ast.AND)
	# componentRegions() is the deprecated delegate for the 'components' property
	# (SPEC-03A L3); B2's regression is pinned through both
	with pytest.warns(DeprecationWarning):
		components = compound.componentRegions()
	assert len(components) == 2
	assert all(isinstance(c, ASTCircle) for c in components)
	assert len(compound.components) == 2
	assert all(isinstance(c, ASTCircle) for c in compound.components)


def test_compound_region_does_not_consume_callers_list():
	'''B3: the constructor pop()ed the regions out of the caller's list.'''
	c1 = ASTCircle(center=[30, 45], radius=2.0)
	c2 = ASTCircle(center=[32, 44], radius=1.0)
	regions = [c1, c2]
	ASTCompoundRegion(regions=regions, operation=Ast.OR)
	assert len(regions) == 2


def test_polygon_area_does_not_print():
	'''B5: ASTPolygon.area printed debug output for every vertex.'''
	polygon = ASTPolygon(frame=ASTICRSFrame(), points="((0,0), (90,0), (90,90))")
	buffer = io.StringIO()
	with contextlib.redirect_stdout(buffer):
		area = polygon.area
	assert buffer.getvalue() == ""
	# these vertices, in this order, bound the outside of the octant
	assert area.to(u.sr).value == pytest.approx(7 * np.pi / 2)


def test_frameset_from_raw_ast_frames():
	'''B7: fromFrames() referenced the nonexistent starlink.Ast.AstFrame.'''
	frame_set = ASTFrameSet.fromFrames(Ast.SkyFrame("System=ICRS"), Ast.SkyFrame("System=Galactic"))
	assert frame_set is not None


def test_frameset_invalid_ast_object_raises():
	'''frame_set.py built exceptions for invalid input without raising them.'''
	with pytest.raises(Exception):
		ASTFrameSet(ast_object="not a frame set")


def test_inverse_mapping():
	'''B10: inverseMapping() wrapped the None returned by pyast's in-place invert().'''
	zoom = ASTMapping(ast_object=Ast.ZoomMap(2, 2.0))
	inverse = zoom.inverseMapping()
	assert inverse.astObject is not None
	out = inverse.astObject.tran([[2.0], [4.0]], True)
	assert out[0][0] == pytest.approx(1.0)
	assert out[1][0] == pytest.approx(2.0)


def test_exception_name_spelling():
	'''B14: NoWCSFoumd typo; new name with compatibility alias.'''
	from cornish.exc import NoWCSFound, NoWCSFoumd
	assert NoWCSFoumd is NoWCSFound


def test_skyplot_constructs_on_current_ast():
	'''B16: SkyPlot passed an options string AST 9.x rejects; the entire plotting module failed.'''
	matplotlib = pytest.importorskip("matplotlib")
	matplotlib.use("Agg")
	from cornish.plot.matplotlib import SkyPlot
	circle = ASTCircle(center=[30, 45], radius=2.0 * u.deg)
	plot = SkyPlot(extent=circle, figsize=(4, 4))
	plot.addRegionOutline(circle)


def test_skyframe_from_fits_header():
	'''B12: ASTSkyFrame.fromFITSHeader referenced undefined names (ASTFrameSet, exc).'''
	from cornish import ASTSkyFrame
	header = {"NAXIS": 2, "NAXIS1": 100, "NAXIS2": 100,
	          "CRPIX1": 50.5, "CRPIX2": 50.5, "CRVAL1": 30.0, "CRVAL2": 45.0,
	          "CDELT1": -0.001, "CDELT2": 0.001,
	          "CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN"}
	frame = ASTSkyFrame.fromFITSHeader(header)
	assert frame.isSkyFrame


def test_skyframe_from_headerless_dict_raises_nowcsfound():
	'''fromFITSHeader promises NoWCSFound; a WCS-less header must not leak FrameNotFoundException.'''
	from cornish import ASTSkyFrame
	from cornish.exc import NoWCSFound
	with pytest.raises(NoWCSFound):
		ASTSkyFrame.fromFITSHeader({"NAXIS": 0})


def test_removeCurrentFrame_removes_the_current_frame():
	''' was: TypeError on every call (pyast takes no keyword arguments) '''
	frames = ASTFrameSet.fromFrames(ASTICRSFrame(), ASTSkyFrame(system="GALACTIC"))
	before = int(frames.astObject.get("Nframe"))
	frames.removeCurrentFrame()
	assert int(frames.astObject.get("Nframe")) == before - 1


def test_cardForKeyword_returns_the_card_in_any_order():
	''' was: TypeError on every call '''
	channel = ASTFITSChannel(header={"NAXIS": 2, "CRVAL1": 3.5})
	assert channel.cardForKeyword("CRVAL1").split() == ["CRVAL1", "=", "3.5"]
	assert channel.cardForKeyword("NAXIS").split() == ["NAXIS", "=", "2"]
	with pytest.raises(KeyError):
		channel.cardForKeyword("ABSENT")


def test_fitsio_header_built_in_memory_is_read():
	''' was: KeyError 'card_string' '''
	header = fitsio.FITSHDR([{"name": "NAXIS", "value": 2}, {"name": "CTYPE1", "value": "RA---TAN"},
	                         {"name": "HISTORY", "value": "h" * 100}, {"name": "", "value": "b" * 100}])
	channel = ASTFITSChannel(header=header)
	assert channel.valueForKeyword("CTYPE1") == "RA---TAN"


def test_fromPointsOnSkyFrame_triangle_has_usable_bounds():
	''' was: a negated polygon with doubled vertices, so no bounding circle or interior mesh '''
	points = np.array([[30.0, 45.0], [32.0, 45.0], [31.0, 46.5]])
	polygon = ASTPolygon.fromPointsOnSkyFrame(frame=ASTICRSFrame(), points=points)
	assert not polygon.isNegated
	assert len(polygon.points) == 3
	assert polygon.containsPoint([31.0, 45.5]) and not polygon.containsPoint([31.0, 44.0])
	lower, upper = polygon.bounds
	assert np.all(lower < points.min(axis=0)) and np.all(upper > points.max(axis=0))
	assert np.all(upper - lower < [2.2, 1.7])
	assert polygon.boundingCircle().radius < 1.3 * u.deg


@pytest.mark.parametrize("points", [
	# was: the complement of the hull, and (expanding about the disc centre) two points left out
	pytest.param([[9.997567, 35.151299], [10.498138, 35.098225],
	              [9.828277, 34.759919], [9.727507, 34.898746]], id="disc centre outside hull"),
	# was: a point beyond the edge of the projection grid was silently dropped
	pytest.param([[10.3898, 33.7892], [13.4638, 33.5238],
	              [9.3501, 31.8323], [8.7313, 32.5264]], id="wide field"),
])
def test_fromPointsOnSkyFrame_holds_every_point(points):
	polygon = ASTPolygon.fromPointsOnSkyFrame(frame=ASTICRSFrame(), points=np.array(points))
	assert not polygon.isNegated
	assert all(polygon.containsPoint(point) for point in points)
	assert not polygon.containsPoint([190.0, -35.0])


@pytest.mark.parametrize("points", [
	pytest.param([[30, 0], [31, 0], [32, 0]], id="collinear"),
	# on the great circle leaving (30, 45) at position angle 37 degrees
	pytest.param([[30.0, 45.0], [30.342348270, 45.318944721], [31.126894015, 46.032753012], [31.751190226, 46.584143672]], id="oblique collinear"),
	pytest.param([[30, 45], [31, 45], [31, 45]], id="two distinct"),
	pytest.param([[30, 45], [30, 45], [30, 45]], id="one position"),
	pytest.param([[30, 45], [30.0000001, 45], [30, 45.0000001]], id="closer than the grid"),
])
def test_fromPointsOnSkyFrame_without_an_area_raises(points):
	''' was: a two-vertex "polygon" holding most of the sky, or ZeroDivisionError '''
	with pytest.raises(ValueError):
		ASTPolygon.fromPointsOnSkyFrame(frame=ASTICRSFrame(), points=np.array(points, float))


@pytest.mark.parametrize("dtype, value", [(">f4", float("nan")), ("<f8", -1.0), (">i2", -1), ("<u8", 7)])
@pytest.mark.parametrize("mask_inside", [True, False])
def test_maskOnto_sets_the_pixels_astropy_places_inside(dtype, value, mask_inside):
	'''maskOnto raised TypeError on every call (five arguments to pyast's Region.mask, which takes six).'''
	header = fits.Header()
	for keyword, card in dict(NAXIS=2, NAXIS1=120, NAXIS2=80, CTYPE1="RA---TAN", CTYPE2="DEC--TAN",
	                          CRVAL1=150.0, CRVAL2=2.2, CRPIX1=33.0, CRPIX2=51.0, RADESYS="ICRS",
	                          CD1_1=-0.00094, CD1_2=0.00034, CD2_1=0.00034, CD2_2=0.00094).items():
		header[keyword] = card
	# by astropy: the pixels whose centres are within the radius
	y, x = np.mgrid[0:80, 0:120]
	inside = WCS(header).pixel_to_world(x, y).separation(SkyCoord(150.01 * u.deg, 2.19 * u.deg)).deg < 0.025
	assert 1000 < inside.sum() < inside.size
	chosen = inside if mask_inside else ~inside
	changed = (lambda data: np.isnan(data)) if isinstance(value, float) and np.isnan(value) else (lambda data: data == value)

	circle = ASTCircle(frame=ASTICRSFrame(), center=[150.01, 2.19], radius=0.025 * u.deg)
	to_pixels = ASTFrameSet.fromFITSHeader(header).mapping.inverseMapping()
	image = np.full((80, 120), 3, dtype=dtype)
	assert circle.maskOnto(image, mapping=to_pixels, mask_inside=mask_inside, mask_value=value) == chosen.sum()
	assert (changed(image) == chosen).all() and (image[~chosen] == 3).all()

	# a part of the image whose first pixel is (21, 11)
	part = np.full((70, 100), 3, dtype=dtype)
	circle.maskOnto(part, mapping=to_pixels, fits_coordinates=False, lower_bounds=[21, 11],
	                mask_inside=mask_inside, mask_value=value)
	assert (changed(part) == chosen[10:, 20:]).all()

	# refused where it is certain: a frame set that runs from pixels to the sky,
	# and a mapping that does not start from the region's coordinates
	with pytest.raises(ValueError, match="pixels to the sky"):
		circle.maskOnto(image, mapping=ASTFrameSet.fromFITSHeader(header), mask_value=value)
	with pytest.raises(ValueError, match="coordinates"):
		circle.maskOnto(np.zeros((80, 120, 4)), mapping=ASTMapping(ast_object=Ast.UnitMap(3)), mask_value=0.0)


def test_addToBaseFrame_joins_the_frame_by_the_conversion_astropy_gives():
	'''addToBaseFrame raised TypeError on every call (no mapping was given to pyast's addframe).'''
	positions = SkyCoord([30.0, 150.0, 266.4, 10.0] * u.deg, [45.0, 2.2, -29.0, -80.0] * u.deg, frame="icrs")
	frame_set = ASTFrameSet(base_frame=ASTICRSFrame())
	frame_set.addToBaseFrame(ASTSkyFrame(system="GALACTIC"))
	assert frame_set.currentFrame.system == "GALACTIC" and frame_set.baseFrame.system == "ICRS"
	galactic = frame_set.convertPoints(np.array([positions.ra.deg, positions.dec.deg]).T)
	# AST and astropy differ by about a milliarcsecond between the systems
	separation = SkyCoord(galactic[:, 0] * u.deg, galactic[:, 1] * u.deg, frame="galactic").separation(positions.galactic)
	assert separation.max() < 10 * u.mas

	with pytest.raises(CoordinateSystemsCouldNotBeMapped):
		ASTFrameSet(base_frame=ASTICRSFrame()).addToBaseFrame(Ast.Frame(2))
	with pytest.raises(TypeError):
		ASTFrameSet(base_frame=ASTICRSFrame()).addToBaseFrame("GALACTIC")


def test_mapRegionMesh_gives_the_region_in_the_other_system():
	'''mapRegionMesh raised AttributeError on every call (pyast has no mapregionmesh; astMapRegion is mapregion).'''
	polygon = ASTPolygon(frame=ASTICRSFrame(), points=[[31.0, 46.5], [32.0, 45.0], [30.0, 45.0]])
	galactic = ASTSkyFrame(system="GALACTIC")
	conversion = ASTFrameSet(ast_object=polygon.frame().astObject.convert(galactic.astObject, ""))
	mapped = polygon.mapRegionMesh(mapping=conversion.mapping, frame=galactic)
	assert mapped.frame().system == "GALACTIC"
	# positions inside and outside the triangle, carried to galactic by astropy
	for (ra, dec), inside in [((31.0, 45.6), True), ((31.0, 46.4), True), ((30.2, 45.1), True), ((31.8, 45.1), True),
	                          ((31.0, 44.9), False), ((30.2, 46.0), False), ((32.0, 46.0), False), ((211.0, -45.6), False)]:
		there = SkyCoord(ra * u.deg, dec * u.deg, frame="icrs").galactic
		assert mapped.containsPoint([there.l.deg, there.b.deg]) is inside
