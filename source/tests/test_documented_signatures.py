'''
SPEC-11 tier 1: every documented signature constructs, and every public
property/method that takes no arguments can be called on the result.

``CASES`` holds one entry per documented way of building each class;
``RAISES`` names the calls that are meant to raise. A new public class or
factory without a case fails the completeness tests below. A new *signature*
written into an existing docstring is not detected: add its case with it.
'''

import importlib
import inspect
import pkgutil
import warnings
from enum import Enum

import matplotlib
matplotlib.use("Agg")

import astropy.io.fits
import astropy.units as u
import fitsio
import numpy as np
import pytest
import starlink.Ast as Ast
from astropy.coordinates import SkyCoord

import cornish
from cornish import (ASTBox, ASTChannel, ASTCircle, ASTCompoundFrame, ASTCompoundRegion,
                     ASTFITSChannel, ASTFrame, ASTFrameSet, ASTICRSFrame, ASTMoc,
                     ASTPolygon, ASTRegion, ASTSkyFrame, RegionOperation)
from cornish.ast_object import ASTObject
from cornish.channel.channel_io import ListSink, ListSource
from cornish.exc import FrameNotFoundException, IncompleteHeader, SerializationNotPossible
from cornish.mapping.mapping import ASTMapping
from cornish.mapping.frame.spec_frame import SpecFrame
from cornish.mapping.frame.time_frame import ASTTimeFrame
from cornish.plot.cornish import CornishPlot
from cornish.plot.matplotlib import SkyPlot
from cornish.plot import FontMetrics, GrfSequence, SVGRenderer
from cornish.plot.sky import SkyPlot as SkyPlotV2
from cornish.view.registry import PlotRegistry, Subscription
from cornish.view import server as view_server

HEADER = {"NAXIS": 2, "NAXIS1": 512, "NAXIS2": 256,
          "CRPIX1": 256.5, "CRPIX2": 128.5, "CRVAL1": 30.0, "CRVAL2": 45.0,
          "CDELT1": -0.001, "CDELT2": 0.001,
          "CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN"}

# wound so that the triangle, not its complement, is the inside
POINTS = [[31.0, 46.5], [32.0, 45.0], [30.0, 45.0]]
POINT_STRING = "((31,46.5), (32,45), (30,45))"


def astropy_header():
	return astropy.io.fits.Header(HEADER)


def card_strings():
	return [card.image for card in astropy_header().cards]


def fitsio_header():
	return fitsio.FITSHDR([{"name": k, "value": v} for k, v in HEADER.items()])


def circle():
	return ASTCircle(center=[30.0, 45.0], radius=2.0 * u.deg)


def other_circle():
	return ASTCircle(center=[32.0, 45.0], radius=1.0 * u.deg)


def fits_file(tmp_path):
	path = tmp_path / "image.fits"
	data = np.zeros((HEADER["NAXIS2"], HEADER["NAXIS1"]), dtype=np.uint8)
	astropy.io.fits.PrimaryHDU(data=data, header=astropy_header()).writeto(path)
	return path


def fitsio_hdu_channel(tmp_path):
	with fitsio.FITS(str(fits_file(tmp_path))) as handle:
		return ASTFITSChannel(hdu=handle[0])


# case id -> (class the result must be, factory(tmp_path))
def moc_file(tmp_path):
	path = tmp_path / "moc.fits"
	ASTMoc.fromString("6/2463").writeTo(path)
	return path


CASES = {
	"Frame(ast_object)": (ASTFrame, lambda t: ASTFrame(ast_object=Ast.Frame(2))),
	"Frame(naxes)": (ASTFrame, lambda t: ASTFrame(naxes=2)),
	"Frame.frameFromAstObject": (ASTSkyFrame, lambda t: ASTFrame.frameFromAstObject(Ast.SkyFrame())),
	"Frame.frameFromFITSHeader": (ASTFrameSet, lambda t: ASTFrame.frameFromFITSHeader(HEADER)),
	"SkyFrame()": (ASTSkyFrame, lambda t: ASTSkyFrame()),
	"SkyFrame(ast_object)": (ASTSkyFrame, lambda t: ASTSkyFrame(ast_object=Ast.SkyFrame())),
	"SkyFrame(equinox,system,epoch)": (ASTSkyFrame, lambda t: ASTSkyFrame(equinox="J2000", system="FK5", epoch="2000.0")),
	"SkyFrame.fromFITSHeader": (ASTSkyFrame, lambda t: ASTSkyFrame.fromFITSHeader(HEADER)),
	"ICRSFrame()": (ASTICRSFrame, lambda t: ASTICRSFrame()),
	"CompoundFrame(ast_object)": (ASTCompoundFrame, lambda t: ASTCompoundFrame(ast_object=Ast.CmpFrame(Ast.SkyFrame(), Ast.Frame(1)))),
	"Mapping(ast_object)": (ASTMapping, lambda t: ASTMapping(ast_object=Ast.ZoomMap(2, 3.0))),
	"FrameSet(ast_object)": (ASTFrameSet, lambda t: ASTFrameSet(Ast.FrameSet(Ast.Frame(2)))),
	"FrameSet(base_frame=cornish)": (ASTFrameSet, lambda t: ASTFrameSet(base_frame=ASTICRSFrame())),
	"FrameSet(base_frame=pyast)": (ASTFrameSet, lambda t: ASTFrameSet(base_frame=Ast.SkyFrame())),
	"FrameSet.fromFrames": (ASTFrameSet, lambda t: ASTFrameSet.fromFrames(ASTICRSFrame(), ASTSkyFrame(system="GALACTIC"))),
	"FrameSet.fromFITSHeader": (ASTFrameSet, lambda t: ASTFrameSet.fromFITSHeader(HEADER)),

	"Channel(ast_object)": (ASTChannel, lambda t: ASTChannel(ast_object=Ast.FitsChan())),
	"FITSChannel()": (ASTFITSChannel, lambda t: ASTFITSChannel()),
	"FITSChannel(ast_object)": (ASTFITSChannel, lambda t: ASTFITSChannel(ast_object=Ast.FitsChan())),
	"FITSChannel(header=dict)": (ASTFITSChannel, lambda t: ASTFITSChannel(header=HEADER)),
	"FITSChannel(header=astropy)": (ASTFITSChannel, lambda t: ASTFITSChannel(header=astropy_header())),
	"FITSChannel(header=fitsio)": (ASTFITSChannel, lambda t: ASTFITSChannel(header=fitsio_header())),
	"FITSChannel(header=pairs)": (ASTFITSChannel, lambda t: ASTFITSChannel(header=list(HEADER.items()))),
	"FITSChannel(header=cards)": (ASTFITSChannel, lambda t: ASTFITSChannel(header=card_strings())),
	"FITSChannel(header=string)": (ASTFITSChannel, lambda t: ASTFITSChannel(header="".join(card_strings()))),
	"FITSChannel(hdu=astropy)": (ASTFITSChannel, lambda t: ASTFITSChannel(hdu=astropy.io.fits.PrimaryHDU(data=np.zeros((256, 512), dtype=np.uint8), header=astropy_header()))),
	"FITSChannel(hdu=fitsio)": (ASTFITSChannel, fitsio_hdu_channel),

	"Box(ast_object)": (ASTBox, lambda t: ASTBox(Ast.Box(Ast.SkyFrame(), 0, [0.5, 0.5], [0.52, 0.52]))),
	"Box.fromCentreAndCorner(centre)": (ASTBox, lambda t: ASTBox.fromCentreAndCorner(ASTICRSFrame(), centre=[30, 45], corner=[31, 46])),
	"Box.fromCentreAndCorner(center)": (ASTBox, lambda t: ASTBox.fromCentreAndCorner(Ast.SkyFrame(), center=[30, 45], corner=[31, 46])),
	"Box.fromCorners": (ASTBox, lambda t: ASTBox.fromCorners(ASTICRSFrame(), corners=([29, 44], [31, 46]))),
	"Circle(ast_object)": (ASTCircle, lambda t: ASTCircle(Ast.Circle(Ast.SkyFrame(), 1, [0.5, 0.5], [0.02]))),
	"Circle(frame,center,edge_point)": (ASTCircle, lambda t: ASTCircle(frame=ASTICRSFrame(), center=[30, 45], edge_point=[30, 47])),
	"Circle(frame,center,radius)": (ASTCircle, lambda t: ASTCircle(frame=ASTICRSFrame(), center=SkyCoord(30 * u.deg, 45 * u.deg), radius=2 * u.deg)),
	"Circle(center,radius)": (ASTCircle, lambda t: circle()),
	"Polygon(frame,points)": (ASTPolygon, lambda t: ASTPolygon(frame=ASTICRSFrame(), points=POINTS)),
	"Polygon(frame,parallel arrays)": (ASTPolygon, lambda t: ASTPolygon(frame=ASTICRSFrame(), points=np.array(POINTS + [[30.0, 46.0]]).T)),
	"Polygon(frame,string)": (ASTPolygon, lambda t: ASTPolygon(frame=ASTICRSFrame(), points=POINT_STRING)),
	"Polygon(fits_header,points)": (ASTPolygon, lambda t: ASTPolygon(fits_header=HEADER, points=POINTS)),
	"Polygon(ast_object)": (ASTPolygon, lambda t: ASTPolygon(ASTPolygon(frame=ASTICRSFrame(), points=POINTS).astObject)),
	"Polygon.fromFITSHeader": (ASTPolygon, lambda t: ASTPolygon.fromFITSHeader(HEADER)),
	"Polygon.fromFITSFilepath": (ASTPolygon, lambda t: ASTPolygon.fromFITSFilepath(fits_file(t), hdu=1)),
	"Polygon.fromPointsOnSkyFrame": (ASTPolygon, lambda t: ASTPolygon.fromPointsOnSkyFrame(frame=ASTICRSFrame(), points=np.array(POINTS))),
	"Region.fromFITSHeader": (ASTPolygon, lambda t: ASTRegion.fromFITSHeader(HEADER)),
	"Region.fromSTCS": (ASTCircle, lambda t: ASTRegion.fromSTCS("Circle ICRS 30 45 2")),
	"Region.fromAstObject": (ASTCircle, lambda t: ASTRegion.fromAstObject(circle().astObject)),
	"Region.fromAstString": (ASTCircle, lambda t: ASTRegion.fromAstString(circle().toAstString())),
	"CompoundRegion(ast_object)": (ASTCompoundRegion, lambda t: ASTCompoundRegion(Ast.CmpRegion(circle().astObject, other_circle().astObject, Ast.OR))),
	"CompoundRegion(regions,operation)": (ASTCompoundRegion, lambda t: ASTCompoundRegion(regions=[circle(), other_circle()], operation=RegionOperation.OR)),
	"Moc()": (ASTMoc, lambda t: ASTMoc()),
	"Moc(max_order)": (ASTMoc, lambda t: ASTMoc(max_order=12)),
	"Moc(ast_object)": (ASTMoc, lambda t: ASTMoc(ast_object=Ast.Moc())),
	"Moc.fromRegion": (ASTMoc, lambda t: ASTMoc.fromRegion(circle())),
	"Moc.fromRegions": (ASTMoc, lambda t: ASTMoc.fromRegions([circle(), other_circle()])),
	"Moc.fromString": (ASTMoc, lambda t: ASTMoc.fromString("6/2463")),
	"Moc(max_order,min_order)": (ASTMoc, lambda t: ASTMoc(max_order=12, min_order=8)),
	"Moc.fromFITS": (ASTMoc, lambda t: ASTMoc.fromFITS(moc_file(t))),
	"Moc.fromImageMask": (ASTMoc, lambda t: ASTMoc.fromImageMask(np.ones((16, 16), bool), dict(HEADER, NAXIS1=16, NAXIS2=16))),

	"ListSink()": (ListSink, lambda t: ListSink()),
	"ListSource(string)": (ListSource, lambda t: ListSource("a\nb")),
	"SkyPlot(extent,figsize)": (SkyPlot, lambda t: SkyPlot(extent=circle(), figsize=(4.0, 4.0))),
	"SkyPlot(extent)": (SkyPlotV2, lambda t: SkyPlotV2(extent=circle())),
	"SkyPlot(all_sky)": (SkyPlotV2, lambda t: SkyPlotV2(all_sky=True)),
	"SkyPlot.fromFITSHeader": (SkyPlotV2, lambda t: SkyPlotV2.fromFITSHeader(dict(HEADER, NAXIS2=512))),
	"GrfSequence()": (GrfSequence, lambda t: GrfSequence()),
	"FontMetrics()": (FontMetrics, lambda t: FontMetrics()),
	"SVGRenderer(document)": (SVGRenderer, lambda t: SVGRenderer(SkyPlotV2(extent=circle()).document())),
	"PlotRegistry()": (PlotRegistry, lambda t: PlotRegistry()),
	"Subscription(plot_id)": (Subscription, lambda t: Subscription("demo")),
}

# classes that document no way to construct them
NO_DOCUMENTED_SIGNATURE = {
	ASTObject: "abstract root of the wrappers",
	ASTRegion: "abstract: documented as having no direct constructor",
	ASTTimeFrame: "placeholder: __init__ raises NotImplementedError",
	CornishPlot: "empty base of SkyPlot",
	SpecFrame: "placeholder, not exported",
	view_server.ViewServer: "made by serve()",
}

# (class, member) -> exception, applying to that class and its subclasses. Most
# are methods whose parameters default to None but are required.
RAISES = {
	(ASTMapping, "transform"): ValueError,
	(ASTFrame, "angle"): TypeError,
	(ASTFrame, "framesetWithMappingTo"): ValueError,
	(ASTFrame, "label"): ValueError,
	(ASTFrame, "unit"): ValueError,
	(ASTFrame, "setLabelForAxis"): ValueError,
	(ASTFrame, "setUnitForAxis"): ValueError,
	(ASTFrameSet, "addToBaseFrame"): ValueError,
	(ASTFrameSet, "centerCoordinates"): NotImplementedError,
	(ASTFrameSet, "convert"): TypeError,
	(ASTRegion, "containsPoint"): ValueError,
	(ASTRegion, "union"): ValueError,
	(ASTRegion, "intersection"): ValueError,
	(ASTRegion, "regionWithMapping"): ValueError,
	(ASTRegion, "mapRegionMesh"): ValueError,
	(ASTRegion, "maskOnto"): ValueError,
	(ASTRegion, "frameSet"): NotImplementedError,
	(ASTBox, "corners"): ValueError,
	(ASTCircle, "area"): NotImplementedError,
	(ASTPolygon, "downsize"): ValueError,
	(ASTCompoundRegion, "area"): NotImplementedError,
	(ASTCompoundRegion, "points"): NotImplementedError,
	(ASTMoc, "toPolygon"): NotImplementedError,
	(ASTMoc, "toSTCS"): SerializationNotPossible,
	(ASTMoc, "toDS9"): SerializationNotPossible,
	(ASTFITSChannel, "addHeader"): ValueError,
	(ASTFITSChannel, "cardForKeyword"): ValueError,
	(ASTFITSChannel, "valueForKeyword"): ValueError,
	(SkyPlot, "addPoints"): ValueError,
	(SkyPlotV2, "addPoints"): ValueError,
}

# (case, member) -> exception: what depends on the object's contents
CASE_RAISES = {}
for case in ("FrameSet(ast_object)", "FrameSet(base_frame=cornish)", "FrameSet(base_frame=pyast)"):
	CASE_RAISES[case, "removeCurrentFrame"] = ValueError   # the only frame
for case in ("Moc()", "Moc(ast_object)"):                        # empty, no order
	CASE_RAISES[case, "toFITS"] = SerializationNotPossible
for case in ("Moc()", "Moc(max_order)", "Moc(ast_object)", "Moc(max_order,min_order)"):  # empty coverage
	for member in ("boundaryPointMesh", "boundingCircle", "interiorPointMesh"):
		CASE_RAISES[case, member] = ValueError
CASE_RAISES["SkyPlot(all_sky)", "addCompass"] = ValueError      # both corners are off the sky
for case in ("FITSChannel()", "FITSChannel(ast_object)"):       # empty header
	CASE_RAISES[case, "boundingCircle"] = IncompleteHeader
	CASE_RAISES[case, "boundingPolygon"] = FrameNotFoundException
	CASE_RAISES[case, "dimensions"] = IncompleteHeader
	CASE_RAISES[case, "frameSet"] = FrameNotFoundException


def expected_exception(case, obj, member):
	if (case, member) in CASE_RAISES:
		return CASE_RAISES[case, member]
	for klass in type(obj).__mro__:
		if (klass, member) in RAISES:
			return RAISES[klass, member]
	return None


def public_nullary_members(cls):
	''' (name, is_property) of every public property and no-argument-callable method '''
	for name in sorted(dir(cls)):
		if name.startswith("_"):
			continue
		attribute = inspect.getattr_static(cls, name)
		if isinstance(attribute, property):
			yield name, True
		elif inspect.isfunction(attribute):
			parameters = list(inspect.signature(attribute).parameters.values())[1:]
			if all(p.default is not p.empty or p.kind in (p.VAR_POSITIONAL, p.VAR_KEYWORD)
			       for p in parameters):
				yield name, False


@pytest.fixture(autouse=True)
def no_viewer(monkeypatch):
	''' SkyPlot.show() must neither start a daemon nor open a browser here. '''
	monkeypatch.setattr(view_server, "ensure_daemon", lambda: ("http://127.0.0.1:9", "token"))
	monkeypatch.setattr(SkyPlotV2, "_live_post", lambda self, body: None)
	monkeypatch.setattr("webbrowser.open", lambda url: True)


@pytest.fixture(autouse=True)
def close_figures():
	yield
	matplotlib.pyplot.close("all")


@pytest.mark.parametrize("case", CASES)
def test_documented_signature_constructs(case, tmp_path):
	cls, factory = CASES[case]
	assert isinstance(factory(tmp_path), cls)


@pytest.mark.parametrize("case", CASES)
def test_public_nullary_members(case, tmp_path):
	cls, factory = CASES[case]
	sample = factory(tmp_path)
	failures = []
	for index, (name, is_property) in enumerate(public_nullary_members(type(sample))):
		# a fresh object for every member: some of them mutate (negate, purgeWCS)
		work = tmp_path / str(index)
		work.mkdir()
		obj = factory(work)
		expected = expected_exception(case, obj, name)
		try:
			with warnings.catch_warnings():
				# deprecated members warn by design; show() warns under Agg
				warnings.filterwarnings("ignore", r".*(deprecated|non-interactive)")
				value = getattr(obj, name)
				if not is_property:
					value()
		except Exception as error:
			if expected is None or not isinstance(error, expected):
				failures.append(f"{name}: {type(error).__name__}: {error}")
		else:
			if expected is not None:
				failures.append(f"{name}: expected {expected.__name__}, returned normally")
	assert not failures, "\n".join(failures)


def package_classes():
	for info in pkgutil.walk_packages(cornish.__path__, "cornish."):
		module = importlib.import_module(info.name)
		for name, obj in vars(module).items():
			if (inspect.isclass(obj) and obj.__module__ == module.__name__ and not name.startswith("_")
			        and not issubclass(obj, (Enum, BaseException))):
				yield obj


def test_every_public_class_is_swept():
	swept = {cls for cls, _ in CASES.values()} | set(NO_DOCUMENTED_SIGNATURE)
	missing = sorted(f"{c.__module__}.{c.__name__}" for c in set(package_classes()) - swept)
	assert not missing


def test_every_public_factory_has_a_case():
	missing = []
	for cls in set(package_classes()):
		for name, attribute in vars(cls).items():
			if name.startswith("_") or not isinstance(attribute, (classmethod, staticmethod)):
				continue
			prefix = f"{cls.__name__.removeprefix('AST')}.{name}"
			if not any(case.startswith(prefix) for case in CASES):
				missing.append(prefix)
	assert not missing, sorted(missing)
