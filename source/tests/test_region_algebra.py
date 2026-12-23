'''
SPEC-03A tests: the type registry (§1), the operator algebra (§2), n-ary
operations (§3), and the ASTCompoundRegion repair (§4).

Test-plan row numbers (T1…T13) from SPEC-03A §6 appear in the section headers.
'''

import importlib
import logging
import warnings

import numpy as np
import pytest
import astropy.units as u
from astropy.coordinates import SkyCoord
import starlink.Ast as Ast

import cornish
from cornish import _pyast_bridge as bridge
from cornish import (ASTBox, ASTCircle, ASTPolygon, ASTRegion, ASTCompoundRegion,
                     ASTMoc, ASTFrameSet, ASTICRSFrame)
from cornish import ASTFrame as CornishFrame
from cornish.mapping.frame.sky_frame import ASTSkyFrame
from cornish.mapping.frame.compound_frame import ASTCompoundFrame
from cornish._registry import (region_from_ast, frame_from_ast, register_region,
                               register_frame, _AST_REGION_CLASSES, _AST_FRAME_CLASSES)
from cornish.enums import RegionOperation, OverlapType
from cornish.exc import (UnsupportedASTClass, CoordinateSystemsCouldNotBeMapped,
                         RegionNotConnected, SerializationNotPossible)


# ---------------------------------------------------------------------------
# fixtures — the SPEC-03A §6 probe geometry
# ---------------------------------------------------------------------------

@pytest.fixture
def c1():
	''' unit circle at (10, 20) ICRS '''
	return ASTCircle(center=[10, 20], radius=1.0)

@pytest.fixture
def c2():
	''' unit circle at (11, 20) ICRS — overlaps c1 '''
	return ASTCircle(center=[11, 20], radius=1.0)

@pytest.fixture
def far():
	''' unit circle at (40, 20) ICRS — disjoint from both '''
	return ASTCircle(center=[40, 20], radius=1.0)

#: probe points: in both, c1 only, c2 only, neither
IN_BOTH = [10.5, 20.0]
C1_ONLY = [9.5, 20.0]
C2_ONLY = [11.5, 20.0]
NEITHER = [40.0, 40.0]

@pytest.fixture
def basic_circle():
	''' a circle on a plain 2-axis (non-sky) frame '''
	return ASTCircle(frame=CornishFrame(naxes=2), center=[50, 50], radius=10.0)


class _MinimalGrf:
	''' the smallest object Ast.Plot accepts as a graphics back end (test-only) '''
	def Attr(self, *args): return 0.0
	def BBuf(self, *args): pass
	def EBuf(self, *args): pass
	def Cap(self, *args): return 0
	def Flush(self, *args): pass
	def Line(self, *args): pass
	def Mark(self, *args): pass
	def Qch(self, *args): return (1.0, 1.0)
	def Scales(self, *args): return (1.0, 1.0)
	def Text(self, *args): pass
	def TxExt(self, *args): return ([0, 0, 0, 0], [0, 0, 0, 0])


def _ellipse() -> Ast.Ellipse:
	sky = Ast.SkyFrame("System=ICRS")
	return Ast.Ellipse(sky, 1, [np.radians(10), np.radians(20)],
	                   [np.radians(0.5), np.radians(0.2)], [0.0, 0.0])


# ===========================================================================
# T6 — the registry (§1)
# ===========================================================================

@pytest.mark.parametrize("build,expected", [
	(lambda: ASTCircle(center=[10, 20], radius=1.0), ASTCircle),
	(lambda: ASTBox.fromCorners(frame=ASTICRSFrame(), corners=([10, 20], [11, 21])), ASTBox),
	(lambda: ASTCircle(center=[10, 20], radius=1.0).toPolygon(npoints=20), ASTPolygon),
	(lambda: ASTCircle(center=[10, 20], radius=1.0).toMoc(max_order=6), ASTMoc),
	(lambda: ASTCompoundRegion(regions=[ASTCircle(center=[10, 20], radius=1.0),
	                                    ASTCircle(center=[11, 20], radius=1.0)],
	                           operation=RegionOperation.OR), ASTCompoundRegion),
], ids=["Circle", "Box", "Polygon", "Moc", "CmpRegion"])
def test_region_from_ast_round_trips_every_registered_class(build, expected):
	''' T6: every registered region class round-trips through the registry '''
	region = build()
	wrapped = region_from_ast(region.astObject)
	assert type(wrapped) is expected
	assert wrapped.astObject is region.astObject # by reference, per the contract


@pytest.mark.parametrize("build", [
	_ellipse,
	lambda: Ast.Interval(Ast.Frame(2), [0.0, 0.0], [1.0, 1.0]),
	lambda: Ast.NullRegion(Ast.Frame(2)),
	lambda: Ast.PointList(Ast.Frame(2), [[0.0], [1.0]]),
], ids=["Ellipse", "Interval", "NullRegion", "PointList"])
def test_region_from_ast_unregistered_class_raises(build):
	''' T6: an unwrapped region class raises loudly and names SPEC-05 '''
	with pytest.raises(UnsupportedASTClass) as excinfo:
		region_from_ast(build())
	assert "SPEC-05" in str(excinfo.value)


def test_region_from_ast_rejects_cornish_wrapper(c1):
	''' T6: a cornish wrapper is a TypeError with the already-wrapped message '''
	with pytest.raises(TypeError) as excinfo:
		region_from_ast(c1)
	assert "already a cornish wrapper" in str(excinfo.value)
	assert ".astObject" in str(excinfo.value)


def test_region_from_ast_rejects_non_region():
	''' T6: a non-region is a TypeError naming the received type '''
	with pytest.raises(TypeError) as excinfo:
		region_from_ast(Ast.UnitMap(2))
	assert "UnitMap" in str(excinfo.value)
	with pytest.raises(TypeError):
		region_from_ast("not a region")


def test_frame_from_ast_rejects_region(c1):
	''' T6: a Region satisfies isinstance(x, Ast.Frame) by MRO — refuse it explicitly '''
	with pytest.raises(TypeError) as excinfo:
		frame_from_ast(c1.astObject)
	assert "getregionframe" in str(excinfo.value)


def test_frame_from_ast_rejects_non_frame_and_wrapper():
	''' T6: non-frames and cornish wrappers are TypeErrors '''
	with pytest.raises(TypeError):
		frame_from_ast(Ast.UnitMap(2))
	with pytest.raises(TypeError) as excinfo:
		frame_from_ast(ASTICRSFrame())
	assert "already a cornish wrapper" in str(excinfo.value)


def test_registry_decorator_contract():
	'''
	T6: the §1.1 promises — a DIFFERENT class under a taken name is a ValueError;
	re-registering the SAME class is a no-op (module re-imports are harmless).
	'''
	class _Dummy: pass

	register_region("Interval")(_Dummy)
	try:
		assert _AST_REGION_CLASSES["Interval"] is _Dummy
		# same class again: no-op, no raise
		register_region("Interval")(_Dummy)
		assert _AST_REGION_CLASSES["Interval"] is _Dummy

		class _Other: pass
		with pytest.raises(ValueError) as excinfo:
			register_region("Interval")(_Other)
		assert "already registered" in str(excinfo.value)
	finally:
		del _AST_REGION_CLASSES["Interval"]

	# the frame table enforces the same contract
	register_frame("TimeFrame")(_Dummy)
	try:
		class _Other2: pass
		with pytest.raises(ValueError):
			register_frame("TimeFrame")(_Other2)
	finally:
		del _AST_FRAME_CLASSES["TimeFrame"]

	# only classes may be registered
	with pytest.raises(TypeError):
		register_region("Interval")(lambda: None)
	with pytest.raises(TypeError):
		register_region("")


def test_registry_tables_exact_contents():
	'''
	T6: the §1.2 tables, asserted exactly — a module that silently stops
	registering (or registers something new without updating SPEC-03A §1.2)
	fails here.
	'''
	assert _AST_REGION_CLASSES == {
		"Box": ASTBox,
		"Circle": ASTCircle,
		"CmpRegion": ASTCompoundRegion,
		"Moc": ASTMoc,
		"Polygon": ASTPolygon,
	}
	assert _AST_FRAME_CLASSES == {
		"SkyFrame": ASTSkyFrame,
		"CmpFrame": ASTCompoundFrame,
		"FrameSet": ASTFrameSet,
		"Plot": ASTFrameSet,   # a Plot IS a FrameSet (Δ2)
		"Frame": CornishFrame, # also the unregistered-class fallback
	}


@pytest.mark.parametrize("build,expected", [
	(lambda: Ast.SkyFrame("System=ICRS"), ASTSkyFrame),
	(lambda: Ast.CmpFrame(Ast.Frame(1), Ast.Frame(1)), ASTCompoundFrame),
	(lambda: Ast.Frame(2), CornishFrame),
	(lambda: Ast.FrameSet(Ast.Frame(2)), ASTFrameSet),                 # Δ2
	(lambda: Ast.Plot(Ast.Frame(2), [0, 0, 1, 1], [0, 0, 1, 1], _MinimalGrf()), ASTFrameSet),  # Δ2
	(lambda: Ast.FluxFrame(), CornishFrame),                           # Δ1
	(lambda: Ast.SpecFluxFrame(Ast.SpecFrame(), Ast.FluxFrame()), CornishFrame), # Δ1
	(lambda: Ast.SpecFrame(), CornishFrame),                           # Δ7
	(lambda: Ast.TimeFrame(), CornishFrame),                           # Δ7
	(lambda: Ast.DSBSpecFrame(), CornishFrame),                        # Δ7 / isinstance-order pitfall
], ids=["SkyFrame", "CmpFrame", "Frame", "FrameSet", "Plot", "FluxFrame",
        "SpecFluxFrame", "SpecFrame", "TimeFrame", "DSBSpecFrame"])
def test_frame_from_ast_dispatch(build, expected):
	''' T6: frame dispatch incl. the Δ1/Δ2/Δ7 fallbacks '''
	frame = frame_from_ast(build())
	assert type(frame) is expected


def test_frame_fallback_is_logged_not_silent(caplog):
	''' T6: the generic-ASTFrame fallback records the class name at DEBUG '''
	with caplog.at_level(logging.DEBUG, logger="cornish"):
		frame_from_ast(Ast.FluxFrame())
	assert any("FluxFrame" in record.getMessage() for record in caplog.records)


def test_delta7_master_conduct_pins():
	'''
	T6: Δ7's premises, pinned so SPEC-06's repair of these two wrappers is
	NOTICED (and this table updated) rather than silently diverging.
	'''
	# spec_frame's relative import was repaired on packaging-check-3 (3a31d4d),
	# so the module now imports; the TimeFrame wrapper is still unrepaired.
	importlib.import_module("cornish.mapping.frame.spec_frame")
	from cornish.mapping.frame.time_frame import ASTTimeFrame
	with pytest.raises(NotImplementedError):
		ASTTimeFrame(ast_object=Ast.TimeFrame())


def test_fromAstObject_subclass_validation(c1):
	''' T6/§1.3: fromAstObject on a subclass validates the registry's answer '''
	assert type(ASTRegion.fromAstObject(c1.astObject)) is ASTCircle
	assert type(ASTCircle.fromAstObject(c1.astObject)) is ASTCircle
	with pytest.raises(TypeError) as excinfo:
		ASTPolygon.fromAstObject(c1.astObject)
	assert "ASTPolygon" in str(excinfo.value) and "ASTCircle" in str(excinfo.value)


# --- L1..L6 migration regressions ------------------------------------------

@pytest.mark.parametrize("stcs,expected", [
	("Circle ICRS 30.0 45.0 2.0", ASTCircle),
	("Polygon ICRS 10 20 10 21 11 21 11 20", ASTPolygon),
	("Union ICRS ( Circle 30 45 2 Circle 32 44 1 )", ASTCompoundRegion),
], ids=["circle", "polygon", "union"])
def test_L1_fromSTCS_returns_registry_classes(stcs, expected):
	''' L1: fromSTCS dispatches through the registry '''
	assert type(ASTRegion.fromSTCS(stcs)) is expected


def test_L2_regionWithMapping_class_and_wcs(c1):
	''' L2: regionWithMapping wraps via the registry and keeps propagating .wcs '''
	marker = object()
	c1.wcs = marker
	same_frame = c1.frame()
	mapped = c1.regionWithMapping(map=Ast.UnitMap(2), frame=same_frame)
	assert type(mapped) is ASTCircle
	assert mapped.wcs is marker

	# Δ3's sibling: a class with no registered wrapper raises loudly rather than
	# being silently genericized (mapping an ICRS circle into galactic yields an
	# Ast.Ellipse, which SPEC-05 has not wrapped yet)
	galactic = ASTSkyFrame(system="GALACTIC")
	with pytest.raises(UnsupportedASTClass):
		c1.regionWithMapping(map=c1.frame().astObject.convert(galactic.astObject),
		                     frame=galactic)


def test_L3_componentRegions_deprecated_delegate(c1, c2):
	''' L3: componentRegions() still works, now with a DeprecationWarning '''
	compound = ASTCompoundRegion(regions=[c1, c2], operation=RegionOperation.OR)
	with pytest.warns(DeprecationWarning):
		components = compound.componentRegions()
	assert isinstance(components, list) and len(components) == 2
	assert all(isinstance(r, ASTRegion) for r in components)


@pytest.mark.parametrize("build,expected", [
	(lambda: Ast.SkyFrame("System=ICRS"), ASTSkyFrame),
	(lambda: Ast.CmpFrame(Ast.Frame(1), Ast.Frame(1)), ASTCompoundFrame),
	(lambda: Ast.SpecFrame(), CornishFrame),
	(lambda: Ast.TimeFrame(), CornishFrame),
], ids=["SkyFrame", "CmpFrame", "SpecFrame", "TimeFrame"])
def test_L4_frameFromAstObject_delegates_to_registry(build, expected):
	''' L4: the public staticmethod is kept and now returns registry answers '''
	assert type(CornishFrame.frameFromAstObject(build())) is expected


def test_L4_frameFromAstObject_still_validates():
	''' L4: the None / wrong-type contracts are unchanged '''
	with pytest.raises(ValueError):
		CornishFrame.frameFromAstObject(None)
	with pytest.raises(TypeError):
		CornishFrame.frameFromAstObject(Ast.UnitMap(2))


def test_L6_frameAtIndex_registry_consistent():
	''' L6: frameAtIndex returns the same wrapper the registry would '''
	frame_set = ASTFrameSet.fromFITSHeader(fits_header={
		"NAXIS": 2, "NAXIS1": 512, "NAXIS2": 512,
		"CRPIX1": 256.5, "CRPIX2": 256.5, "CRVAL1": 30.0, "CRVAL2": 45.0,
		"CDELT1": -0.001, "CDELT2": 0.001,
		"CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN"})
	current = frame_set.frameAtIndex(Ast.CURRENT)
	assert type(current) is ASTSkyFrame
	base = frame_set.frameAtIndex(Ast.BASE)
	assert type(base) is type(frame_from_ast(frame_set.astObject.getframe(Ast.BASE)))


# ===========================================================================
# T1 — operator truth tables and operand handling (§2.1)
# ===========================================================================

def _membership(region):
	return tuple(bool(region.pointInRegion(p)) for p in (IN_BOTH, C1_ONLY, C2_ONLY, NEITHER))


@pytest.mark.parametrize("operator,expected", [
	("|", (True, True, True, False)),
	("&", (True, False, False, False)),
	("^", (False, True, True, False)),
	("-", (False, True, False, False)),
], ids=["union", "intersection", "symmetric_difference", "difference"])
def test_T1_operator_truth_table(c1, c2, operator, expected):
	''' T1: the four operators at the four probe points '''
	result = {"|": c1 | c2, "&": c1 & c2, "^": c1 ^ c2, "-": c1 - c2}[operator]
	assert isinstance(result, ASTCompoundRegion)
	assert _membership(result) == expected


@pytest.mark.parametrize("operator,method", [
	("|", "union"), ("&", "intersection"),
	("^", "symmetricDifference"), ("-", "difference"),
])
def test_T1_named_methods_match_operators(c1, c2, operator, method):
	''' T1: each named method is identical to its operator form '''
	operator_form = {"|": c1 | c2, "&": c1 & c2, "^": c1 ^ c2, "-": c1 - c2}[operator]
	named_form = getattr(c1, method)(c2)
	assert operator_form.overlapType(named_form) == OverlapType.IDENTICAL


@pytest.mark.parametrize("operator", ["|", "&", "^", "-"])
def test_T1_reflected_forms_preserve_written_order(c1, c2, operator):
	'''
	T1: raw pyast regions define no bitwise dunders, so a raw LEFT operand always
	reaches the reflected method — which must build what the written order means.
	'''
	raw = c1.astObject
	reflected = {"|": raw | c2, "&": raw & c2, "^": raw ^ c2, "-": raw - c2}[operator]
	direct = {"|": c1 | c2, "&": c1 & c2, "^": c1 ^ c2, "-": c1 - c2}[operator]
	assert reflected.overlapType(direct) == OverlapType.IDENTICAL


def test_T1_raw_minuend_is_not_the_subtrahend(c1, c2):
	''' T1: `raw - cornish` must be raw MINUS cornish, not the reverse '''
	raw_minus = c1.astObject - c2       # __rsub__: c1 is the minuend
	other_way = c2 - c1
	assert _membership(raw_minus) == (False, True, False, False)
	assert _membership(other_way) == (False, False, True, False)


def test_T1_pyast_regions_have_no_operators(c1, c2):
	''' T1 premise: two RAW regions cannot be combined by Python operators at all '''
	with pytest.raises(TypeError):
		c1.astObject | c2.astObject


@pytest.mark.parametrize("bad", [5, "x", None, 3.5], ids=["int", "str", "None", "float"])
def test_T1_wrong_kind_operand_operators(c1, bad):
	''' T1: non-region operands go through the NotImplemented protocol '''
	for operator in ("|", "&", "^", "-"):
		with pytest.raises(TypeError):
			eval(f"c1 {operator} bad", {"c1": c1, "bad": bad})


@pytest.mark.parametrize("bad", [5, None, "x"], ids=["int", "None", "str"])
def test_T1_wrong_kind_operand_named_methods(c1, bad):
	''' T1: named methods raise TypeError directly, naming the type '''
	for method in ("union", "intersection", "difference", "symmetricDifference"):
		with pytest.raises(TypeError) as excinfo:
			getattr(c1, method)(bad)
		assert type(bad).__name__ in str(excinfo.value)


@pytest.mark.parametrize("frame_operand", [
	lambda: Ast.Frame(2),
	lambda: Ast.SkyFrame("System=ICRS"),
	lambda: CornishFrame(naxes=2),
	lambda: ASTICRSFrame(),
], ids=["Ast.Frame", "Ast.SkyFrame", "ASTFrame", "ASTICRSFrame"])
def test_T1_frame_operands_are_TypeErrors_on_every_path(c1, frame_operand):
	'''
	T1: a frame slips past the permissive bridge unwrap AND satisfies the
	is_sky/naxes frame gate, so only the region-only coercion stops it. It must
	be a TypeError on EVERY construction path — never
	CoordinateSystemsCouldNotBeMapped.
	'''
	frame = frame_operand()
	with pytest.raises(TypeError):
		c1 | frame
	with pytest.raises(TypeError):
		c1.union(frame)
	with pytest.raises(TypeError):
		ASTCompoundRegion(regions=[c1, frame], operation=RegionOperation.OR)


def test_T1_plus_raises_for_every_operand(c1, c2):
	''' T1/§2.5: `+` never returns NotImplemented on the base class '''
	from cornish.region.region import _PLUS_REMOVED_MSG
	polygon = c1.toPolygon(npoints=20)
	for operand in (c2, c2.astObject, 5, "x", None):
		with pytest.raises(TypeError) as excinfo:
			polygon + operand
		assert str(excinfo.value) == _PLUS_REMOVED_MSG
	with pytest.raises(TypeError):
		5 + polygon
	with pytest.raises(TypeError):
		"x" + polygon


# ===========================================================================
# T2 — identities and compound uncertainty (§2.7 / D26)
# ===========================================================================

def test_T2_de_morgan(c1, c2):
	''' T2: ~(a | b) == (~a & ~b) and ~(a & b) == (~a | ~b) '''
	assert (~(c1 | c2)).overlapType((~c1) & (~c2)) == OverlapType.IDENTICAL
	assert (~(c1 & c2)).overlapType((~c1) | (~c2)) == OverlapType.IDENTICAL


def test_T2_symmetric_difference_welds_to_native_xor(c1, c2):
	''' T2: `a ^ b` is the same region as a raw native-XOR compound '''
	native = Ast.CmpRegion(c1.astObject, c2.astObject, int(RegionOperation.XOR))
	assert (c1 ^ c2).overlapType(native) == OverlapType.IDENTICAL


def test_T2_difference_equals_and_with_negation(c1, c2):
	''' T2: `a - b` == `a & ~b` '''
	assert (c1 - c2).overlapType(c1 & (~c2)) == OverlapType.IDENTICAL


def test_T2_compound_uncertainty_is_component_borne(c1, c2):
	''' T2/D26: a compound reports no uncertainty, and takes no such parameter '''
	for compound in (c1 | c2,
	                 c1.union(c2),
	                 ASTCompoundRegion(regions=[c1, c2], operation=RegionOperation.OR)):
		assert compound.uncertainty is None
	with pytest.raises(TypeError):
		ASTCompoundRegion(regions=[c1, c2], operation=RegionOperation.OR, uncertainty=1 * u.arcsec)


def test_T2_component_uncertainties_govern_compound_overlap():
	''' T2/X6: the components' uncertainties, not the compound's, decide overlap '''
	def pair(uncertainty):
		a = ASTCircle(center=[10, 20], radius=1.0, uncertainty=uncertainty)
		b = ASTCircle(center=[11, 20], radius=1.0, uncertainty=uncertainty)
		shifted_a = ASTCircle(center=[10.005, 20], radius=1.0, uncertainty=uncertainty)
		shifted_b = ASTCircle(center=[11.005, 20], radius=1.0, uncertainty=uncertainty)
		return (a | b), (shifted_a | shifted_b)

	coarse, coarse_shifted = pair(0.05 * u.deg)
	assert coarse.overlapType(coarse_shifted) == OverlapType.IDENTICAL
	default, default_shifted = pair(None)
	assert default.overlapType(default_shifted) == OverlapType.PARTIAL


# ===========================================================================
# T3 — mutation and liveness (§4.1 / D28)
# ===========================================================================

@pytest.mark.parametrize("operator", ["|", "&", "^", "-"])
def test_T3_operators_never_mutate_operands(c1, c2, operator):
	''' T3: both operands survive every operator untouched '''
	pristine_1, pristine_2 = c1.copy(), c2.copy()
	{"|": c1 | c2, "&": c1 & c2, "^": c1 ^ c2, "-": c1 - c2}[operator]
	assert c1.overlapType(pristine_1) == OverlapType.IDENTICAL
	assert c2.overlapType(pristine_2) == OverlapType.IDENTICAL
	assert c1.isNegated is False and c2.isNegated is False


def test_T3_invert_leaves_the_source_alone(c1):
	''' T3: ~a is a negated COPY '''
	negated = ~c1
	assert negated.isNegated is True
	assert c1.isNegated is False
	assert type(negated) is ASTCircle # not a compound


def test_T3_invert_carries_python_side_state(c1):
	'''
	T3: ~a preserves .wcs and _uncertainty through ASTObject.copy(). A future
	copy() that stops carrying Python-side attributes fails HERE.
	'''
	marker = object()
	c1.wcs = marker
	negated = ~c1
	assert negated.wcs is marker
	assert negated._uncertainty is c1._uncertainty


def test_T3_components_and_flattened_are_copies(c1, c2):
	''' T3/X9: mutating a returned child must never reach the parent '''
	compound = c1 | c2
	before = _membership(compound)
	compound.components[0].negate()
	compound.flattened()[0].negate()
	assert _membership(compound) == before

	# ...while raw decompose() children ARE live: a pyast change to copy
	# semantics would make this companion assertion fail, and it is the reason
	# 'components' copies at all
	raw_child = compound.astObject.decompose()[0]
	raw_child.negate()
	assert _membership(compound) != before


# ===========================================================================
# T4 — frame mixing (§2.1)
# ===========================================================================

def test_T4_galactic_and_icrs_combine_honestly(c1):
	''' T4: two sky systems map honestly; membership is right in both systems' terms '''
	galactic = ASTCircle(frame=ASTSkyFrame(system="GALACTIC"), center=[120, 30], radius=1.0)
	union = c1 | galactic
	assert union.pointInRegion([10, 20]) is True                       # c1's centre, ICRS
	assert union.pointInRegion(SkyCoord(l=120 * u.deg, b=30 * u.deg, frame="galactic")) is True


@pytest.mark.parametrize("reflected", [False, True], ids=["direct", "reflected"])
def test_T4_result_frame_is_the_first_written_operand(c1, reflected):
	''' T4: the result's System is the first-WRITTEN operand's, both orders '''
	galactic = ASTCircle(frame=ASTSkyFrame(system="GALACTIC"), center=[120, 30], radius=1.0)
	if reflected:
		icrs_first = c1.astObject | galactic
		galactic_first = galactic.astObject | c1
	else:
		icrs_first = c1 | galactic
		galactic_first = galactic | c1
	assert icrs_first.frame().system == "ICRS"
	assert galactic_first.frame().system == "GALACTIC"


# ===========================================================================
# T5 — the radian-trap frame gate (§2.2 / D24)
# ===========================================================================

def _all_construction_paths(first, second):
	''' every public way to build a compound from two operands '''
	return [
		("|", lambda: first | second),
		("&", lambda: first & second),
		("^", lambda: first ^ second),
		("-", lambda: first - second),
		("union", lambda: first.union(second)),
		("intersection", lambda: first.intersection(second)),
		("difference", lambda: first.difference(second)),
		("symmetricDifference", lambda: first.symmetricDifference(second)),
		("ctor/OR", lambda: ASTCompoundRegion(regions=[first, second], operation=RegionOperation.OR)),
		("ctor/AND", lambda: ASTCompoundRegion(regions=[first, second], operation=RegionOperation.AND)),
		("ctor/XOR", lambda: ASTCompoundRegion(regions=[first, second], operation=RegionOperation.XOR)),
	]


def test_T5_sky_x_basic_is_refused_on_every_path(c1, basic_circle):
	''' T5: the silent radian-map trap is gated on every construction path '''
	for name, build in _all_construction_paths(c1, basic_circle):
		with pytest.raises(CoordinateSystemsCouldNotBeMapped, match="RADIANS"):
			build()
	# ...and in the other operand order
	for name, build in _all_construction_paths(basic_circle, c1):
		with pytest.raises(CoordinateSystemsCouldNotBeMapped):
			build()


def test_T5_naxes_mismatch_is_refused_on_every_path(basic_circle):
	''' T5: differing axis counts are refused with the same taxonomy '''
	three_d = ASTCircle(frame=CornishFrame(naxes=3), center=[1, 1, 1], radius=1.0)
	for name, build in _all_construction_paths(basic_circle, three_d):
		with pytest.raises(CoordinateSystemsCouldNotBeMapped):
			build()


def test_T5_raw_ast_still_accepts_the_mixed_pair(c1, basic_circle):
	'''
	T5 behavior pin: raw AST still CONSTRUCTS the sky x basic compound and still
	reports overlap 1 (NONE) rather than 0 (NO_FRAME_MAPPING). An upstream fix
	must be noticed here rather than silently making the gate redundant.
	'''
	mixed = Ast.CmpRegion(c1.astObject, basic_circle.astObject, int(RegionOperation.OR))
	assert mixed is not None
	assert c1.astObject.overlap(basic_circle.astObject) == 1


def test_T5_raw_ast_does_catch_genuine_mismatches(c1, basic_circle):
	''' T5 behavior pin: the trap is exclusive to the same-naxes sky/basic mix '''
	three_d_sky_mismatch = Ast.Circle(Ast.Frame(3), 1, [1.0, 1.0, 1.0], [1.0])
	with pytest.raises(Ast.AstError):
		Ast.CmpRegion(c1.astObject, three_d_sky_mismatch, int(RegionOperation.OR))
	assert c1.astObject.overlap(three_d_sky_mismatch) == 0
	with pytest.raises(Ast.AstError):
		Ast.CmpRegion(basic_circle.astObject, three_d_sky_mismatch, int(RegionOperation.OR))
	assert basic_circle.astObject.overlap(three_d_sky_mismatch) == 0


def test_T5_overlapType_answers_the_mixed_pair_without_ast(c1, basic_circle):
	''' T5: overlapType is the honest non-raising API — it must not relay AST's NONE '''
	assert c1.overlapType(basic_circle) == OverlapType.NO_FRAME_MAPPING
	assert basic_circle.overlapType(c1) == OverlapType.NO_FRAME_MAPPING
	with pytest.raises(CoordinateSystemsCouldNotBeMapped):
		c1.overlaps(basic_circle)


def _domain_pair():
	pixel = ASTCircle(frame=CornishFrame(ast_object=Ast.Frame(2, "Domain=PIXEL")),
	                  center=[50, 50], radius=10.0)
	grid = ASTCircle(frame=CornishFrame(ast_object=Ast.Frame(2, "Domain=GRID")),
	                 center=[50, 50], radius=10.0)
	return pixel, grid


def test_T5_gate_passing_but_ast_refused_is_chained():
	'''
	T5/X30: equal-naxes basic frames with different Domains pass the cornish gate
	(Domain is AST's business) but AST refuses them. That escape must arrive as
	CoordinateSystemsCouldNotBeMapped with the Ast error chained — never a raw
	AstError.
	'''
	pixel, grid = _domain_pair()
	for name, build in _all_construction_paths(pixel, grid):
		with pytest.raises(CoordinateSystemsCouldNotBeMapped) as excinfo:
			build()
		assert isinstance(excinfo.value.__cause__, Ast.AstError), name
	# raw AST is honest about this pair
	assert pixel.astObject.overlap(grid.astObject) == 0


@pytest.mark.parametrize("method", ["union", "intersection"], ids=["union", "intersection"])
def test_T5_ast_refusal_escaping_at_a_later_fold_level(method):
	'''
	T5: three operands with the odd one LAST — the fold pairs the first two, then
	the mismatched survivor rides up and fails at the SECOND fold level, later
	than the gate loop that let it through. Still chained, never a raw AstError.
	'''
	pixel, grid = _domain_pair()
	more_pixel = ASTCircle(frame=CornishFrame(ast_object=Ast.Frame(2, "Domain=PIXEL")),
	                       center=[60, 50], radius=10.0)
	with pytest.raises(CoordinateSystemsCouldNotBeMapped) as excinfo:
		getattr(pixel, method)(more_pixel, grid)
	assert isinstance(excinfo.value.__cause__, Ast.AstError)


# ===========================================================================
# T8 — n-ary operations and tree shape (§3)
# ===========================================================================

def _tree_depth(ast_region) -> int:
	'''
	Maximum decompose() depth, LEAF-INCLUSIVE: the root counts as depth 1 and
	leaves are counted, so a balanced fold of n operands measures
	ceil(log2 n) + 1 for EVERY n, powers of two included. (The bare ceil(log2 n)
	is the edge count under a different convention; mixing the two is a known
	way to write a wrong assertion here.)
	'''
	deepest = 0
	stack = [(ast_region, 1)]
	while stack:
		node, depth = stack.pop()
		deepest = max(deepest, depth)
		a, b, *_ = node.decompose()
		if b is not None:
			stack.append((a, depth + 1))
			stack.append((b, depth + 1))
	return deepest


def _grid_of_boxes(n:int):
	''' n non-overlapping 0.4 deg boxes along a declination row '''
	return [ASTBox.fromCentreAndCorner(frame=ASTICRSFrame(),
	                                   centre=[10 + 1.5 * i, 20], corner=[10 + 1.5 * i + 0.2, 20.2])
	        for i in range(n)]


def test_T8_64_box_union_is_balanced():
	''' T8: a 64-operand union folds to depth ceil(log2 64) + 1 == 7 '''
	boxes = _grid_of_boxes(64)
	union = boxes[0].union(*boxes[1:])
	assert _tree_depth(union.astObject) == 7
	assert len(union.flattened()) == 64


def test_T8_membership_matches_any_of_the_operands():
	''' T8: the union's membership is exactly "any operand contains the point" '''
	boxes = _grid_of_boxes(16)
	union = boxes[0].union(*boxes[1:])
	for ra in np.linspace(9.0, 35.0, 60):
		for dec in (19.9, 20.0, 20.1):
			point = [float(ra), float(dec)]
			assert union.pointInRegion(point) == any(b.pointInRegion(point) for b in boxes)


def test_T8_union_matches_the_equivalent_moc():
	''' T8: the compound and a MOC built from the same pieces agree '''
	boxes = _grid_of_boxes(8)
	union = boxes[0].union(*boxes[1:])
	moc = ASTMoc.fromRegions(boxes, max_order=12)
	for ra in np.linspace(9.0, 22.0, 40):
		point = [float(ra), 20.0]
		assert union.pointInRegion(point) == moc.pointInRegion(point)


@pytest.mark.parametrize("n", [3, 5, 7], ids=["3", "5", "7"])
def test_T8_odd_operand_counts_fold_correctly(n):
	''' T8: the odd leftover rides up a level without being dropped or duplicated '''
	boxes = _grid_of_boxes(n)
	union = boxes[0].union(*boxes[1:])
	assert len(union.flattened()) == n
	for box in boxes:
		assert union.pointInRegion(list(np.asarray(box.points[0], dtype=float)))


@pytest.mark.parametrize("method", ["union", "intersection"])
def test_T8_zero_operands_raise_naming_the_method(c1, method):
	''' T8: each method's zero-operand message names ITSELF '''
	with pytest.raises(ValueError) as excinfo:
		getattr(c1, method)()
	assert f"{method}() needs at least one other region" in str(excinfo.value)


def test_T8_ctor_uses_the_balanced_fold(c1):
	''' T8/Δ4: the constructor's tree shape is balanced too, not a left fold '''
	boxes = _grid_of_boxes(8)
	compound = ASTCompoundRegion(regions=boxes, operation=RegionOperation.OR)
	assert _tree_depth(compound.astObject) == 4 # ceil(log2 8) + 1


def test_T8_ctor_xor_matches_the_operator_and_native_forms(c1, c2):
	''' T8/Δ5: the ctor's XOR arm composes exactly as `a ^ b` does '''
	from_ctor = ASTCompoundRegion(regions=[c1, c2], operation=RegionOperation.XOR)
	native = Ast.CmpRegion(c1.astObject, c2.astObject, int(RegionOperation.XOR))
	assert from_ctor.overlapType(c1 ^ c2) == OverlapType.IDENTICAL
	assert from_ctor.overlapType(native) == OverlapType.IDENTICAL
	# AST recognizes the (a & ~b) | (~a & b) pattern and stores it as a native
	# XOR node, so .operation reads XOR for cornish-built symmetric differences
	# too (verified 2026-09-03; SPEC-03A §2.7's "reads OR" claim was wrong and is
	# corrected in the spec)
	assert from_ctor.operation is RegionOperation.XOR
	assert (c1 ^ c2).operation is RegionOperation.XOR


def test_T8_ctor_xor_refuses_more_than_two_regions(c1, c2, far):
	''' T8/Δ5: n-ary XOR chains are refused rather than silently left-folded '''
	with pytest.raises(ValueError) as excinfo:
		ASTCompoundRegion(regions=[c1, c2, far], operation=RegionOperation.XOR)
	assert "exactly 2 regions" in str(excinfo.value)


def test_T8_wcs_unanimous_or_nothing(c1, c2):
	''' T8/§2.3: one origin carries; conflicting origins give None, never a guess '''
	W, W2 = object(), object()
	c1.wcs = W
	c2.wcs = None
	assert (c1 | c2).wcs is W
	assert ASTCompoundRegion(regions=[c1, c2], operation=RegionOperation.OR).wcs is W

	c2.wcs = W2
	assert (c1 | c2).wcs is None
	assert ASTCompoundRegion(regions=[c1, c2], operation=RegionOperation.OR).wcs is None

	c2.wcs = W # the same object, not merely equal
	assert (c1 | c2).wcs is W


def test_T8_wcs_is_evaluated_once_over_the_flat_list(far):
	'''
	T8/§2.3: the n >= 3 counterexample. Re-deriving the rule pairwise inside the
	fold gives (W, W2) -> None, then (None, W) -> W, silently resurrecting one of
	two conflicting origins.
	'''
	W, W2 = object(), object()
	a, b, c = _grid_of_boxes(3)
	a.wcs, b.wcs, c.wcs = W, W2, W
	assert a.union(b, c).wcs is None
	assert ASTCompoundRegion(regions=[a, b, c], operation=RegionOperation.OR).wcs is None

	a.wcs, b.wcs, c.wcs = None, W, None
	assert a.union(b, c).wcs is W
	assert ASTCompoundRegion(regions=[a, b, c], operation=RegionOperation.OR).wcs is W


def test_T8_wcs_mixed_raw_and_cornish_operands(c1, c2):
	''' T8/§2.3: raw operands contribute nothing — and never an AttributeError '''
	W = object()
	c1.wcs = W
	assert (c1 | c2.astObject).wcs is W
	assert (c2.astObject | c1).wcs is W
	assert ASTCompoundRegion(regions=[c2.astObject, c1], operation=RegionOperation.OR).wcs is W
	assert c1.union(c2.astObject).wcs is W


def test_T8_intermediate_compounds_carry_no_wcs():
	''' T8/§2.3: only the FINAL compound is given the collected .wcs '''
	W = object()
	a, b, c, d = _grid_of_boxes(4)
	for region in (a, b, c, d):
		region.wcs = W
	union = a.union(b, c, d)
	assert union.wcs is W
	assert all(child.wcs is None for child in union.components)


# ===========================================================================
# T11 — performance regression on the shape-sensitive operations (§3.3)
# ===========================================================================

def _best_of(callable_, repeats:int = 3) -> float:
	import time
	best = float("inf")
	for _ in range(repeats):
		start = time.perf_counter()
		callable_()
		best = min(best, time.perf_counter() - start)
	return best


def test_T11_balanced_fold_beats_a_left_fold():
	'''
	T11: the two SHAPE-SENSITIVE operations — construction and overlap — must be
	comfortably faster on the balanced tree. §3.3 measured 5x and 18x at n = 100;
	the 0.5 threshold is generous slack for a loaded CI machine. pointinregion is
	deliberately NOT the metric: it is shape-INsensitive (O(leaf count)), so it
	cannot distinguish the trees at all — asserted below as a pin of that finding.
	'''
	boxes = _grid_of_boxes(128)
	probe = ASTCircle(center=[10, 20], radius=0.05)

	def build_balanced():
		return boxes[0].union(*boxes[1:])

	def build_left():
		result = boxes[0].astObject
		for box in boxes[1:]:
			result = Ast.CmpRegion(result, box.astObject, int(RegionOperation.OR))
		return result

	balanced_build = _best_of(build_balanced)
	left_build = _best_of(build_left)
	assert balanced_build < 0.5 * left_build, (balanced_build, left_build)

	balanced, left = build_balanced().astObject, build_left()
	balanced_overlap = _best_of(lambda: balanced.overlap(probe.astObject))
	left_overlap = _best_of(lambda: left.overlap(probe.astObject))
	assert balanced_overlap < 0.5 * left_overlap, (balanced_overlap, left_overlap)

	# shape-insensitivity of pointinregion, pinned
	point = [10.0, 20.0]
	balanced_point = _best_of(lambda: balanced.pointinregion(np.radians(point)), repeats=5)
	left_point = _best_of(lambda: left.pointinregion(np.radians(point)), repeats=5)
	assert 1 / 3 < (balanced_point / left_point) < 3, (balanced_point, left_point)


# ===========================================================================
# T12 — dilation and scaling (§2.6 / D5)
# ===========================================================================

def test_T12_dilatedBy_sky(c1):
	''' T12: Quantity and bare-degree dilation, positive and negative '''
	assert c1.dilatedBy(0.5).radius.to_value(u.deg) == pytest.approx(1.5)
	assert c1.dilatedBy(30 * u.arcmin).radius.to_value(u.deg) == pytest.approx(1.5)
	assert c1.dilatedBy(-0.5).radius.to_value(u.deg) == pytest.approx(0.5)
	assert c1.radius.to_value(u.deg) == pytest.approx(1.0) # untouched


def test_T12_dilatedBy_basic(basic_circle):
	''' T12: bare numbers on a basic frame; a Quantity there is a ValueError '''
	assert basic_circle.dilatedBy(5).radius == pytest.approx(15.0)
	with pytest.raises(ValueError):
		basic_circle.dilatedBy(5 * u.deg)


def test_T12_dilatedBy_invalid(c1):
	''' T12: shrinking past zero is a ValueError naming both radii; a bool is a TypeError '''
	with pytest.raises(ValueError) as excinfo:
		c1.dilatedBy(-2.0)
	message = str(excinfo.value)
	assert "radius 1 deg" in message and "radius of -1 deg" in message # both radii named
	with pytest.raises(ValueError):
		c1.dilatedBy(-1.5 * u.deg)
	with pytest.raises(TypeError):
		c1.dilatedBy(True)
	with pytest.raises(TypeError):
		c1.dilatedBy(c1)


def test_T12_scaledBy(c1):
	''' T12: scaling contracts '''
	assert c1.scaledBy(2).radius.to_value(u.deg) == pytest.approx(2.0)
	assert (~c1).scaledBy(1).isNegated and (~c1).dilatedBy(0).isNegated # negation survives a rebuild
	wrapped = ASTCircle(ast_object=c1.astObject)   # uncertainty unreadable: rebuilding would drop it
	for rebuild in (lambda: wrapped.scaledBy(2), lambda: wrapped.dilatedBy(1)):
		with pytest.raises(cornish.exc.UncertaintyUnknown):
			rebuild()
	with pytest.raises(TypeError):
		c1.scaledBy(True)
	with pytest.raises(TypeError):
		c1.scaledBy(2 * u.deg)
	for bad in (0, -1, float("inf"), float("nan")):
		with pytest.raises(ValueError):
			c1.scaledBy(bad)


def test_T12_operators_delegate(c1):
	''' T12: `+`, `*` and `/` are sugar for the named methods '''
	assert (c1 + 0.5).overlapType(c1.dilatedBy(0.5)) == OverlapType.IDENTICAL
	assert (c1 * 2).overlapType(c1.scaledBy(2)) == OverlapType.IDENTICAL
	assert (c1 / 2).overlapType(c1.scaledBy(0.5)) == OverlapType.IDENTICAL


def test_T12_plus_message_scope(c1, c2):
	'''
	T12: only the `+`/region branch adopts the removal text — a user who typed
	`circle * region` must not be lectured about `+`.
	'''
	from cornish.region.region import _PLUS_REMOVED_MSG
	with pytest.raises(TypeError) as plus:
		c1 + c2
	assert str(plus.value) == _PLUS_REMOVED_MSG
	with pytest.raises(TypeError) as times:
		c1 * c2
	assert "scale a circle" in str(times.value)
	assert "'+'" not in str(times.value)


def test_T12_no_radd_dilation(c1):
	''' T12: `5 + circle` raises — sugar is not owed commutativity (deliberate) '''
	from cornish.region.region import _PLUS_REMOVED_MSG
	with pytest.raises(TypeError) as excinfo:
		5 + c1
	assert str(excinfo.value) == _PLUS_REMOVED_MSG


@pytest.mark.parametrize("uncertainty,expect_unc_block", [
	("omitted", True),   # DEFAULT_UNCERTAINTY sentinel -> 1 arcsec materialized
	(None, False),       # explicit opt-out stays an opt-out
	(0.02 * u.deg, True),
], ids=["omitted", "explicit-None", "explicit-value"])
def test_T12_uncertainty_fidelity_all_three_states(uncertainty, expect_unc_block):
	''' T12/D15: dilation must not silently change which of the three states applies '''
	from cornish.region.region import DEFAULT_UNCERTAINTY
	if uncertainty == "omitted":
		circle = ASTCircle(center=[10, 20], radius=1.0)
		expected = DEFAULT_UNCERTAINTY
	else:
		circle = ASTCircle(center=[10, 20], radius=1.0, uncertainty=uncertainty)
		expected = uncertainty

	for grown in (circle.dilatedBy(0.5), circle.scaledBy(2.0)):
		# identity, not equality: the DEFAULT_UNCERTAINTY sentinel must pass
		# through as itself, or "omitted" silently becomes "explicitly 1 arcsec"
		assert grown._uncertainty is expected
		# and the AST object must actually carry (or not carry) an Unc block —
		# a faithful Python-side value over a wrong AST object is the SPEC-04
		# bug this pins against
		assert ("Unc =" in str(grown.astObject)) is expect_unc_block


def test_T12_wcs_carried_by_both_methods(c1):
	''' T12/§2.3: single-parent operations preserve provenance '''
	W = object()
	c1.wcs = W
	assert c1.dilatedBy(0.1).wcs is W
	assert c1.scaledBy(1.1).wcs is W
	assert (c1 + 0.1).wcs is W
	assert (c1 * 1.1).wcs is W
	assert (c1 / 1.1).wcs is W


# ===========================================================================
# T7 — introspection (§4.1, §4.2, §4.5)
# ===========================================================================

def test_T7_operation_reads_the_dumped_operator(c1, c2):
	''' T7: AND and OR through the dump-value route '''
	assert (c1 & c2).operation is RegionOperation.AND
	assert (c1 | c2).operation is RegionOperation.OR


def test_T7_operator_weld_to_ast_constants():
	''' T7: the three-value weld — cornish's enum IS AST's numbering '''
	assert (int(RegionOperation.AND), int(RegionOperation.OR), int(RegionOperation.XOR)) == (1, 2, 3)
	assert (Ast.AND, Ast.OR, Ast.XOR) == (1, 2, 3)


def test_T7_components_of_a_nested_tree(c1, c2, far):
	''' T7: the children of an n-ary union are themselves compounds '''
	union = c1.union(c2, far, ASTCircle(center=[41, 20], radius=1.0))
	left, right = union.components
	assert isinstance(left, ASTCompoundRegion) and isinstance(right, ASTCompoundRegion)
	assert len(union.components) == 2


def test_T7_flattened_left_to_right_order():
	''' T7: 64 leaves, in written order '''
	circles = [ASTCircle(center=[10 + 3.0 * i, 20], radius=1.0) for i in range(64)]
	union = circles[0].union(*circles[1:])
	leaves = union.flattened()
	assert len(leaves) == 64
	centres = [leaf.centre[0] for leaf in leaves]
	assert centres == sorted(centres) # left-to-right


def test_T7_flattened_survives_a_deep_foreign_left_fold(c1):
	''' T7: a 1000-deep foreign left fold must not hit the recursion limit '''
	node = c1.astObject
	for i in range(1000):
		node = Ast.CmpRegion(node, ASTCircle(center=[10, 20 + 0.0], radius=1.0).astObject,
		                     int(RegionOperation.OR))
	compound = ASTCompoundRegion(ast_object=node)
	assert len(compound.flattened()) == 1001


def test_T7_leaf_decompose_weld(c1):
	'''
	T7/X21: flattened()'s class-free leaf test rests on two AST facts — a leaf's
	decompose() second element is None, and its first is a LIVE pointer to the
	region itself. Pin both so a pyast change is noticed.
	'''
	# every one of these contains (10, 20) in its INTERIOR — a boundary point
	# stays a member under negation (Closed), so it would not show the flip
	for region in (c1,
	               ASTBox.fromCentreAndCorner(frame=ASTICRSFrame(), centre=[10, 20], corner=[11, 21]),
	               c1.toPolygon(npoints=20), c1.toMoc(max_order=6)):
		first, second, *_ = region.astObject.decompose()
		assert second is None, region.astObject.Class
		before = region.pointInRegion([10, 20])
		first.negate()
		assert region.pointInRegion([10, 20]) != before # live, not a copy
		first.negate()


def test_T7_xor_components_are_the_internal_composition(c1, c2):
	''' T7/§2.7: a symmetric difference decomposes to (a & ~b) and (~a & b) '''
	left, right = (c1 ^ c2).components
	assert isinstance(left, ASTCompoundRegion) and isinstance(right, ASTCompoundRegion)
	assert left.operation is RegionOperation.AND and right.operation is RegionOperation.AND
	# ...and identically so for a foreign native-XOR compound
	native = ASTCompoundRegion(ast_object=Ast.CmpRegion(c1.astObject, c2.astObject,
	                                                    int(RegionOperation.XOR)))
	assert [type(child) for child in native.components] == [ASTCompoundRegion, ASTCompoundRegion]


def test_T7_simplified_collapses_classes(c1):
	''' T7/§4.5: a union of a circle with itself simplifies back to a Circle '''
	W = object()
	c1.wcs = W
	union = c1 | c1.copy()
	union.wcs = W
	simplified = union.simplified()
	assert type(simplified) is ASTCircle
	assert simplified.wcs is W
	assert type(union) is ASTCompoundRegion # self untouched


def test_T7_simplified_preserves_negation_honestly(c1):
	''' T7/X29: AST's simplify() is NOT in the negation-blind family '''
	simplified = (~c1).simplified()
	assert simplified.isNegated is True
	assert simplified.pointInRegion([10, 20]) is False
	assert simplified.pointInRegion([40, 40]) is True


# ===========================================================================
# T9 — toPolygon, bounds, and the negation/emptiness guards (§4.3, §4.4, §4.6)
# ===========================================================================

def _agreement(region, polygon, ra_range, dec_range, n:int = 40) -> float:
	agree = total = 0
	for ra in np.linspace(*ra_range, n):
		for dec in np.linspace(*dec_range, n):
			point = [float(ra), float(dec)]
			total += 1
			agree += (region.pointInRegion(point) == polygon.pointInRegion(point))
	return agree / total


def test_T9_two_circle_union_polygonizes(c1, c2):
	''' T9: the basic case, at high membership agreement over a dense grid '''
	polygon = (c1 | c2).toPolygon(npoints=200)
	assert isinstance(polygon, ASTPolygon)
	assert _agreement(c1 | c2, polygon, (7, 15), (17, 23)) >= 0.999


@pytest.mark.parametrize("count", [3, 5], ids=["3-circle", "5-circle"])
def test_T9_multi_seam_chain_polygonizes(count):
	''' T9: the multi-arc chaining regime the two-operand cases never reach '''
	circles = [ASTCircle(center=[10 + i, 20], radius=1.0) for i in range(count)]
	chain = circles[0].union(*circles[1:])
	polygon = chain.toPolygon(npoints=200)
	assert _agreement(chain, polygon, (6, 10 + count + 2), (15, 25)) >= 0.999


def test_T9_lens_polygonizes(c1, c2):
	''' T9: an intersection is a single loop too '''
	lens = c1 & c2
	assert _agreement(lens, lens.toPolygon(npoints=200), (7, 15), (17, 23)) >= 0.999


def test_T9_size_heterogeneous_union_does_not_false_trip():
	''' T9: two legitimate spacing regimes — the LOCAL median rule '''
	big = ASTCircle(center=[10, 20], radius=2.0)
	small = ASTCircle(center=[11.5, 20], radius=0.1)
	union = big | small
	assert _agreement(union, union.toPolygon(npoints=200), (6, 16), (14, 26)) >= 0.999


def test_T9_polar_component_has_no_spurious_seams():
	'''
	T9/X23: a polar circle's mesh longitudes span the full 0..360 deg range, so a
	planar gap metric would shred its arc into spurious seams. The geodesic
	metric must not.
	'''
	polar = ASTCircle(center=[0, 89.5], radius=0.5) | ASTCircle(center=[90, 89.6], radius=0.5)
	polygon = polar.toPolygon(npoints=200)
	assert polygon.pointInRegion([0, 89.5]) is True
	assert polygon.pointInRegion([0, 80.0]) is False


@pytest.mark.parametrize("build,description", [
	(lambda a, b, far: a | far, "disjoint union"),
	(lambda a, b, far: a - ASTCircle(center=[10.2, 20], radius=0.3), "difference leaving a hole"),
	(lambda a, b, far: a ^ b, "symmetric difference (pinched lunes)"),
	(lambda a, b, far: a | ASTCircle(center=[12.2, 20], radius=1.0), "near-tangent disjoint pair"),
], ids=["disjoint", "hole", "symmetric-difference", "near-tangent"])
def test_T9_unrepresentable_boundaries_raise(c1, c2, far, build, description):
	''' T9: a polygon cannot represent these, and none is silently invented '''
	with pytest.raises(RegionNotConnected):
		build(c1, c2, far).toPolygon(npoints=200)


def test_T9_barely_overlapping_circles_polygonize_through_their_notches(c1):
	''' T9: circles overlapping by ~0.1 deg at dec 20 are connected; their union's acute notches are not pinches '''
	union = c1 | ASTCircle(center=[12.001, 20], radius=1.0)
	polygon = union.toPolygon(npoints=400)
	assert polygon.pointInRegion([10, 20]) is True
	assert polygon.pointInRegion([12.001, 20]) is True
	assert polygon.pointInRegion([11, 20]) is True       # the waist
	assert polygon.pointInRegion([11, 21.5]) is False    # above the notch


@pytest.mark.parametrize("npoints", [100, 400, 1000])
def test_T9_crescent_polygonizes_through_its_acute_tips(npoints):
	''' T9: the tips of a connected crescent are cusps, not pinches: the polygon is the crescent '''
	crescent = ASTCircle(center=[10, 10], radius=2) - ASTCircle(center=[11, 10], radius=2)
	polygon = crescent.toPolygon(npoints=npoints)
	assert polygon.pointInRegion([8.5, 10]) is True      # in the crescent
	assert polygon.pointInRegion([11, 10]) is False      # in the removed circle
	assert polygon.pointInRegion([14, 10]) is False      # outside both


def test_T9_huge_sky_box_polygon():
	'''
	A sky box far wider than a hemisphere has a polygon once its parallels have
	vertices; with a tolerance too coarse for that it raises, never returning another region.
	'''
	box = ASTBox.fromCorners(frame=ASTICRSFrame(), corners=[[0, -80], [200, 80]])
	polygon = box.toPolygon()
	for point in ([100, 0], [199, 79], [1, -79], [280, 0], [100, 81], [201, 0]):
		assert polygon.containsPoint(point) == box.containsPoint(point)
	assert polygon.area.to_value(u.deg**2) == pytest.approx(box.area.to_value(u.deg**2), rel=1e-6)
	with pytest.raises(ValueError, match="reproduces this region"):
		box.toPolygon(maxerr=60*u.deg)


@pytest.mark.parametrize("first,second,expected_lon", [
	([0, 0], [0.1, 0], (355.0, 5.1)),
	([359, 0], [1, 0], (354.0, 6.0)),
], ids=["on-the-meridian", "either-side"])
def test_T9_union_bounds_straddling_ra_zero(first, second, expected_lon):
	''' T9: a non-negated union across RA=0 gets wrap-aware bounds (AST's own box for it does not enclose it) '''
	union = ASTCircle(center=first, radius=5) | ASTCircle(center=second, radius=5)
	lower, upper = (np.asarray(x, dtype=float) for x in union.bounds)
	assert lower[0] == pytest.approx(expected_lon[0], abs=0.01)
	assert upper[0] == pytest.approx(expected_lon[1], abs=0.01)
	assert lower[1] == pytest.approx(-5.0, abs=0.01)
	assert upper[1] == pytest.approx(5.0, abs=0.01)


def test_T9_union_bounds_cover_a_sliver_that_asts_own_box_misses():
	''' T9: AST's box for this union passes the escape probes yet leaves out [0.03, 60] and [359.95, 60] '''
	union = ASTCircle(center=[355, 0], radius=3) | ASTCircle(center=[5, 60], radius=3)
	assert union.pointInRegion([0.03, 60]) and union.pointInRegion([359.95, 60])
	lower, upper = (np.asarray(x, dtype=float) for x in union.bounds)
	assert lower[0] == pytest.approx(352.0, abs=0.01)
	assert upper[0] > 7.0 and upper[0] < 20.0       # reaches the lat-60 circle's east edge, wrapping through 0
	assert lower[1] == pytest.approx(-3.0, abs=0.01)
	assert upper[1] == pytest.approx(63.0, abs=0.01)


@pytest.mark.parametrize("first,second", [([0, 0], [0.1, 0]), ([359, 0], [1, 0]),
                                          ([355, 0], [5, 60])])
def test_T9_union_bounding_box_straddling_ra_zero_contains_the_union(first, second):
	''' T9: boundingBox of a union across RA=0 is the wrap-aware box, never the complementary one '''
	union = ASTCircle(center=first, radius=3) | ASTCircle(center=second, radius=3)
	box = union.boundingBox()
	for centre in (first, second):
		assert box.pointInRegion(centre) is True
	assert box.pointInRegion([180.0, 0.0]) is False


def _single_regions_across_ra_zero():
	''' one region of every type that can straddle RA=0, each around lon 0.5 and inside lon 358..3 '''
	frame = ASTICRSFrame()
	return {
		"circle": ASTCircle(center=[0.5, 0], radius=2.5),
		"polygon": ASTPolygon(frame=frame, points=[[358, -3], [358, 3], [3, 3], [3, -3]]),
		"box": ASTBox.fromCentreAndCorner(frame=frame, centre=[0.5, 0], corner=[3, 3]),
	}


@pytest.mark.parametrize("kind", ["circle", "polygon", "box"])
def test_T9_single_region_bounding_box_straddling_ra_zero_contains_the_region(kind):
	'''
	A single region across RA=0 is boxed by the box that contains it, never the
	complementary one. Geometry: every region here lies inside lon 358..3
	and contains (0.5, 0), (359, 1) and (2, -1); (180, 0) and (100, 0)
	are far outside it.
	'''
	region = _single_regions_across_ra_zero()[kind]
	for inside in ([0.5, 0], [359, 1], [2, -1]):
		assert region.pointInRegion(inside) is True
	box = region.boundingBox()
	for inside in ([0.5, 0], [359, 1], [2, -1]):
		assert box.pointInRegion(inside) is True
	for outside in ([180, 0], [100, 0], [270, 0]):
		assert box.pointInRegion(outside) is False
	# the box is the wrap-aware sliver, about 5-7 degrees wide, not the 350 degree complement
	lower, upper = (np.asarray(x, dtype=float) for x in box.bounds)
	assert (upper[0] - lower[0]) % 360.0 < 10.0


def test_T9_single_region_bounding_box_off_ra_zero_is_the_plain_box():
	''' a region that does not cross RA=0 keeps its plain box: lon 97..103 for a 3 degree circle at (100, 0) '''
	box = ASTCircle(center=[100, 0], radius=3).boundingBox()
	assert box.pointInRegion([100, 0]) is True
	assert box.pointInRegion([0, 0]) is False
	lower, upper = (np.asarray(x, dtype=float) for x in box.bounds)
	assert lower[0] == pytest.approx(97.0, abs=0.01)
	assert upper[0] == pytest.approx(103.0, abs=0.01)


@pytest.mark.parametrize("corners", [[[10, 0], [10, 5]], [[10, -1], [10, 5]], [[10, 0], [10, 90]], [[10, -90], [10, 0]]])
def test_T9_zero_width_meridian_box_keeps_its_bounding_box(corners):
	''' a box of zero longitude width, even one ending at a pole, is not "every longitude" (AST gives a polar cap 0..360): its box is itself '''
	box = ASTBox.fromCorners(frame=ASTICRSFrame(), corners=corners).boundingBox()
	lower, upper = (np.asarray(x, dtype=float) for x in box.bounds)
	assert lower[0] == pytest.approx(10.0) and upper[0] == pytest.approx(10.0)
	assert lower[1] == pytest.approx(corners[0][1]) and upper[1] == pytest.approx(corners[1][1])


def test_T9_bounding_box_of_a_latitude_first_sky_frame_uses_the_frames_axes():
	''' latitude on axis 1 and longitude on axis 2: lon 100..105 is no "every longitude" region, and its box holds it '''
	frame = Ast.SkyFrame()
	frame.permaxes([2, 1])
	region = ASTBox.fromCorners(frame=frame, corners=[[0, 100], [0, 105]])
	box = region.boundingBox()
	for inside in ([0, 102], [0, 100.5]):
		assert box.pointInRegion(inside) is True
	for outside in ([0, 200], [0, 50]):
		assert box.pointInRegion(outside) is False


def test_T9_single_region_covering_every_longitude_has_no_bounding_box():
	''' a circle holding the pole spans every longitude: bounds say so, boundingBox is loud (not a zero-width box) '''
	circle = ASTCircle(center=[10, 89], radius=3)
	lower, upper = (np.asarray(x, dtype=float) for x in circle.bounds)
	assert lower[0] == upper[0]
	with pytest.raises(ValueError, match="every longitude"):
		circle.boundingBox()


def test_T9_union_covering_every_longitude_bounds_but_has_no_bounding_box():
	''' T9: a polar union spans all longitudes: bounds say so, boundingBox is loud '''
	union = ASTCircle(center=[0, 89], radius=3) | ASTCircle(center=[3, 89], radius=3)
	lower, upper = (np.asarray(x, dtype=float) for x in union.bounds)
	assert lower[0] == upper[0]
	assert upper[1] == pytest.approx(90.0, abs=0.01)
	with pytest.raises(ValueError, match="every longitude"):
		union.boundingBox()


def test_T9_union_bounds_still_refuse_a_negated_member():
	''' T9: the wrap-aware path is for unions of members; a negated operand's bounds stay loud '''
	with pytest.raises(ValueError):
		(ASTCircle(center=[0, 0], radius=5) | ~ASTCircle(center=[0.1, 0], radius=5)).bounds


def test_T9_coarse_sampling_raises_rather_than_cutting(c1, c2):
	''' T9: too few points is a loud ValueError, never a silent waist cut '''
	union = c1 | c2
	for npoints in (8, 12, 20):
		with pytest.raises(ValueError) as excinfo:
			union.toPolygon(npoints=npoints)
		assert not isinstance(excinfo.value, RegionNotConnected)
		assert "npoints" in str(excinfo.value)


@pytest.mark.parametrize("build", [
	lambda a, b, far: a & far,          # disjoint AND — the disc-BAD class
	lambda a, b, far: a - far.copy() - a.copy(),
	lambda a, b, far: a - a.copy(),     # the finite-disc class
	lambda a, b, far: a ^ a.copy(),     # ...and its twin
], ids=["disjoint-and", "covering-difference", "a-minus-a", "a-xor-a"])
def test_T9_empty_compounds_raise_not_polygonize(c1, c2, far, build):
	'''
	T9: BOTH empty conduct classes. The finite-disc class is the dangerous one —
	it reports a plausible bounding disc and a full boundary mesh, and would
	otherwise polygonize into a circle with wrong membership everywhere.
	'''
	empty = build(c1, c2, far)
	with pytest.raises(ValueError) as excinfo:
		empty.toPolygon(npoints=200)
	assert not isinstance(excinfo.value, Ast.AstError)
	assert "empty" in str(excinfo.value)


def test_T9_empty_compound_meshes_raise_valueerror(c1, far):
	''' T9/§4.4: a raw Ast.BADIN/Ast.NPTIN never leaks from the mesh methods '''
	empty = c1 & far
	with pytest.raises(ValueError):
		empty.interiorPointMesh()
	finite_disc_empty = c1 ^ c1.copy()
	with pytest.raises(ValueError):
		finite_disc_empty.interiorPointMesh()


def test_T9_degenerate_disc_predicate():
	''' T9: the factored predicate, incl. the zero-radius arm that has no natural trigger '''
	from cornish.region.region import _degenerate_disc
	assert _degenerate_disc([0.1, 0.2], Ast.BAD) is True
	assert _degenerate_disc([Ast.BAD, 0.2], 0.5) is True
	assert _degenerate_disc([0.1, 0.2], float("nan")) is True
	assert _degenerate_disc([0.1, float("inf")], 0.5) is True
	assert _degenerate_disc([0.1, 0.2], 0.0) is True   # defence in depth
	assert _degenerate_disc([0.1, 0.2], 0.5) is False


@pytest.mark.parametrize("accessor", ["bounds", "boundingBox", "boundingCircle"])
def test_T9_negated_compound_bounds_raise(c1, c2, accessor):
	'''
	T9/X25: getregiondisc and getregionbounds ignore Negated entirely, so all
	three accessors would otherwise return the UN-negated region's bounds while
	the region covers the rest of the sky.
	'''
	negated = ~(c1 | c2)
	with pytest.raises(ValueError):
		getattr(negated, accessor)() if accessor != "bounds" else negated.bounds


@pytest.mark.parametrize("accessor", ["bounds", "boundingBox", "boundingCircle"])
def test_T9_negated_leaf_bounds_raise(c1, accessor):
	''' T9: including a negated leaf, where boundingCircle dispatches to ASTCircle's OVERRIDE '''
	negated = ~c1
	with pytest.raises(ValueError):
		getattr(negated, accessor)() if accessor != "bounds" else negated.bounds


def test_T9_box_polygon_orientation_uses_interior_point():
	''' A basic-frame box polygonizes to the box (its boundary mesh point cannot orient it), not its complement '''
	box = ASTBox.fromCorners(frame=CornishFrame(naxes=2), corners=[[-1, -1], [1, 1]])
	polygon = box.toPolygon(npoints=200)
	assert polygon.astObject.pointinregion([0, 0]) and not polygon.astObject.pointinregion([5, 5])
	# a coarse inscribed polygon: the probe must sit inside its chords, not just inside the circle
	coarse = ASTCircle(center=[0, 0], radius=1).toPolygon(npoints=8)
	assert coarse.astObject.pointinregion([0, 0]) and not coarse.astObject.pointinregion([0.5, 0.5])


def test_T9_thin_sky_box_polygon_is_the_box_not_the_complement():
	''' A thin sky box's polygon holds the box and not what lies beside it '''
	box = ASTBox.fromCorners(frame=ASTICRSFrame(), corners=[[8, 10], [12, 10.01]])
	polygon = box.toPolygon()
	assert polygon.containsPoint([10, 10.005]) and not polygon.containsPoint([10, 10.02])
	assert not polygon.containsPoint([10, 9.99]) and not polygon.containsPoint([190, -10])
	for npoints in (100, 150, 200):   # a tiny circle's polygon must not trip the check on AST's isolated-True flicker
		ASTCircle(center=[10, 10], radius=0.001).toPolygon(npoints=npoints)


def test_T9_polar_circle_bounds_do_not_raise():
	''' A polar circle spans every longitude: wrapped probes land inside it and must not read as escapes '''
	for circle in (ASTCircle(center=[0, 90], radius=10),
	               ASTCircle(center=[10, 20], radius=179.5)):  # the ring is capped inside this one
		circle.bounds
		with pytest.raises(ValueError, match="every longitude"): # no RA/Dec box differs from the sky band
			circle.boundingBox()


def test_T9_empty_compound_bounding_circle_raises(c1):
	''' T9/X24: the finite-disc empty class returns a plausible bogus circle from AST '''
	with pytest.raises(ValueError):
		(c1 ^ c1.copy()).boundingCircle()


@pytest.mark.parametrize("build", [
	lambda: ASTCircle(center=[10, 20], radius=1.0),
	lambda: ASTCircle(center=[10, 20], radius=1.0) | ASTCircle(center=[11, 20], radius=1.0),
	lambda: ASTBox.fromCorners(frame=ASTICRSFrame(), corners=([10, 20], [11, 21])),
	lambda: ASTCircle(center=[10, 20], radius=1.0).toPolygon(npoints=60),
], ids=["circle", "union", "box", "polygon"])
def test_T9_honest_regions_are_not_false_positives(build):
	''' T9: the verification is loud on a hit, never loud on an honest region '''
	region = build()
	assert region.bounds is not None
	assert region.boundingBox() is not None
	assert region.boundingCircle() is not None


@pytest.mark.parametrize("build,inside,outside", [
	(lambda: ASTCircle(center=[10, 20], radius=1.0), [40, 40], [10, 20]),
	(lambda: ASTBox.fromCentreAndCorner(frame=ASTICRSFrame(), centre=[10, 20], corner=[11, 21]),
	 [40, 40], [10, 20]),
], ids=["circle", "box"])
def test_T9_negated_leaf_toPolygon(build, inside, outside):
	'''
	T9/§4.6/X28: on master BOTH leaf classes silently returned the UN-negated
	shape's polygon — ASTCircle had no orientation logic at all, and ASTBox's
	containsPoint guard tested the fresh polygon against the box's own centre,
	which is trivially always True.
	'''
	negated = ~build()
	polygon = negated.toPolygon(npoints=200)
	assert polygon.pointInRegion(inside) is True
	assert polygon.pointInRegion(outside) is False


def test_T9_negated_compound_toPolygon(c1, c2):
	''' T9: ~(a | b) is a legitimate non-empty compound; its polygon is the complement '''
	polygon = (~(c1 | c2)).toPolygon(npoints=200)
	assert polygon.pointInRegion([10, 20]) is False
	assert polygon.pointInRegion([40, 40]) is True


def test_T9_toPolygon_propagates_wcs(c1, c2):
	''' T9/§2.3: a single-parent operation preserves provenance '''
	W = object()
	union = c1 | c2
	union.wcs = W
	assert union.toPolygon(npoints=200).wcs is W


# ===========================================================================
# T13 — MeshSize semantics on compounds (§4.4)
# ===========================================================================

def test_T13_meshSize_round_trips_on_a_compound(c1, c2):
	''' T13/X3: set/get is faithful at sane values '''
	compound = c1 | c2
	compound.meshSize = 333
	assert compound.meshSize == 333


def test_T13_realized_mesh_differs_from_meshSize(c1, far):
	''' T13/X20: MeshSize applies PER COMPONENT, so the realized count is not it '''
	disjoint = c1 | far
	assert len(disjoint.boundaryPointMesh(npoints=200)) == pytest.approx(400, abs=20)
	ten = ASTCircle(center=[10, 20], radius=0.4)
	union = ten.union(*[ASTCircle(center=[10 + 3.0 * i, 20], radius=0.4) for i in range(1, 10)])
	assert len(union.boundaryPointMesh(npoints=200)) == pytest.approx(2000, abs=100)


def test_T13_parent_meshSize_propagates_into_children(c1, c2):
	''' T13/X3: the liveness pin — decomposed children see the parent's value '''
	compound = c1 | c2
	compound.meshSize = 321
	child, *_ = compound.astObject.decompose()
	assert int(child.MeshSize) == 321


def test_T13_boundaryPointMesh_restores_children(c1, c2):
	''' T13: the save/restore pattern is safe through that same liveness '''
	compound = c1 | c2
	compound.meshSize = 250
	compound.boundaryPointMesh(npoints=40)
	assert compound.meshSize == 250
	child, *_ = compound.astObject.decompose()
	assert int(child.MeshSize) == 250


# ===========================================================================
# T10 — STC-S serialization and the Difference conformance guards (§2.7)
# ===========================================================================

@pytest.mark.parametrize("build,keyword", [
	(lambda a, b: a | b, "Union"),
	(lambda a, b: a & b, "Intersection"),
	(lambda a, b: a - b, "Intersection"),   # a & ~b -> Intersection ( A Not ( B ) )
], ids=["union", "intersection", "difference"])
def test_T10_round_trip(c1, c2, build, keyword):
	''' T10: write -> read -> IDENTICAL, and the conformant element name '''
	region = build(c1, c2)
	stcs = region.toSTCS()
	assert keyword in stcs
	assert "Difference" not in stcs
	assert region.overlapType(ASTRegion.fromSTCS(stcs)) == OverlapType.IDENTICAL


def test_T10_nary_union_flattens(c1, c2, far):
	''' T10: AST flattens nested same-operator unions into one n-ary Union list '''
	union = c1.union(c2, far)
	stcs = union.toSTCS()
	assert stcs.count("Union") == 1
	assert union.overlapType(ASTRegion.fromSTCS(stcs)) == OverlapType.IDENTICAL


def test_T10_symmetric_difference_refuses_to_serialize(c1, c2):
	'''
	T10/§2.7 as CORRECTED: SPEC-03A froze `a ^ b` as the explicit composition on
	the premise that cornish would thereby never build a native Ast.XOR and its
	output would always be conformant STC-S. Verified false — AST's CmpRegion
	constructor recognizes the composition and stores it AS a native XOR, which
	emits `Difference`. So the guard fires for cornish-built symmetric
	differences too, which is the honest outcome: no conformant STC-S for a
	symmetric difference exists.
	'''
	with pytest.raises(SerializationNotPossible) as excinfo:
		(c1 ^ c2).toSTCS()
	assert "IVOA STC 1.33" in str(excinfo.value)
	# the suggested route does work
	assert "Difference" not in (c1 - c2).toSTCS()
	assert "Difference" not in (c2 - c1).toSTCS()


def test_T10_foreign_native_xor_refuses_to_serialize(c1, c2):
	''' T10: a wrapped foreign native-XOR compound is refused the same way '''
	foreign = ASTCompoundRegion(ast_object=Ast.CmpRegion(c1.astObject, c2.astObject,
	                                                     int(RegionOperation.XOR)))
	with pytest.raises(SerializationNotPossible):
		foreign.toSTCS()


def test_T10_nested_xor_is_caught_structurally(c1, c2, far):
	'''
	T10: the guard is structural, not a check of the emitted text. An XOR NESTED
	inside another compound emits no `Difference` token at all — AST writes
	`(a ^ b) | c` as `Union ( a b c )`, a different region entirely (verified
	2026-09-03; membership at the a-and-b overlap differs). A text-only guard
	passes that silently.
	'''
	nested = ASTCompoundRegion(ast_object=Ast.CmpRegion(
		Ast.CmpRegion(c1.astObject, c2.astObject, int(RegionOperation.XOR)),
		far.astObject, int(RegionOperation.OR)))
	with pytest.raises(SerializationNotPossible):
		nested.toSTCS()


@pytest.mark.parametrize("spelling", ["Difference", "difference", "DIFFERENCE", "DiFfErEnCe"],
                         ids=["title", "lower", "upper", "mixed"])
def test_T10_fromSTCS_warns_on_difference(spelling):
	''' T10/X33: AST's reader is case-insensitive, so the guard must be too '''
	from cornish.exc import STCSDifferenceWarning
	stcs = f"{spelling} ICRS ( Circle 10 20 1 Circle 11 20 1 )"
	with pytest.warns(STCSDifferenceWarning):
		region = ASTRegion.fromSTCS(stcs)
	assert isinstance(region, ASTCompoundRegion) # still parses


def test_T10_fromSTCS_does_not_warn_otherwise():
	''' T10: no warning for ordinary input '''
	import warnings as _warnings
	with _warnings.catch_warnings():
		_warnings.simplefilter("error")
		ASTRegion.fromSTCS("Union ICRS ( Circle 10 20 1 Circle 11 20 1 )")


def test_T10_pickle_round_trip(c1, c2):
	''' T10: cornish compounds and foreign native-XOR compounds both pickle '''
	import pickle
	union = c1 | c2
	restored = pickle.loads(pickle.dumps(union))
	assert restored.overlapType(union) == OverlapType.IDENTICAL
	assert restored.operation is RegionOperation.OR

	foreign = ASTCompoundRegion(ast_object=Ast.CmpRegion(c1.astObject, c2.astObject,
	                                                     int(RegionOperation.XOR)))
	restored_foreign = pickle.loads(pickle.dumps(foreign))
	assert restored_foreign.overlapType(foreign) == OverlapType.IDENTICAL
	assert restored_foreign.operation is RegionOperation.XOR


# ===========================================================================
# silent-skip audit regressions (2026-09-03)
# ===========================================================================

def test_audit_bounds_verification_covers_every_dimension():
	'''
	The §4.4 verification must not be dimension-limited: a warning saying "this
	3D region's bounds are unverified" is silent-skip-equivalent, and
	getregionbounds is negation-blind at any number of axes.
	'''
	region = ASTCircle(frame=CornishFrame(naxes=3), center=[1, 1, 1], radius=1.0)
	assert region.bounds is not None
	with pytest.raises(ValueError):
		(~region).bounds


def test_audit_complement_mesh_fallback_is_narrow(c1, c2, monkeypatch):
	'''
	toPolygon's post-condition falls back to escape probes when AST cannot mesh
	an unbounded complement. That fallback must be reachable ONLY from AST's own
	"no mesh" answer — a ValueError from anywhere else is a real failure and has
	to propagate, not be absorbed into a weaker check.
	'''
	union = c1 | c2
	original = ASTCompoundRegion.interiorPointMesh

	def raise_unrelated(self, npoints=None):
		if self.isNegated:
			raise ValueError("something else went wrong entirely")
		return original(self, npoints=npoints)

	monkeypatch.setattr(ASTCompoundRegion, "interiorPointMesh", raise_unrelated)
	with pytest.raises(ValueError, match="something else went wrong entirely"):
		union.toPolygon(npoints=200)


def test_audit_verification_refuses_when_the_boundary_band_dominates(c1, c2, monkeypatch):
	'''
	The third audit fix, pinned directly: the boundary band EXCUSES disagreements,
	so if excused disagreements dominate the sample the polygon is unverifiable
	and must be reported as such — otherwise the post-condition silently passes
	on a polygon it never actually checked.

	Forced synthetically because no natural geometry reaches it: the two
	resolution preconditions upstream raise first, so across the whole suite this
	branch is otherwise never taken (measured: excused > 0 exactly once, at
	4 of 397 points).
	'''
	import cornish.region.compound_region as compound_module

	union = c1 | c2
	# a polygon that disagrees with the union nearly everywhere
	wrong_polygon = ASTCircle(center=[40, 20], radius=1.0).toPolygon(npoints=60)
	boundary = np.asarray(union.boundaryPointMesh(npoints=200), dtype=float)
	boundary_frame = np.asarray(bridge.to_frame_units(boundary, union.astObject), dtype=float).T

	# ...and a metric that calls every one of those disagreements boundary-adjacent
	monkeypatch.setattr(compound_module, "_min_separation", lambda *args, **kwargs: 0.0)

	with pytest.raises(ValueError) as excinfo:
		union._verifyPolygonAgrees(wrong_polygon, 200, boundary_frame, True)
	message = str(excinfo.value)
	assert "could not be verified" in message
	assert "increase npoints" in message
	# ...and it names WHICH side was unverifiable — the per-side reporting is the
	# substance of the fix, not just the raise
	assert "interior" in message


def test_audit_verification_refuses_an_empty_sample(c1, c2, monkeypatch):
	'''
	An empty agreement sample is UNVERIFIABLE, not verified. The per-side
	dominance tests cannot catch it — an empty side forces its excused count to
	zero, so `0 > 0` resolves permissively and the method would return having
	checked nothing.

	Latent in practice (interiorPointMesh raises on an empty compound, and the
	disc-escape fallback always yields at least eight points), so forced here.
	'''
	union = c1 | c2
	polygon = union.toPolygon(npoints=200)
	boundary = np.asarray(union.boundaryPointMesh(npoints=200), dtype=float)
	boundary_frame = np.asarray(bridge.to_frame_units(boundary, union.astObject), dtype=float).T
	# captured BEFORE any patching: a patched method captured here would call
	# itself once the next case installs another patch over it
	original_mesh = ASTCompoundRegion.interiorPointMesh

	# Case 1 — BOTH sides empty. Patching at class level also empties the
	# complement's mesh, since ~self is a compound too.
	monkeypatch.setattr(ASTCompoundRegion, "interiorPointMesh",
	                    lambda self, npoints=None: np.empty((0, 2)))
	with pytest.raises(ValueError) as excinfo:
		union._verifyPolygonAgrees(polygon, 200, boundary_frame, True)
	assert "sample is empty" in str(excinfo.value)
	assert "nothing was actually checked" in str(excinfo.value)
	assert "0 interior, 0 exterior" in str(excinfo.value)
	monkeypatch.undo()

	# Case 2 — only ONE side empty, which case 1 cannot distinguish: with both
	# sides empty a guard weakened from `or` to `and` still raises. Empty only
	# the un-negated side, so the complement keeps its real mesh.
	# (An instance-level patch does NOT work here, and instructively so:
	# ~self goes through ASTObject.copy(), which carries __dict__ across by
	# reference, so the patched bound method would ride along onto the
	# complement and empty both sides again.)
	monkeypatch.setattr(ASTCompoundRegion, "interiorPointMesh",
	                    lambda self, npoints=None: (np.empty((0, 2)) if not self.isNegated
	                                                else original_mesh(self, npoints=npoints)))
	with pytest.raises(ValueError) as excinfo:
		union._verifyPolygonAgrees(polygon, 200, boundary_frame, True)
	message = str(excinfo.value)
	assert "sample is empty" in message
	assert "0 interior" in message
	# ...and the other side is genuinely populated, so this really is the
	# one-sided case
	exterior_count = int(message.split("0 interior, ")[1].split(" ")[0])
	assert exterior_count > 0
	monkeypatch.undo()

	# Case 3 — the MIRROR of case 2. Each arm of the guard has to be pinned on
	# its own: with only case 2, dropping `or not len(exterior)` still passes.
	monkeypatch.setattr(ASTCompoundRegion, "interiorPointMesh",
	                    lambda self, npoints=None: (np.empty((0, 2)) if self.isNegated
	                                                else original_mesh(self, npoints=npoints)))
	with pytest.raises(ValueError) as excinfo:
		union._verifyPolygonAgrees(polygon, 200, boundary_frame, True)
	message = str(excinfo.value)
	assert "sample is empty" in message
	assert "0 exterior" in message
	interior_count = int(message.split("(")[1].split(" ")[0])
	assert interior_count > 0


def test_T9_union_bounds_keep_ast_latitude_edge_and_the_parent_frame(c1, c2):
	''' T9: the member cover never shrinks AST's union box (circle bounds underestimate the north edge), and a union mapped to another frame is bounded in that frame '''
	big = ASTCircle(center=[10, 20], radius=5) | ASTCircle(center=[11, 20], radius=5)
	lower, upper = (np.asarray(x, dtype=float) for x in big.bounds)
	assert upper[1] >= 25.0 - 1e-6
	assert big.pointInRegion([10, 24.999]) and 10 <= upper[0] and lower[1] <= 15.0

	galactic = ASTSkyFrame(system="GALACTIC")
	mapped = (c1 | c2).regionWithMapping(map=c1.frame().astObject.convert(galactic.astObject), frame=galactic)
	lower, upper = (np.asarray(x, dtype=float) for x in mapped.bounds)
	for centre in ([10, 20], [11, 20]):
		gal = SkyCoord(centre[0], centre[1], unit="deg", frame="icrs").galactic
		assert lower[0] <= gal.l.deg <= upper[0] and lower[1] <= gal.b.deg <= upper[1]


def test_T9_union_bounds_ignore_an_equinox_that_does_not_apply_to_the_frame():
	''' T9: ICRS members differing only in a meaningless Equinox attribute are one frame: the wrap-aware cover still applies '''
	first = ASTCircle(center=[355, 0], radius=3)
	first.astObject.set("Equinox=1950")
	union = first | ASTCircle(center=[5, 60], radius=3)
	assert union.pointInRegion([0, 60])
	lower, upper = (np.asarray(x, dtype=float) for x in union.bounds)
	assert lower[0] == pytest.approx(352.0, abs=0.01) and upper[0] < 20.0
