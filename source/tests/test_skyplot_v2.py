
'''
``SkyPlot`` v2 behaviour (SPEC-09A §7.7).

The constructor is where most of this spec's fail-loud decisions live, so most
of what follows is a validation matrix: every ambiguous or under-specified
input must raise rather than be quietly resolved into a plot that lies about
what it shows.
'''

import logging
import math

import astropy.units as u
import numpy as np
import pytest
import starlink.Ast as Ast
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from cornish import ASTCircle, ASTICRSFrame, ASTRegion, _pyast_bridge as bridge
from cornish.exc import IncompleteHeader
from cornish.enums import LineStyle, Marker
from cornish.mapping.frame.sky_frame import ASTSkyFrame
from cornish.plot.envelope import validate_document, validate_envelope
from cornish.plot.palette import DEFAULT_PALETTE
from cornish.plot.sky import SkyPlot

#: A complete, square-pixel WCS header for the fromFITSHeader tests.
SQUARE_HEADER = {
	"NAXIS": 2, "NAXIS1": 64, "NAXIS2": 32,
	"CRVAL1": 30.0, "CRVAL2": 45.0,
	"CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN",
	"CRPIX1": 32.5, "CRPIX2": 16.5,
	"CDELT1": -0.01, "CDELT2": 0.01, "RADESYS": "ICRS",
}


def circle(centre=(30.0, 45.0), radius=2.0, frame=None):
	return ASTCircle(frame=frame or ASTICRSFrame(), center=list(centre), radius=radius * u.deg)


@pytest.fixture
def plot():
	return SkyPlot(extent=circle())


# ---------------------------------------------------------------------------
# constructor validation matrix (§2.1)
# ---------------------------------------------------------------------------

def test_extent_or_all_sky_is_required():
	with pytest.raises(ValueError, match="Exactly one"):
		SkyPlot()
	with pytest.raises(ValueError, match="Exactly one"):
		SkyPlot(extent=circle(), all_sky=True)


def test_center_is_all_sky_only():
	''' With an extent, a centre would contradict the extent's own centre. '''
	with pytest.raises(ValueError, match="only legal with all_sky"):
		SkyPlot(extent=circle(), center=[10.0, 0.0])


def test_extent_must_be_a_region():
	with pytest.raises(TypeError):
		SkyPlot(extent="a circle, honest")


def test_non_sky_extent_is_refused():
	''' A basic-frame extent has no sky coordinates to build WCS cards from. '''
	import starlink.Ast as Ast
	from cornish.mapping.frame.frame import ASTFrame
	basic = ASTCircle(frame=ASTFrame(naxes=2), center=[1.0, 1.0], radius=0.5)
	with pytest.raises(ValueError, match="sky frame"):
		SkyPlot(extent=basic)


def test_non_finite_bounding_circle_raises():
	'''
	v1 logged a warning here and continued to a guaranteed downstream failure —
	silent-skip-adjacent. v2 crashes at the source.
	'''
	class NaNCircle(ASTCircle):
		@property
		def center(self):
			return (float("nan"), float("nan"))

	bad = NaNCircle(frame=ASTICRSFrame(), center=[30.0, 45.0], radius=2 * u.deg)
	with pytest.raises(ValueError, match="not finite"):
		SkyPlot(extent=bad)


@pytest.mark.parametrize("aspect", [0.04, 20.1, -1.0, float("nan")])
def test_aspect_outside_the_domain_raises(aspect):
	with pytest.raises(ValueError):
		SkyPlot(extent=circle(), aspect=aspect)


def test_aspect_is_quantized_and_reported():
	'''
	§2.2: the requested aspect is quantized to 1/100 so that gbox aspect equals
	naxis2·CDELT2 / (naxis1·CDELT1) EXACTLY — which is what makes Scales()=(1,1)
	and Qch's isotropy claim honest. The quantized value is reported, not hidden.
	'''
	plot = SkyPlot(extent=circle(), aspect=0.333)
	assert plot.document()["canvas"]["aspect"] == 0.33
	assert plot._cards["NAXIS2"] == 33


def test_all_sky_defaults():
	plot = SkyPlot(all_sky=True)
	cards = plot._cards
	assert (cards["NAXIS1"], cards["NAXIS2"]) == (200, 100)
	assert cards["CTYPE1"] == "RA---AIT"
	assert cards["CRVAL1"] == 0.0 and cards["CRVAL2"] == 0.0
	assert cards["CDELT1"] == -1.8 and cards["CDELT2"] == 1.8
	assert plot.document()["canvas"]["aspect"] == 0.5


def test_all_sky_projection_is_restricted():
	'''
	A zenithal code cannot represent the whole sky in this parameterization.
	Note the sentinel pattern: an OMITTED projection resolves to AIT, while an
	explicit TAN raises — a literal "TAN" default could not support both.
	'''
	assert SkyPlot(all_sky=True)._cards["CTYPE1"].endswith("AIT")
	with pytest.raises(ValueError, match="whole sky"):
		SkyPlot(all_sky=True, projection="TAN")
	assert SkyPlot(all_sky=True, projection="MOL")._cards["CTYPE1"].endswith("MOL")


@pytest.mark.parametrize("aspect", [1.0, 0.25, 2.0])
def test_all_sky_aspect_must_be_half(aspect):
	''' The full-sky field is inherently 2:1; another aspect could only lie. '''
	with pytest.raises(ValueError, match="2:1"):
		SkyPlot(all_sky=True, aspect=aspect)


def test_all_sky_accepts_exactly_half():
	assert SkyPlot(all_sky=True, aspect=0.5).document()["canvas"]["aspect"] == 0.5


def test_all_sky_centre_must_be_on_the_equator():
	''' The AIT/MOL fiducial point must lie on the equator — never silently zeroed. '''
	assert SkyPlot(all_sky=True, center=[120.0, 0.0])._cards["CRVAL1"] == 120.0
	with pytest.raises(ValueError, match="equator"):
		SkyPlot(all_sky=True, center=[120.0, 30.0])


def test_all_sky_centre_latitude_is_checked_after_conversion():
	'''
	§2.1, order of operations: the constraint is on CRVAL2, which lives in the
	DISPLAY system. A galactic b=0 SkyCoord displayed in ICRS therefore
	correctly FAILS, because its ICRS declination is not zero.
	'''
	galactic_equator = SkyCoord(l=120 * u.deg, b=0 * u.deg, frame="galactic")
	with pytest.raises(ValueError, match="equator"):
		SkyPlot(all_sky=True, center=galactic_equator, system="ICRS")
	# ...and succeeds when the display system is the one it is on the equator of
	SkyPlot(all_sky=True, center=galactic_equator, system="GALACTIC")


@pytest.mark.parametrize("center", [[1.0], [1.0, 2.0, 3.0], "middle"])
def test_all_sky_centre_shape_is_pinned(center):
	with pytest.raises((ValueError, TypeError)):
		SkyPlot(all_sky=True, center=center)


def test_unsupported_system_raises():
	with pytest.raises(ValueError, match="AZEL|no known sky system|FITS CTYPE"):
		SkyPlot(extent=circle(), system="AZEL")
	with pytest.raises(ValueError):
		SkyPlot(extent=circle(), system="nonsense")


@pytest.mark.parametrize("projection", ["ZZZ", "QQQ"])
def test_bad_projection_is_refused_by_ast(projection):
	'''
	§2.1: no hand-maintained projection whitelist for the finite case — the
	synthetic header is built and AST is the source of truth.

	Both codes are exercised because AST fails them by DIFFERENT routes: 'QQQ'
	yields no frameset, while 'ZZZ' makes pyast's own FitsChan.read() raise a
	UnicodeDecodeError on an undecodable byte string (a pyast-level defect).
	Both must arrive as an actionable message rather than a raw AST error.
	'''
	with pytest.raises(ValueError, match="synthetic header"):
		SkyPlot(extent=circle(), projection=projection)


@pytest.mark.parametrize("projection", ["TAN", "SIN", "STG", "AIT"])
def test_projections_ast_accepts_are_accepted(projection):
	''' The other half of "AST is the source of truth": no whitelist rejects these. '''
	assert SkyPlot(extent=circle(), projection=projection)._cards["CTYPE1"].endswith(projection)


@pytest.mark.parametrize("kwargs", [
	{"char_height": 0}, {"char_height": -1}, {"margin": 0.9}, {"margin": -0.1},
	{"width": 0}, {"palette": ["#000000"]}, {"palette": ["#000000", "nope"]},
	{"background": "not-a-colour"},
])
def test_common_parameter_domains(kwargs):
	with pytest.raises((ValueError, TypeError)):
		SkyPlot(extent=circle(), **kwargs)


def test_palette_uses_the_wider_entry_grammar():
	'''
	§2.1: palettes are validated with normalize_palette_entry, NOT
	normalize_colour — slot 0 is legitimately transparent, which the
	user-colour grammar rejects.
	'''
	for palette in (["transparent", "#000000", "#ff0000"], list(DEFAULT_PALETTE)):
		document = SkyPlot(extent=circle(), palette=palette).document()
		assert document["canvas"]["palette"] == palette


def test_bad_plot_id_raises():
	with pytest.raises(ValueError, match="legal plot id"):
		SkyPlot(extent=circle(), plot_id="not a plot id")


def test_auto_plot_ids_are_unique_but_stay_out_of_the_document():
	"""
	An auto id is a local handle for the viewer, not a property of the picture,
	so it is not emitted (§3.1 makes plot_id optional). That keeps a saved
	document POSTable to any plot id — the §9 curl exit criterion, which a
	pinned auto id defeats with a 409 — and keeps structurally identical plots
	hashing identically, so an ETag built from the document actually matches.
	"""
	from cornish.plot.envelope import envelope_hash

	first, second = SkyPlot(extent=circle()), SkyPlot(extent=circle())
	assert first.plot_id != second.plot_id
	assert "plot_id" not in first.document()
	assert envelope_hash(first.document()) == envelope_hash(second.document())
	assert first.svg() == second.svg()


def test_an_explicit_plot_id_is_emitted():
	""" A named plot keeps its name, so a genuine mismatch is still caught. """
	plot = SkyPlot(extent=circle(), plot_id="named")
	assert plot.document()["plot_id"] == "named"
	assert plot.envelopes()[0]["plot_id"] == "named"


# ---------------------------------------------------------------------------
# synthetic-header math (§2.2)
# ---------------------------------------------------------------------------

def test_cdelt1_is_negative():
	'''
	RA/longitude increases to the LEFT — the astronomical convention. v1 had
	CDELT1 positive, i.e. every v1 plot was mirrored east-west; this is a v1 bug
	being fixed, not a compatible choice.
	'''
	cards = SkyPlot(extent=circle())._cards
	assert cards["CDELT1"] < 0 < cards["CDELT2"]
	assert cards["CDELT1"] == -cards["CDELT2"]


def test_shorter_axis_spans_2_1_radii():
	cards = SkyPlot(extent=circle(radius=2.0))._cards
	assert cards["CDELT2"] * min(cards["NAXIS1"], cards["NAXIS2"]) == pytest.approx(2.1 * 2.0)


def test_crota2_present_exactly_when_rotation_is_nonzero():
	assert "CROTA2" not in SkyPlot(extent=circle())._cards
	assert "CROTA2" not in SkyPlot(extent=circle(), rotation=0)._cards
	assert SkyPlot(extent=circle(), rotation=30 * u.deg)._cards["CROTA2"] == 30.0
	assert SkyPlot(extent=circle(), rotation=30)._cards["CROTA2"] == 30.0   # bare number = degrees


def test_rotation_must_be_an_angle():
	with pytest.raises(ValueError):
		SkyPlot(extent=circle(), rotation=30 * u.m)


@pytest.mark.parametrize("system, ctype1, ctype2, extra", [
	("ICRS", "RA---TAN", "DEC--TAN", {"RADESYS": "ICRS"}),
	("FK5", "RA---TAN", "DEC--TAN", {"RADESYS": "FK5", "EQUINOX": 2000.0}),
	("FK4", "RA---TAN", "DEC--TAN", {"RADESYS": "FK4", "EQUINOX": 1950.0}),
	("GALACTIC", "GLON-TAN", "GLAT-TAN", {}),
	("ECLIPTIC", "ELON-TAN", "ELAT-TAN", {"EQUINOX": 2000.0}),
])
def test_per_system_cards(system, ctype1, ctype2, extra):
	plot = SkyPlot(extent=circle(), system=system, rotation=30)
	cards = plot._cards
	# rotated too, the plot is centred on the extent: AST reads the cards as meant.
	# Compared in ICRS, where a wrong equinox cannot cancel out
	frame = plot.astPlot.getframe(Ast.CURRENT)
	middle = frame.convert(Ast.SkyFrame("System=ICRS")).tran(
		plot._sky_at_gbox(0.5, 0.5).reshape(2, 1), True).reshape(2)
	assert Ast.SkyFrame().distance(middle, np.radians([30.0, 45.0])) < 1e-6
	assert cards["CTYPE1"] == ctype1 and cards["CTYPE2"] == ctype2
	for key, value in extra.items():
		assert cards[key] == value


def test_display_system_is_inherited_from_the_extent():
	galactic = circle(centre=(120.0, 30.0), radius=1.0, frame=ASTSkyFrame(system="GALACTIC"))
	cards = SkyPlot(extent=galactic)._cards
	assert cards["CTYPE1"] == "GLON-TAN"
	assert cards["CRVAL1"] == pytest.approx(120.0)
	assert cards["CRVAL2"] == pytest.approx(30.0)


def test_extent_centre_is_converted_not_relabelled():
	'''
	§2.1: the centre comes back in the extent frame's system. Writing RA---TAN
	cards around a galactic-longitude CRVAL would be silent mislabelling — the
	bug class this constructor refuses everywhere. Checked against astropy.
	'''
	galactic = circle(centre=(120.0, 30.0), radius=1.0, frame=ASTSkyFrame(system="GALACTIC"))
	cards = SkyPlot(extent=galactic, system="ICRS")._cards
	expected = SkyCoord(l=120 * u.deg, b=30 * u.deg, frame="galactic").icrs
	assert cards["CTYPE1"] == "RA---TAN"
	# the centre was CONVERTED, not relabelled: 120 would mean relabelling
	assert cards["CRVAL1"] != pytest.approx(120.0, abs=1e-3)
	# AST and astropy differ on the galactic pole by ~1e-5 deg (0.04 arcsec),
	# so agreement is asserted at a tolerance that still excludes relabelling
	assert cards["CRVAL1"] == pytest.approx(expected.ra.deg, abs=1e-4)
	assert cards["CRVAL2"] == pytest.approx(expected.dec.deg, abs=1e-4)


def fk5_1950_circle():
	return circle(centre=(150.0, 20.0), radius=1.0, frame=ASTSkyFrame(system="FK5", equinox="J1950"))


def latitude_first_circle():
	sky = Ast.SkyFrame("System=ICRS")
	sky.permaxes([2, 1])
	return ASTRegion.fromAstObject(
		Ast.Circle(sky, 1, [math.radians(20), math.radians(150)], [math.radians(1)]))


@pytest.mark.parametrize("extent, truth", [
	# the same system at another equinox: the numbers must still be converted
	(fk5_1950_circle,
	 SkyCoord(150 * u.deg, 20 * u.deg, frame="fk5", equinox="J1950").transform_to("fk5")),
	# a DEC, RA frame: its first number is the latitude
	(latitude_first_circle, SkyCoord(150 * u.deg, 20 * u.deg, frame="icrs")),
])
def test_extent_centre_in_another_equinox_or_axis_order(extent, truth):
	cards = SkyPlot(extent=extent())._cards
	got = SkyCoord(cards["CRVAL1"] * u.deg, cards["CRVAL2"] * u.deg, frame=truth.frame.name)
	assert got.separation(truth).arcsec < 0.1


def test_negated_circle_extent_is_refused():
	''' Its centre and radius describe the disc it does NOT cover. '''
	with pytest.raises(ValueError, match="negated"):
		SkyPlot(extent=~circle())


def test_latitude_first_header_draws_where_astropy_says():
	'''
	A DEC, RA header: points given as ra=/dec=, the compass and the scale bar
	are all built from (longitude, latitude), which is not this frame's order.
	'''
	header = {"NAXIS": 2, "NAXIS1": 500, "NAXIS2": 500, "CTYPE1": "DEC--TAN", "CTYPE2": "RA---TAN",
	          "CRVAL1": 45.0, "CRVAL2": 150.0, "CRPIX1": 250.5, "CRPIX2": 250.5,
	          "CDELT1": 0.006, "CDELT2": -0.006}
	wcs = WCS(fits.Header(header))
	plot = SkyPlot.fromFITSHeader(header)
	plot.addPoints(ra=[150.3, 149.5], dec=[45.4, 44.6], name="stars")
	plot.addCompass()
	plot.addScaleBar(0.5 * u.deg)
	layers = {layer["id"]: layer["commands"] for layer in plot.document()["layers"]}

	def sky(x, y):
		return wcs.pixel_to_world(x * 500 - 0.5, y * 500 - 0.5).icrs

	mark = next(c for c in layers["stars"] if c["op"] == "mark")
	drawn = sky(np.array(mark["x"]), np.array(mark["y"]))
	assert drawn.separation(SkyCoord([150.3, 149.5] * u.deg, [45.4, 44.6] * u.deg)).arcsec.max() < 0.1
	north, east = [sky(np.array(c["x"]), np.array(c["y"])) for c in layers["compass"] if c["op"] == "line"][:2]
	assert north[0].position_angle(north[-1]).wrap_at(180 * u.deg).deg == pytest.approx(0, abs=0.01)
	assert east[0].position_angle(east[-1]).deg == pytest.approx(90, abs=0.01)


@pytest.mark.parametrize("length, rotation", [(0.5, 0), (2.0, 0), (2.0, 90)])
def test_drawn_scale_bar_is_whole(length, rotation):
	'''
	A bar longer than twice the anchor's inset would run off the plot and be
	clipped to a shorter angle than its label says.
	'''
	plot = SkyPlot(extent=circle(), rotation=rotation)
	plot.addScaleBar(length * u.deg)
	bar = next(c for layer in plot.document()["layers"] if layer["id"] == "scalebar"
	           for c in layer["commands"] if c["op"] == "line")
	wcs = WCS(fits.Header({k: v for k, v in plot._cards.items() if k != "NAXES"}))
	ends = wcs.pixel_to_world(np.array(bar["x"])[[0, -1]] * 100 - 0.5, np.array(bar["y"])[[0, -1]] * 100 - 0.5)
	assert ends[0].separation(ends[1]).deg == pytest.approx(length, rel=1e-4)


def test_gbox_is_isotropic_and_scales_is_honest():
	plot = SkyPlot(extent=circle(), aspect=0.5)
	assert plot._gbox == (0.0, 0.0, 1.0, 0.5)
	assert plot._grf.Scales() == (1.0, 1.0)


# ---------------------------------------------------------------------------
# layers and naming (§2.3)
# ---------------------------------------------------------------------------

def test_layer_ids_use_one_plot_wide_counter(plot):
	''' §2.3: one counter shared across kinds — astplot-js's actual scheme. '''
	assert plot.addRegionOutline(circle()) == "region-1"
	assert plot.addPoints(ra=[30.0], dec=[45.0]) == "points-2"
	assert plot.addText("M51", [30.0, 45.0]) == "text-3"


def test_fixed_layer_ids(plot):
	assert plot.grid() == "grid"
	assert plot.addCompass() == "compass"
	assert plot.addScaleBar(30 * u.arcmin) == "scalebar"


def test_fixed_layers_replace_rather_than_accumulate(plot):
	plot.addCompass()
	plot.addCompass()
	assert plot.layers.count("compass") == 1


def test_named_layer_is_used_verbatim(plot):
	assert plot.addRegionOutline(circle(), name="fov") == "fov"
	assert "fov" in plot.layers


def test_named_layer_of_the_same_kind_replaces(plot):
	plot.addRegionOutline(circle(), name="fov")
	plot.addRegionOutline(circle(radius=1.0), name="fov")
	assert plot.layers.count("fov") == 1


def test_named_layer_collision_across_kinds_raises(plot):
	plot.addRegionOutline(circle(), name="thing")
	with pytest.raises(ValueError, match="already exists with kind"):
		plot.addPoints(ra=[30.0], dec=[45.0], name="thing")
	# a caller's name may be a fixed id, or look like an automatic one
	plot.addRegionOutline(circle(), name="compass")
	with pytest.raises(ValueError, match="already exists with kind"):
		plot.addCompass()
	plot.addRegionOutline(circle(), name="region-1")
	assert plot.addRegionOutline(circle()) == "region-2"


def test_illegal_layer_name_raises(plot):
	with pytest.raises(ValueError, match="legal layer name"):
		plot.addRegionOutline(circle(), name="not a name")


def test_fixed_id_methods_expose_no_name_parameter():
	'''
	§2.3: ``grid``/``compass``/``scalebar`` have fixed ids, so those methods
	take no ``name`` at all — the invariant is enforced by the signature rather
	than by a runtime check.
	'''
	import inspect
	for method in (SkyPlot.grid, SkyPlot.addCompass, SkyPlot.addScaleBar):
		assert "name" not in inspect.signature(method).parameters, method.__name__
	for method in (SkyPlot.addRegionOutline, SkyPlot.addMoc, SkyPlot.addPoints,
	               SkyPlot.addText, SkyPlot.addImage):
		assert "name" in inspect.signature(method).parameters, method.__name__


def test_default_z_by_kind(plot):
	plot.addRegionOutline(circle())
	plot.addImage(np.zeros((100, 100)))
	by_id = {layer["id"]: layer["z"] for layer in plot.document()["layers"]}
	assert by_id["image-2"] == -20
	assert by_id["grid"] == -10
	assert by_id["region-1"] == 0


def test_render_order_puts_image_behind_grid_behind_the_rest(plot):
	plot.addRegionOutline(circle())
	plot.addImage(np.zeros((100, 100)))
	assert plot.layers == ["image-2", "grid", "region-1"]


def test_remove_layer_is_imperative(plot):
	plot.addRegionOutline(circle(), name="fov")
	plot.removeLayer("fov")
	assert "fov" not in plot.layers
	with pytest.raises(KeyError):
		plot.removeLayer("fov")


def test_grid_visible_false_is_declarative(plot):
	'''
	§2.4: ``grid(visible=False)`` ensures the layer is ABSENT and is a no-op
	when it already is; ``removeLayer`` is the call that raises on absence.
	'''
	plot.grid(visible=False)
	assert "grid" not in plot.layers
	plot.grid(visible=False)                    # no-op, must not raise
	assert "grid" not in plot.layers


def test_grid_false_at_construction_starts_empty():
	assert SkyPlot(extent=circle(), grid=False).layers == []


def test_grid_draws_the_border_itself():
	'''
	§2.4 [verified round 11]: with Border=1, grid() already draws the frame
	border, and an explicit border() call after it emits a byte-identical
	duplicate. There is therefore no separate border layer and no border() call.
	'''
	plot = SkyPlot(extent=circle())
	commands = plot.document()["layers"][0]["commands"]
	# the border polyline is the closed 4-corner-ish outline drawn at width 2
	assert any(command["op"] == "attr" and command.get("width") == 2.0
	           for command in commands), "no width-2 border stroke in the grid layer"
	assert plot.layers == ["grid"], "there must be exactly one grid layer, border included"


# ---------------------------------------------------------------------------
# colour handling (§1.1, §2.6)
# ---------------------------------------------------------------------------

def colour_taking_calls(plot):
	'''
	Every draw method that takes a colour — ``grid()`` included, not only the
	``add*`` family.
	'''
	return [
		("grid", lambda **kwargs: plot.grid(**kwargs)),
		("addRegionOutline", lambda **kwargs: plot.addRegionOutline(circle(), **kwargs)),
		("addMoc", lambda **kwargs: plot.addMoc(circle().astObject, **kwargs)),
		("addPoints", lambda **kwargs: plot.addPoints(ra=[30.0], dec=[45.0], **kwargs)),
		("addText", lambda **kwargs: plot.addText("M51", [30.0, 45.0], **kwargs)),
		("addCompass", lambda **kwargs: plot.addCompass(**kwargs)),
		("addScaleBar", lambda **kwargs: plot.addScaleBar(30 * u.arcmin, **kwargs)),
	]


@pytest.mark.parametrize("index", range(7))
def test_colour_and_color_contradiction_raises(plot, index):
	'''
	§1.1: both given and different is an error, never a silent preference —
	v1's ``if color: colour = color`` silently favoured the synonym.
	'''
	name, call = colour_taking_calls(plot)[index]
	with pytest.raises(ValueError, match="synonyms"):
		call(colour="red", color="blue")


@pytest.mark.parametrize("index", range(7))
def test_color_synonym_alone_works(plot, index):
	'''
	The None-sentinel class rule in action: ``color=`` alone must not spuriously
	conflict with the default, which a literal default would have caused.
	'''
	name, call = colour_taking_calls(plot)[index]
	layer_id = call(color="red")
	layer = next(entry for entry in plot.document()["layers"] if entry["id"] == layer_id)
	assert "#ff0000" in [command.get("colour") for command in layer["commands"]]


@pytest.mark.parametrize("index", range(7))
def test_matching_colour_and_color_is_accepted(plot, index):
	name, call = colour_taking_calls(plot)[index]
	call(colour="red", color="red")


def test_default_colours_match_the_frozen_table(plot):
	''' §2.6 resolution table, checked through the emitted stream. '''
	def first_colour(layer_id):
		layer = [item for item in plot.document()["layers"] if item["id"] == layer_id][0]
		for command in layer["commands"]:
			if command["op"] == "attr" and "colour" in command:
				return command["colour"]
		return None

	plot.grid()
	assert first_colour("grid") == 11                       # grid grey

	plot.addRegionOutline(circle(), name="r")
	assert first_colour("r") == "#4a7f7b"                   # cornish teal, inlined as CSS

	plot.addPoints(ra=[30.0], dec=[45.0], name="p")
	assert first_colour("p") == 4                           # palette blue


def test_unknown_colour_raises(plot):
	with pytest.raises(ValueError):
		plot.addRegionOutline(circle(), colour="octarine")


def test_out_of_range_palette_index_raises(plot):
	''' A USER-supplied index is validated up front, unlike a stored one in a stream. '''
	with pytest.raises(ValueError):
		plot.addPoints(ra=[30.0], dec=[45.0], colour=99)


# ---------------------------------------------------------------------------
# individual draw methods
# ---------------------------------------------------------------------------

def test_add_region_outline_accepts_raw_ast_regions(plot):
	plot.addRegionOutline(circle().astObject)


def test_add_region_outline_rejects_other_types(plot):
	with pytest.raises(TypeError):
		plot.addRegionOutline("a circle")


def test_moc_layer_has_its_own_kind(plot):
	from cornish import ASTMoc
	moc = circle().toMoc(max_order=6) if hasattr(circle(), "toMoc") else None
	if moc is None:
		pytest.skip("toMoc unavailable")
	layer_id = plot.addMoc(moc)
	kinds = {layer["id"]: layer["kind"] for layer in plot.document()["layers"]}
	assert kinds[layer_id] == "moc"


def test_add_points_input_forms(plot):
	''' Every accepted form is the SPEC-04 bridge contract. '''
	plot.addPoints(ra=[30.0, 30.5], dec=[45.0, 45.2], name="arrays")
	plot.addPoints(ra=30.0, dec=45.0, name="scalars")
	plot.addPoints(points=SkyCoord(ra=[30.0] * u.deg, dec=[45.0] * u.deg), name="skycoord")
	plot.addPoints(points=[[30.0, 45.0]], name="bare")


def test_add_points_emits_a_single_mark_command(plot):
	''' §2.4: ONE mark((2,n)) call, not one per point — v1 looped. '''
	layer_id = plot.addPoints(ra=[30.0, 30.2, 30.4], dec=[45.0, 45.1, 45.2])
	layer = [item for item in plot.document()["layers"] if item["id"] == layer_id][0]
	marks = [command for command in layer["commands"] if command["op"] == "mark"]
	assert len(marks) == 1
	assert len(marks[0]["x"]) == 3


@pytest.mark.parametrize("kwargs", [
	{},                                                    # nothing at all
	{"ra": [30.0]},                                        # dec missing
	{"dec": [45.0]},                                       # ra missing
	{"points": [[30.0, 45.0]], "ra": [30.0], "dec": [45.0]},   # both forms
	{"points": []},                                        # empty
])
def test_add_points_argument_errors(plot, kwargs):
	with pytest.raises(ValueError):
		plot.addPoints(**kwargs)


def test_marker_accepts_enum_name_and_code(plot):
	plot.addPoints(ra=[30.0], dec=[45.0], marker=Marker.STAR, name="a")
	plot.addPoints(ra=[30.0], dec=[45.0], marker="triangle down", name="b")
	plot.addPoints(ra=[30.0], dec=[45.0], marker=7, name="c")
	with pytest.raises(ValueError):
		plot.addPoints(ra=[30.0], dec=[45.0], marker="squiggle", name="d")


def test_add_text_justification_grammar(plot):
	plot.addText("M51", [30.0, 45.0], just="TL")
	with pytest.raises(ValueError, match="justification"):
		plot.addText("M51", [30.0, 45.0], just="ZZ")
	with pytest.raises(ValueError, match="justification"):
		plot.addText("M51", [30.0, 45.0], just="C")


def test_add_text_up_vector_must_be_non_zero(plot):
	with pytest.raises(ValueError, match="non-zero"):
		plot.addText("M51", [30.0, 45.0], up=(0.0, 0.0))


def test_add_text_requires_a_string(plot):
	with pytest.raises(TypeError):
		plot.addText(51, [30.0, 45.0])


def test_line_style_validation(plot):
	plot.addRegionOutline(circle(), style=LineStyle.DASHED)
	plot.addRegionOutline(circle(), style=3, name="s3")
	with pytest.raises(ValueError):
		plot.addRegionOutline(circle(), style=9, name="s9")


# ---------------------------------------------------------------------------
# compass and scale bar (§2.4, R25)
# ---------------------------------------------------------------------------

def test_compass_has_two_arms_and_two_labels(plot):
	plot.addCompass()
	layer = [item for item in plot.document()["layers"] if item["id"] == "compass"][0]
	lines = [command for command in layer["commands"] if command["op"] == "line"]
	texts = [command for command in layer["commands"] if command["op"] == "text"]
	assert len(lines) >= 2
	assert {command["text"] for command in texts} == {"N", "E"}


def test_compass_arms_use_true_bearings(plot):
	'''
	§2.4: the arms are geodesics whose INITIAL BEARINGS are north and east,
	from ``Frame.offset2``. A naive coordinate offset would not point east
	anywhere but the equator — at dec 45 the error is large.
	'''
	frame = bridge.current_frame_of(plot.astPlot)
	anchor = np.array([30.0 * math.pi / 180, 45.0 * math.pi / 180])
	length = 0.01
	_, north = frame.offset2(anchor, 0.0, length)
	_, east = frame.offset2(anchor, math.pi / 2, length)
	# due north: longitude unchanged, latitude increased by exactly the length
	assert north[0] == pytest.approx(anchor[0], abs=1e-12)
	assert north[1] - anchor[1] == pytest.approx(length, rel=1e-9)
	# due east: a naive alpha + length would be wrong by 1/cos(dec) ~ 1.41x here
	naive = anchor[0] + length
	assert east[0] != pytest.approx(naive, rel=1e-6)
	assert float(frame.distance(anchor, east)) == pytest.approx(length, rel=1e-9)


def test_compass_is_refused_where_it_cannot_be_placed():
	'''
	§2.4: when the arms leave the plot at both candidate corners the compass is
	refused rather than drawn somewhere wrong. An all-sky projection's corners
	lie outside the sky ellipse entirely.
	'''
	with pytest.raises(ValueError, match="compass could not be placed"):
		SkyPlot(all_sky=True).addCompass()


def test_compass_accepts_an_explicit_position(plot):
	assert plot.addCompass(position=[30.0, 45.0]) == "compass"


def test_scale_bar_length_is_exact_on_the_great_circle(plot):
	'''
	§2.4: astPlot.curve draws GREAT CIRCLES, so the endpoints come from the
	equal-declination great-circle inversion rather than the parallel arc. The
	spec asks for 1 part in 1e6; the closed form delivers far better.
	'''
	frame = bridge.current_frame_of(plot.astPlot)
	requested = bridge.to_frame_distance(30 * u.arcmin, frame)
	start, finish, _ = plot._scaleBarEndpoints(requested)
	assert float(frame.distance(start, finish)) == pytest.approx(requested, rel=1e-6)


def test_scale_bar_layer_contents(plot):
	plot.addScaleBar(30 * u.arcmin)
	layer = [item for item in plot.document()["layers"] if item["id"] == "scalebar"][0]
	assert any(command["op"] == "line" for command in layer["commands"])
	assert any(command["op"] == "text" for command in layer["commands"])


def test_scale_bar_longer_than_the_field_raises(plot):
	with pytest.raises(ValueError, match="longer than the plotted field"):
		plot.addScaleBar(10 * u.deg)


def test_scale_bar_at_extreme_latitude_raises():
	''' A 5° bar cannot fit at δ = 89.9°: it would exceed the small circle there. '''
	plot = SkyPlot(extent=circle(centre=(0.0, 89.9), radius=0.1))
	frame = bridge.current_frame_of(plot.astPlot)
	with pytest.raises(ValueError):
		plot._scaleBarEndpoints(bridge.to_frame_distance(5 * u.deg, frame))


def test_scale_bar_requires_a_positive_angular_quantity(plot):
	with pytest.raises(TypeError):
		plot.addScaleBar(30)
	with pytest.raises(ValueError):
		plot.addScaleBar(-1 * u.deg)


def test_scale_bar_label_defaults_to_the_formatted_length(plot):
	plot.addScaleBar(30 * u.arcmin)
	layer = [item for item in plot.document()["layers"] if item["id"] == "scalebar"][0]
	texts = [command["text"] for command in layer["commands"] if command["op"] == "text"]
	assert any("30" in text for text in texts)
	plot.addScaleBar(30 * u.arcmin, label="half a degree")
	layer = [item for item in plot.document()["layers"] if item["id"] == "scalebar"][0]
	texts = [command["text"] for command in layer["commands"] if command["op"] == "text"]
	assert "half a degree" in texts


# ---------------------------------------------------------------------------
# addImage (§2.4)
# ---------------------------------------------------------------------------

def test_add_image_requires_the_plots_own_grid(plot):
	'''
	The frozen stage-0 constraint. The error names stage 3 as the path for
	regridding, so a user meeting it learns what would make it work.
	'''
	plot.addImage(np.zeros((100, 100)))
	with pytest.raises(ValueError, match="stage-3|stage 3"):
		plot.addImage(np.zeros((50, 50)), name="wrong")


def test_add_image_emits_a_data_uri(plot):
	layer_id = plot.addImage(np.random.RandomState(0).rand(100, 100))
	layer = [item for item in plot.document()["layers"] if item["id"] == layer_id][0]
	command = layer["commands"][0]
	assert command["op"] == "image"
	assert command["href"].startswith("data:image/png;base64,")


# ---------------------------------------------------------------------------
# fromFITSHeader (§2.4)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("form", [dict, fits.Header, lambda h: fits.Header(h).tostring()],
                         ids=["dict", "astropy", "card string"])
def test_from_fits_header_uses_the_naxis_ratio(form):
	plot = SkyPlot.fromFITSHeader(form(SQUARE_HEADER))
	assert plot.document()["canvas"]["aspect"] == 32 / 64
	assert plot.layers == ["grid"]


def test_from_fits_header_missing_naxis_raises_incomplete_header():
	''' The existing cornish exception type, not a bare ValueError. '''
	header = dict(SQUARE_HEADER)
	del header["NAXIS1"]
	with pytest.raises(IncompleteHeader):
		SkyPlot.fromFITSHeader(header)


def test_from_fits_header_refuses_non_square_pixels_in_cdelt_form():
	header = dict(SQUARE_HEADER)
	header["CDELT2"] = 0.02
	with pytest.raises(ValueError, match="non-square pixels"):
		SkyPlot.fromFITSHeader(header)


def test_from_fits_header_refuses_non_square_pixels_in_cd_matrix_form():
	'''
	The detection is deliberately card-form INDEPENDENT: a CD/PC header may
	carry no CDELT cards at all, so reading cards would silently miss exactly
	the case that matters. The check transforms pixels through the frameset and
	measures with the frame's own distance().
	'''
	header = {key: value for key, value in SQUARE_HEADER.items()
	          if key not in ("CDELT1", "CDELT2")}
	header.update({"CD1_1": -0.01, "CD1_2": 0.0, "CD2_1": 0.0, "CD2_2": 0.02})
	with pytest.raises(ValueError, match="non-square pixels"):
		SkyPlot.fromFITSHeader(header)


def test_from_fits_header_error_names_both_scales():
	header = dict(SQUARE_HEADER)
	header["CDELT2"] = 0.02
	with pytest.raises(ValueError) as raised:
		SkyPlot.fromFITSHeader(header)
	assert "0.01" in str(raised.value) and "0.02" in str(raised.value)


def test_from_fits_header_still_validates_parameters():
	''' Bypassing the synthetic-header builder must not bypass validation. '''
	with pytest.raises(ValueError):
		SkyPlot.fromFITSHeader(dict(SQUARE_HEADER), char_height=0)
	with pytest.raises(ValueError):
		SkyPlot.fromFITSHeader(dict(SQUARE_HEADER), margin=0.9)


# ---------------------------------------------------------------------------
# output surfaces
# ---------------------------------------------------------------------------

def test_document_round_trips_through_the_validator(plot):
	plot.addRegionOutline(circle())
	plot.addPoints(ra=[30.0], dec=[45.0])
	validate_document(plot.document())


def test_envelopes_carry_the_canvas_on_the_first_only(plot):
	plot.addRegionOutline(circle())
	envelopes = plot.envelopes()
	assert "canvas" in envelopes[0]
	assert all("canvas" not in envelope for envelope in envelopes[1:])
	for envelope in envelopes:
		validate_envelope(envelope)


def test_envelopes_of_an_empty_plot_is_the_canvas_only_form():
	envelopes = SkyPlot(extent=circle(), grid=False).envelopes()
	assert len(envelopes) == 1
	assert "layer" not in envelopes[0] and "canvas" in envelopes[0]
	validate_envelope(envelopes[0])


def test_canvas_palette_is_the_base_palette_not_the_grown_one(plot):
	'''
	D18: colours grown by ColToInt are inlined into their layers as literal CSS,
	so the canvas stays a themeable table of fixed length.
	'''
	plot.addRegionOutline(circle())                 # grows the palette with the teal
	assert plot.document()["canvas"]["palette"] == list(DEFAULT_PALETTE)


def test_save_suffix_dispatch(plot, tmp_path):
	svg_path = tmp_path / "plot.svg"
	json_path = tmp_path / "plot.json"
	plot.save(svg_path)
	plot.save(json_path)
	assert svg_path.read_text().startswith("<svg")
	assert json_path.read_text().startswith("{")
	with pytest.raises(ValueError, match="'.svg' and '.json'"):
		plot.save(tmp_path / "plot.png")


def test_saved_json_is_canonical(plot, tmp_path):
	from cornish.plot.envelope import canonical_json
	path = tmp_path / "plot.json"
	plot.save(path)
	assert path.read_text() == canonical_json(plot.document())


def test_repr_mimebundle_returns_svg(plot):
	bundle = plot._repr_mimebundle_()
	assert set(bundle) == {"image/svg+xml"}
	assert bundle["image/svg+xml"].startswith("<svg")


def test_svg_renders_without_matplotlib_installed(plot):
	'''
	The stage-0 exit criterion. matplotlib is never imported by the render path
	— the purity gate in test_render_svg.py enforces that structurally; here we
	confirm the SVG actually comes out.
	'''
	assert plot.svg().startswith("<svg")


def test_to_matplotlib_replays_the_document(plot):
	matplotlib = pytest.importorskip("matplotlib")
	matplotlib.use("Agg", force=True)
	plot.addPoints(ra=[30.0], dec=[45.0], marker="cross")
	plot.addImage(np.arange(10000.0).reshape(100, 100))
	plot.grid(style=LineStyle.DASHED)
	figure = plot.to_matplotlib()
	SkyPlot(extent=circle(), background="transparent",
	        palette=["transparent", "rgb(0 0 0 / 50%)", "rgba(255,0,0,1)"]).to_matplotlib()
	axes = figure.axes[0]
	assert len(axes.images) == 1
	assert "+" in [line.get_marker() for line in axes.lines]
	assert "--" in [line.get_linestyle() for line in axes.lines]     # matplotlib's name for any dash tuple
	matplotlib.pyplot.close(figure)


# ---------------------------------------------------------------------------
# the out-of-viewport guard (§4.4)
# ---------------------------------------------------------------------------

def test_text_outside_the_viewport_warns(plot, caplog):
	'''
	§4.4: the viewport crop stays — a dynamic margin would make the viewport a
	function of content, breaking byte-stable rendering — but a cropped label is
	never silent. The warning names the layer and the text.
	'''
	far = plot._sky_at_gbox(3.0, 3.0)
	if far is None:
		pytest.skip("this projection has no sky at that graphics position")
	degrees = bridge.from_frame_units(far, plot.astPlot)
	with caplog.at_level(logging.WARNING, logger="cornish"):
		plot.addText("way out there", [float(degrees[0]), float(degrees[1])], name="far")
	messages = [record.getMessage() for record in caplog.records]
	assert any("far" in message and "way out there" in message for message in messages)


def test_text_inside_the_viewport_stays_silent(plot, caplog):
	with caplog.at_level(logging.WARNING, logger="cornish"):
		plot.addText("M51", [30.0, 45.0], name="near")
	assert not [record for record in caplog.records if "outside the gbox" in record.getMessage()]


@pytest.mark.parametrize("call", [
	lambda p: p.addText("a", [30, 45], size=-1),
	lambda p: p.addText("a", [30, 45], size=math.nan),
	lambda p: p.addText("a", [30, 45], up=(math.nan, 1)),
	lambda p: p.addPoints(ra=30, dec=45, size=-1),
	lambda p: p.addText("a\x0cb", [30, 45]),
	lambda p: p.addScaleBar(30 * u.arcmin, label="30\x0carcmin"),
	lambda p: p.addRegionOutline(circle(), width=math.inf),
])
def test_bad_sizes_and_widths_raise(plot, call):
	with pytest.raises(ValueError):
		call(plot)


def test_an_error_inside_a_drawing_callback_leaves_later_plots_styled(monkeypatch):
	''' An exception unwinding through AST silently strips colour and width from every later plot. '''
	def attributes(plot):
		plot.addRegionOutline(circle(radius=1.0), colour="red", name="r")
		return [c for layer in plot.document()["layers"] if layer["id"] == "r"
		        for c in layer["commands"] if c["op"] == "attr"]

	expected = attributes(SkyPlot(extent=circle()))
	broken = SkyPlot(extent=circle())

	def fail(*arguments):
		raise RuntimeError("metrics failed")

	monkeypatch.setattr(broken._grf.metrics, "extents", fail)
	with pytest.raises(RuntimeError, match="metrics failed"):
		broken.addText("a", [30, 45])
	assert attributes(SkyPlot(extent=circle())) == expected


@pytest.mark.parametrize("radius", [2.0, 22.0, 60.0])
def test_the_whole_extent_is_inside_the_plot(radius):
	plot = SkyPlot(extent=circle(radius=radius), grid=False)
	plot.addRegionOutline(circle(radius=radius), name="rim")
	lines = [c for c in plot.document()["layers"][0]["commands"] if c["op"] == "line"]
	x = np.concatenate([c["x"] for c in lines])
	y = np.concatenate([c["y"] for c in lines])
	assert 0.0 < x.min() and x.max() < 1.0 and 0.0 < y.min() and y.max() < 1.0


def test_masked_pixels_are_not_drawn_as_data(plot):
	data = np.ma.masked_array(np.zeros((100, 100)), mask=False)
	data[0, 0], data.mask[0, 0] = 1e9, True
	plot.addImage(data, name="masked")
	plain = np.zeros((100, 100))
	plain[0, 0] = math.nan
	plot.addImage(plain, name="nan")
	commands = {layer["id"]: layer["commands"] for layer in plot.document()["layers"]}
	assert commands["masked"] == commands["nan"]


@pytest.mark.parametrize("header", [
	dict(SQUARE_HEADER, NAXIS=3, NAXIS3=1, CTYPE3="FREQ"),
	dict(SQUARE_HEADER, CTYPE1="LINEAR", CTYPE2="LINEAR"),
], ids=["cube", "linear"])
def test_from_fits_header_refuses_what_is_not_a_sky_image(header):
	with pytest.raises(ValueError, match="axes|sky"):
		SkyPlot.fromFITSHeader(header)


def test_a_wide_field_takes_a_scale_bar():
	plot = SkyPlot(extent=circle(radius=30.0), projection="SIN")
	assert plot.addScaleBar(5 * u.deg) == "scalebar"
	# wider still, the corner is off the sky: that, not the bar's length, is the reason
	with pytest.raises(ValueError, match="corner"):
		SkyPlot(extent=circle(radius=80.0), projection="SIN").addScaleBar(5 * u.deg)


def whole_sky_car():
	header = {"NAXIS": 2, "NAXIS1": 360, "NAXIS2": 180, "CTYPE1": "RA---CAR", "CTYPE2": "DEC--CAR",
	          "CRVAL1": 0.0, "CRVAL2": 0.0, "CRPIX1": 180.5, "CRPIX2": 90.5, "CDELT1": -1.0, "CDELT2": 1.0}
	return SkyPlot.fromFITSHeader(header)


def test_a_scale_bar_of_180_degrees_or_more_is_refused():
	with pytest.raises(ValueError, match="180"):
		whole_sky_car().addScaleBar(300 * u.deg)


def test_a_scale_bar_that_would_wrap_round_the_map_is_moved_in():
	plot = whole_sky_car()
	plot.addScaleBar(20 * u.deg)
	bar = next(c for layer in plot.document()["layers"] if layer["id"] == "scalebar"
	           for c in layer["commands"] if c["op"] == "line")
	assert np.abs(np.diff(bar["x"])).max() < 0.05      # one piece: no jump to the other edge
	assert 0 < min(bar["x"]) and max(bar["x"]) < 1


def test_a_scale_bar_whose_middle_leaves_the_plot_is_not_clipped():
	''' A long great circle bows out of a narrow strip that both its ends are in. '''
	header = {"NAXIS": 2, "NAXIS1": 360, "NAXIS2": 40, "CTYPE1": "RA---CAR", "CTYPE2": "DEC--CAR",
	          "CRVAL1": 180.0, "CRVAL2": 0.0, "CRPIX1": 180.5, "CRPIX2": 20.5, "CDELT1": -1.0, "CDELT2": 1.0}
	plot = SkyPlot.fromFITSHeader(header)
	try:
		plot.addScaleBar(90 * u.deg)
	except ValueError as refusal:
		assert "fit" in str(refusal)
		return
	bar = next(c for layer in plot.document()["layers"] if layer["id"] == "scalebar"
	           for c in layer["commands"] if c["op"] == "line")
	ends = WCS(fits.Header(header)).pixel_to_world(np.array(bar["x"])[[0, -1]] * 360 - 0.5,
	                                               np.array(bar["y"])[[0, -1]] * 360 - 0.5)
	assert ends[0].separation(ends[1]).deg == pytest.approx(90, rel=1e-4)


def test_percent_signs_in_a_callers_text_are_drawn(plot):
	plot.addText("20%-30%", [30, 45], name="t")
	plot.addScaleBar(30 * u.arcmin, label="100%+")
	texts = [c["text"] for layer in plot.document()["layers"] if layer["id"] in ("t", "scalebar")
	         for c in layer["commands"] if c["op"] == "text"]
	assert sorted(texts) == ["100%+", "20%-30%"]


@pytest.mark.parametrize("latitude", [60.0, -60.0])
def test_the_scale_bar_label_stands_beside_the_bar(latitude):
	plot = SkyPlot(extent=circle(centre=(30.0, latitude), radius=10.0))
	plot.addScaleBar(10 * u.deg)
	commands = next(layer for layer in plot.document()["layers"] if layer["id"] == "scalebar")["commands"]
	bar = next(c for c in commands if c["op"] == "line")
	label = next(c for c in commands if c["op"] == "text")
	on_the_bar = np.interp(label["x"], *zip(*sorted(zip(bar["x"], bar["y"]))))
	assert label["y"] - on_the_bar == pytest.approx(0.009, abs=0.001)


def test_a_layer_with_nothing_on_the_plot_says_so(plot, caplog):
	with caplog.at_level(logging.WARNING, logger="cornish"):
		plot.addPoints(ra=[210.0], dec=[-45.0])
		plot.addPoints(ra=[30.0, 210.0, 90.0], dec=[45.0, -45.0, 45.0])
	assert "draws nothing" in caplog.text
	assert "2 of 3 points are not on this plot" in caplog.text
