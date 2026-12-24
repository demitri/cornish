'''
Sky coordinates given in another angle unit than degrees.

AST reads the reference value and scale of a sky axis as degrees whatever its
CUNIT card says (CRVAL 144000 arcsec, 40 degrees, is read as 0), so the cards
are put into degrees before AST reads them.
'''

from __future__ import annotations

import string

import astropy.units as u
import starlink.Ast as Ast

#: ways of writing degrees that AST's reading is already right for
_DEGREES = ("deg", "degree", "degrees")

#: projections whose distortion coefficients are in the unit of the axes
_DISTORTED = ("-TPV", "-TPN", "-TNX", "-ZPX")


def _cunit_cards(chan:Ast.FitsChan) -> list:
	''' (axis, version, value) of each CUNIT that is not degrees '''
	found = []
	for version in ["", *string.ascii_uppercase]:
		for axis in range(1, 100):
			try:
				value = str(chan[f"CUNIT{axis}{version}"]).strip()
			except KeyError:
				continue
			if value and value.lower() not in _DEGREES:
				found.append((axis, version, value))
	return found


def _is_sky(frame:Ast.Frame, axis:int) -> bool:
	for attribute in ("IsLonAxis", "IsLatAxis"):
		try:
			if int(frame.get(f"{attribute}({axis})")):
				return True
		except Ast.AstError: # only a sky axis has these
			return False
	return False


def _sky_cards(chan:Ast.FitsChan, cards:list) -> list:
	''' those of ``cards`` whose axis AST makes a sky axis '''
	probe = chan.copy()
	# a reference latitude of 324000 arcsec, read as degrees, is no position
	for axis, version, _ in cards:
		probe[f"CRVAL{axis}{version}"] = 0.0
	probe.clear("Card")
	frame_set = probe.read()
	if not isinstance(frame_set, Ast.FrameSet):
		axis, version, value = cards[0]
		raise ValueError(f"The header cannot be read to tell whether 'CUNIT{axis}{version}' = '{value}' "
		                 f"is the unit of a sky axis.")
	frames = {}
	for index in range(1, frame_set.Nframe + 1):
		if index != frame_set.Base:
			frame = frame_set.getframe(index)
			frames[frame.Ident.strip()] = frame
	return [(axis, version, value) for axis, version, value in cards
	        if version in frames and axis <= int(frames[version].get("Naxes"))
	        and _is_sky(frames[version], axis)]


def _number(chan:Ast.FitsChan, keyword:str, default=None):
	try:
		return float(chan[keyword])
	except KeyError:
		return default


def sky_axes_in_degrees(chan:Ast.FitsChan) -> None:
	'''
	Rewrite the CRVAL, CDELT and CD cards of each sky axis whose CUNIT is
	another angle unit into degrees.

	:raises ValueError: the CUNIT of a sky axis is no angle unit, or its value
		cannot be converted
	'''
	cards = _cunit_cards(chan)
	if not cards:
		return
	changes = {}
	for axis, version, value in _sky_cards(chan, cards):
		card = f"'CUNIT{axis}{version}' = '{value}'"
		try:
			factor = u.Unit(value, format="fits").to(u.deg)
		except (ValueError, u.UnitsError) as e:
			raise ValueError(f"The header card {card} is not an angle unit cornish knows; "
			                 f"a sky axis needs one (e.g. 'deg' or 'arcsec').") from e
		if factor == 1:
			continue
		ctype = str(chan[f"CTYPE{axis}{version}"]).rstrip()
		coefficients = [m for m in range(40) if _number(chan, f"PV{axis}_{m}{version}") is not None]
		if ctype.endswith(_DISTORTED) or (ctype.endswith("-TAN") and coefficients):
			raise ValueError(f"The header card {card} cannot be applied to the distortion of "
			                 f"'{ctype}'; give the header in degrees.")

		reference = _number(chan, f"CRVAL{axis}{version}")
		if reference is not None:
			changes[f"CRVAL{axis}{version}"] = reference * factor
		matrix = {f"CD{axis}_{j}{version}" for j in range(1, 100)}
		matrix = {k: _number(chan, k) for k in matrix}
		matrix = {k: v for k, v in matrix.items() if v is not None}
		changes.update({k: v * factor for k, v in matrix.items()})
		has_matrix = any(_number(chan, f"CD{i}_{j}{version}") is not None
		                 for i in range(1, 10) for j in range(1, 10))
		scale = _number(chan, f"CDELT{axis}{version}")
		if scale is not None or not has_matrix:
			changes[f"CDELT{axis}{version}"] = (1.0 if scale is None else scale) * factor
		changes[f"CUNIT{axis}{version}"] = "deg"

	for keyword, value in changes.items():
		chan[keyword] = value
