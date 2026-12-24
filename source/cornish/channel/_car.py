'''
Reads a FITS header into a frame set, correcting what AST gets wrong for CAR (and,
in :mod:`._units`, for sky axes not in degrees).

When the reference point of a CAR image is more than 180 degrees of longitude
from the image, AST moves CRPIX by a whole turn. It changes the CRPIX of the
pixel axis with the number of the longitude world axis, which is the wrong one
for a latitude-first or rotated image.
'''

from __future__ import annotations

import itertools
import string

import numpy as np
import starlink.Ast as Ast

from ._units import sky_axes_in_degrees

_SAMPLES = 25         # along each pixel axis, of an image with up to two
_POINTS = 25**2       # about the most sample pixels, for more axes than that
_TOLERANCE = 1e-9     # radians


def _value(chan:Ast.FitsChan, keyword:str, default=None):
	''' the value of ``keyword``; ``default`` if it is absent or a blank string, as AST reads it '''
	try:
		value = chan[keyword]
	except KeyError:
		return default
	if isinstance(value, str) and not value.strip():
		return default
	return value


def _celestial_axes(chan:Ast.FitsChan) -> dict:
	''' {version: (longitude axis, latitude axis)}, 1-based, of the CAR sky axes in the header '''
	found = {}
	for version in ["", *string.ascii_uppercase]:
		axes = {}
		for axis in range(1, 10):
			ctype = str(_value(chan, f"CTYPE{axis}{version}", "")).rstrip()
			if ctype[4:8] != "-CAR":
				continue
			# the names AST takes for a longitude and a latitude
			if ctype[:4] in ("RA--", "AZ--") or ctype[1:4] == "LON" or ctype[2:4] == "LN":
				axes["lon"] = axis
			elif ctype[:4] in ("DEC-", "EL--") or ctype[1:4] == "LAT" or ctype[2:4] == "LT":
				axes["lat"] = axis
		if len(axes) == 2:
			found[version] = (axes["lon"], axes["lat"])
	return found


def _read(chan:Ast.FitsChan):
	chan.clear("Card")
	return chan.read()


def _without_move(header:Ast.FitsChan, version:str, naxes:int) -> Ast.FrameSet:
	'''
	AST's reading with CRPIX left as written: AST moves it only when it is far
	from the middle of the image, which it finds from NAXISj.
	'''
	chan = header.copy()
	for axis in range(1, naxes + 1):
		crpix = float(_value(chan, f"CRPIX{axis}{version}", 0.0))
		chan[f"NAXIS{axis}"] = int(round(2 * crpix - 1))
	return _read(chan)


def _tran(frame_set:Ast.FrameSet, index:int, pixels:np.ndarray, axes) -> np.ndarray:
	''' (longitude, latitude) in radians of ``pixels``, NaN where there is none '''
	sky = np.asarray(frame_set.getmapping(Ast.BASE, index).tran(np.ascontiguousarray(pixels)), dtype=float)
	sky = sky[[axes[0] - 1, axes[1] - 1]]
	return np.where(np.isfinite(sky) & (sky != Ast.BAD), sky, np.nan)


def _differ(a:np.ndarray, b:np.ndarray) -> bool:
	''' True when a position is in both ``a`` and ``b`` and they are different places '''
	half_lat = np.sin((a[1] - b[1]) / 2) ** 2
	half_lon = np.cos(a[1]) * np.cos(b[1]) * np.sin((a[0] - b[0]) / 2) ** 2
	separation = 2 * np.arcsin(np.sqrt(np.clip(half_lat + half_lon, 0, 1)))
	return bool(np.any(separation > _TOLERANCE))


def _sample_pixels(header:Ast.FitsChan, intermediate, naxes:int) -> tuple:
	'''
	Pixels, (naxes, n), over the pixel axes that move longitude or latitude; the
	other axes stay at the first pixel. They are a grid over the image and a grid
	over the positions the projection has, brought into the image: an image of
	large pixels can have all of those between the points of the first.

	Also returns how many of the pixels, the first ones, are the grid over the image.
	'''
	origin = np.ones((naxes, 1))
	matrix = intermediate(origin + np.eye(naxes)) - intermediate(origin)
	moving = np.flatnonzero(np.any(matrix != 0, axis=0))
	sizes = [int(_value(header, f"NAXIS{axis + 1}", 1)) for axis in moving]
	count = max(2, min(_SAMPLES, int(_POINTS ** (1 / max(len(moving), 1)) + 1e-9)))
	lines = [np.linspace(0.5, n + 0.5, count) for n in sizes]
	grid = np.array(list(itertools.product(*lines))).T

	positions = np.array(list(itertools.product(np.linspace(-179, 179, _SAMPLES), np.linspace(-89, 89, _SAMPLES)))).T
	found = 1 + np.linalg.pinv(matrix[:, moving]) @ (positions - intermediate(origin))
	found = np.clip(found, 0.5, np.array(sizes)[:, np.newaxis] + 0.5)

	even = grid.shape[1]
	grid = np.hstack([grid, found])
	pixels = np.ones((naxes, grid.shape[1]))
	pixels[moving] = grid
	return pixels, even


def read_frame_set(chan:Ast.FitsChan):
	'''
	``chan.read()``, with CAR positions as the header gives them (whole turns of
	longitude apart at most). The read removes the WCS cards from ``chan``.

	:raises ValueError: AST's reading of a CAR header is wrong and cannot be corrected,
		or a sky axis is in a unit that cannot be turned into degrees
	'''
	# a frame set stored in the header in AST's own form is read from that, not
	# from the WCS cards
	native = chan.get("Encoding") == "NATIVE"
	if not native:
		sky_axes_in_degrees(chan)
	header = chan.copy()
	frame_set = chan.read()
	if native:
		return frame_set
	versions = _celestial_axes(header)
	if not versions or not isinstance(frame_set, Ast.FrameSet):
		return frame_set

	linear = header.copy()
	linear.set("CarLin=1") # longitude and latitude are CRVAL plus the intermediate coordinates
	for version, axes in versions.items():
		for axis in axes:
			# with CarLin set, AST does not take 0 for a missing CRVAL
			keyword = f"CRVAL{axis}{version}"
			linear[keyword] = float(_value(header, keyword, 0.0))
	linear = _read(linear)

	naxes = int(frame_set.getframe(Ast.BASE).get("Naxes"))
	replacement = None
	systems = 0 # the CAR coordinate systems AST reads
	for version, axes in versions.items():
		frames = [i for i in range(1, frame_set.Nframe + 1)
		          if frame_set.getframe(i).Ident.strip() == version and i != frame_set.Base]
		if not frames and version:
			continue # AST makes no frame of this alternate, so there are no positions to check
		systems += 1
		if len(frames) != 1:
			raise ValueError(f"Cannot check AST's reading of the CAR header (WCS version '{version or ' '}').")
		index = frames[0]
		unmoved = _without_move(header, version, naxes)

		def intermediate(points):
			''' (x, y) in degrees of ``points``: linear in the pixel position '''
			crval = [float(_value(header, f"CRVAL{axis}{version}", 0.0)) for axis in axes]
			return np.degrees(_tran(linear, index, points, axes)) - np.array(crval)[:, np.newaxis]

		pixels, even = _sample_pixels(header, intermediate, naxes)

		x, y = intermediate(pixels)
		ast_sky = _tran(frame_set, index, pixels, axes)
		direct = _tran(unmoved, index, pixels, axes)
		truth = direct
		if not np.all(np.isfinite(direct)):
			# Part of the image is more than 180 degrees from the reference point,
			# where only a whole turn gives a position. The intermediate longitude
			# x is linear in the pixel position, so the pixel a whole number of
			# turns away, which has the same position, can be found.
			origin = np.ones((naxes, 1))
			matrix = intermediate(origin + np.eye(naxes)) - intermediate(origin)
			turns = np.zeros((2, pixels.shape[1]))
			turns[0] = 360 * np.round(x / 360)
			truth = _tran(unmoved, index, pixels - np.linalg.pinv(matrix) @ turns, axes)
		# exactly half a turn from the reference point, or at a pole, rounding
		# decides whether there is a position, so such samples are left out
		clear = (np.abs(np.abs(x - 360 * np.round(x / 360)) - 180) > 1e-6) & (np.abs(np.abs(y) - 90) > 1e-6)
		ast_sky, direct, truth = (np.where(clear, sky, np.nan) for sky in (ast_sky, direct, truth))
		# AST's move may lose some of the positions of the header as written and
		# gain others, but it must give no wrong one and not cover less. Coverage
		# is judged on the grid over the image, then on all the samples, for an
		# image of pixels too large for the grid.
		has, written = np.isfinite(ast_sky[0]), np.isfinite(direct[0])
		right = (not _differ(ast_sky, truth) and not np.any(has & ~np.isfinite(truth[0]))
		         and (has[:even].sum(), has.sum()) >= (written[:even].sum(), written.sum()))
		if not right:
			replacement = unmoved

	if replacement is None:
		return frame_set
	if systems > 1:
		raise ValueError("AST reads one of the CAR coordinate systems of this header wrongly, and cannot "
		                 "be corrected when there is more than one; remove the alternate WCS keywords.")
	return replacement
