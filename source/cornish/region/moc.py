
from __future__ import annotations # remove in Python 3.10

import logging
import os
import re
from typing import Iterable, Union

import numpy as np
import astropy
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import starlink.Ast as Ast

from .region import ASTRegion
from ._moc_check import checked_cells
from .. import _pyast_bridge as bridge
from ..exc import NotASkyRegion, NoWCSFound, SerializationNotPossible
from ..mapping.frame.frame_set import ASTFrameSet
from .._validation import as_integer
from .._registry import register_region

__all__ = ['ASTMoc']

logger = logging.getLogger("cornish")

#: the finest HEALPix order AST can hold (the MOC standard allows 29)
_AST_MAX_ORDER = 27

#: fromImageMask hands AST the mask in blocks of this many pixels, which bounds
#: its memory, each with a margin of its neighbours; see _add_pixels
_TILE_PIXELS = 256
_TILE_MARGIN = 16

# FITS keywords of distortion AST does not read (it would ignore them silently)
_UNREAD_DISTORTION = re.compile(r"^(CPDIS|CPERR|CQDIS|CQERR|D2IMDIS|D2IMERR|DP|DQ)\d")

def _plain_cells(moc:Ast.Moc) -> Ast.Moc:
	'''
	``moc`` itself, or for a negated MOC a new one holding the complement cells.

	AST's ``Negated`` flag changes containment only: ``MocArea``, the string,
	header and data forms and ``getcell`` still describe the un-negated cells.
	'''
	if not moc.Negated:
		return moc
	cells = Ast.Moc(",".join(f"{name}={moc.get(name)}" for name in ("MaxOrder", "MinOrder") if moc.test(name)))
	if moc.MocLength == 0:
		cells.addmocstring("0/0-11", 0) # addregion ignores the negation of an empty MOC
	else:
		cells.addregion(moc, Ast.OR)
	return cells

def _order_for(max_order:int, resolution:u.Quantity) -> int:
	''' The HEALPix order meant by ``max_order`` or ``resolution`` (at most one of them). '''
	if resolution is None:
		return 10 if max_order is None else max_order
	if max_order is not None:
		raise ValueError("Specify only one of 'max_order' and 'resolution'.")
	if not (isinstance(resolution, u.Quantity) and resolution.unit.physical_type == "angle"):
		raise TypeError(f"'resolution' must be an angle Quantity (got '{type(resolution).__name__}').")
	arcsec = resolution.to_value(u.arcsec)
	if not (np.ndim(arcsec) == 0 and arcsec > 0):
		raise ValueError(f"'resolution' must be a single positive angle (got {resolution}).")
	for order in range(1, _AST_MAX_ORDER + 1):
		if Ast.Moc(f"MaxOrder={order}").MaxRes <= arcsec:
			return order
	raise ValueError(f"'resolution' {resolution} is finer than HEALPix order {_AST_MAX_ORDER}, the finest AST can hold.")

def _check_order_exists(ast_region:Ast.Region):
	'''
	With no order given, AST takes the order whose cells are nearest a
	thousandth of the region's radius. It segfaults when that is finer than it
	holds, and a radius of zero (a point) gives order 0 and cells nowhere near.
	'''
	radius = ast_region.getregiondisc()[1]
	if radius == Ast.BAD:
		return # no disc to take an order from: AST does not crash on these
	arcsec = bridge.from_frame_distance(radius, ast_region) * 3600.0
	# "nearest" reaches the next order below 0.707 of the finest cell
	if 0.001 * arcsec < 0.75 * Ast.Moc(f"MaxOrder={_AST_MAX_ORDER}").MaxRes:
		raise ValueError(f"The region (radius {arcsec:.3g} arcsec) is too small for AST to choose an order: "
		                 "create the MOC with a 'max_order'.")

def _region_cells(ast_region:Ast.Region, like:Ast.Moc) -> Ast.Moc:
	'''
	The cells of a region at the order of ``like`` (AST chooses one if it has
	none).

	AST starts from a grid of cells of order ``MinOrder`` and misses whatever
	falls between their sample points; its default, ``MaxOrder - 5``, leaves a
	one degree circle at order 8 empty more often than not. So unless ``like``
	sets its own, the grid starts one order above the finest cells.
	'''
	if like.test("MaxOrder"):
		order = like.MaxOrder
	else:
		probe = Ast.Moc()
		probe.addregion(ast_region, Ast.OR) # only for the order AST chooses
		order = probe.MaxOrder
	options = [f"MaxOrder={order}"]
	if like.test("MinOrder"):
		options.append(f"MinOrder={like.MinOrder}")
	elif order > 0:
		options.append(f"MinOrder={order - 1}")

	def make(region:Ast.Region) -> Ast.Moc:
		cells = Ast.Moc(",".join(options))
		cells.addregion(region, Ast.OR)
		return cells

	return checked_cells(ast_region, make)

def _add_uniq(moc:Ast.Moc, uniq:np.ndarray, order:int):
	''' Add the cells of a NUNIQ column to ``moc``, of the declared ``order``. '''
	if int(uniq.min()) < 4:
		raise ValueError(f"Not a NUNIQ cell number: {int(uniq.min())}.")
	deepest = (int(uniq.max()).bit_length() - 3) // 2
	if deepest > order:
		raise ValueError(f"The file has cells of order {deepest} but declares order {order}.")
	# an unsigned 32 bit column does not fit int32
	native = np.int32 if uniq.dtype.itemsize == 4 and uniq.dtype.kind == "i" else np.int64
	moc.addmocdata(uniq.astype(native), Ast.OR, 0, order)

def _add_ranges(moc:Ast.Moc, values:np.ndarray, order:int):
	'''
	Add a RANGE column to ``moc``: rows alternate the first and the one past the
	last cell of a range, numbered at order 29 whatever the MOC's ``order`` is.
	'''
	if len(values) % 2:
		raise ValueError(f"A RANGE column holds pairs of rows (got {len(values)} rows).")
	bounds = [int(value) for value in values]
	starts, ends = bounds[0::2], bounds[1::2]
	cell = 4**(29 - order)
	for start, end in zip(starts, ends):
		if not (0 <= start < end <= 12 * 4**29):
			raise ValueError(f"Not a range of HEALPix cells: {start} to {end}.")
		if start % cell or end % cell:
			raise ValueError(f"The range {start} to {end} is finer than the declared order {order}.")
	moc.addmocstring(f"{order}/" + " ".join(f"{start // cell}-{end // cell - 1}" for start, end in zip(starts, ends)), 0)

def _header_values(header) -> dict:
	''' The keywords and values of a FITS header in any of the forms ASTFITSChannel accepts. '''
	if isinstance(header, str):
		header = [header[i:i+80] for i in range(0, len(header), 80)]
	if isinstance(header, list):
		pairs = []
		for item in header:
			if isinstance(item, str):
				card = fits.Card.fromstring(item)
				pairs.append((card.keyword, card.value))
			else:
				pairs.append(tuple(item))
	else:
		pairs = [(key, header[key]) for key in header.keys()]
	return {str(key).strip().upper(): value for key, value in pairs}

def _check_header(header, shape:tuple):
	''' Refuse a header that would give the mask a wrong place on the sky. '''
	values = _header_values(header)
	unread = sorted(key for key in values if _UNREAD_DISTORTION.match(key))
	if unread:
		raise ValueError(f"The header describes distortion that AST does not read ({', '.join(unread)}), "
		                 "so the coverage would be misplaced.")
	if values.keys() & {"A_ORDER", "B_ORDER"} and not str(values.get("CTYPE1", "")).strip().endswith("-SIP"):
		raise ValueError("The header has SIP coefficients but CTYPE1 has no '-SIP' suffix: AST ignores "
		                 "them and astropy applies them. Add the suffix or remove the coefficients.")
	for key, length in (("NAXIS1", shape[1]), ("NAXIS2", shape[0])):
		if key in values and int(values[key]) != length:
			raise ValueError(f"The mask has shape {shape} (rows, columns), which does not match "
			                 f"the header's {key}={values[key]}.")

def _image_frameset(wcs, shape:tuple) -> Ast.FrameSet:
	''' The pixel to sky frame set of an image of the given array shape. '''
	astropy_wcs = None
	if isinstance(wcs, ASTFrameSet):
		frameset = wcs.astObject
	elif isinstance(wcs, WCS):
		astropy_wcs = wcs
		if any(table is not None for table in (wcs.cpdis1, wcs.cpdis2, wcs.det2im1, wcs.det2im2)):
			raise ValueError("The WCS has distortion lookup tables, which AST cannot use.")
		if wcs.pixel_n_dim != 2:
			raise ValueError(f"A 2-D celestial WCS is required (got {wcs.pixel_n_dim} pixel axes; see WCS.celestial).")
		if wcs.array_shape is not None and tuple(wcs.array_shape) != shape:
			raise ValueError(f"The mask has shape {shape}, but the WCS describes an array of shape {wcs.array_shape}.")
		header = wcs.to_header(relax=True)
		header["NAXIS"], header["NAXIS1"], header["NAXIS2"] = 2, shape[1], shape[0]
		frameset = ASTFrameSet.fromFITSHeader(header).astObject
	elif isinstance(wcs, (fits.Header, dict, list, str)) or hasattr(wcs, "records"):
		_check_header(wcs, shape)
		frameset = ASTFrameSet.fromFITSHeader(wcs).astObject
	else:
		raise TypeError(f"'wcs' must be an ASTFrameSet, a FITS header or an astropy WCS (got '{type(wcs).__name__}').")
	if frameset.Nin != 2 or frameset.Nout != 2 or not bridge.is_sky(frameset):
		raise NoWCSFound("The WCS does not map two pixel axes to the sky.")
	if frameset.getframe(Ast.CURRENT).convert(Ast.SkyFrame("System=ICRS")) is None:
		raise NoWCSFound("AST cannot convert the sky system of this WCS to ICRS.")
	if astropy_wcs is not None:
		_check_same_sky(astropy_wcs, frameset, shape)
	return frameset

def _check_same_sky(wcs:WCS, frameset:Ast.FrameSet, shape:tuple):
	'''
	Confirm that what AST read from ``wcs.to_header()`` places the image where
	``wcs`` does: the header form can lose parts of an astropy WCS.
	'''
	columns, rows = np.meshgrid(np.linspace(0, shape[1] - 1, 5), np.linspace(0, shape[0] - 1, 5))
	sky = wcs.pixel_to_world(columns.ravel(), rows.ravel())
	if not isinstance(sky, SkyCoord):
		raise ValueError("astropy gives no sky positions for this WCS, so what AST read from it can't be checked.")
	on_sky = np.isfinite(sky.spherical.lon) & np.isfinite(sky.spherical.lat)
	if not on_sky.any():
		raise NoWCSFound("None of the sampled pixels of the mask has a sky position.")
	# AST's grid coordinates are 1-based; sky -> pixel is the direction it uses
	grid = frameset.tran(bridge.to_frame_units(sky[on_sky], frameset), False)
	error = np.hypot(grid[0] - 1 - columns.ravel()[on_sky], grid[1] - 1 - rows.ravel()[on_sky])
	if not np.all(error < 0.25): # also refuses AST.BAD and NaN
		raise ValueError("AST and astropy disagree on where this WCS puts the image "
		                 f"(by up to {np.max(error):.3g} pixels), so the coverage would be misplaced. "
		                 "If you have confirmed that AST reads the image's FITS header correctly, pass the header instead; "
		                 "it is not checked against astropy.")

def _add_pixels(moc:Ast.Moc, selected:np.ndarray, frameset:Ast.FrameSet):
	'''
	OR the cells on the non-zero pixels of ``selected`` (uint8) into ``moc``.

	AST's memory grows with the number of pixels it is given (several GB for a
	4k image), so it gets the image in blocks. Each block carries a margin of
	its neighbours, wider than the largest cell AST samples (one central pixel;
	the margin allows for pixel size varying across the image), so that a cell
	is judged as it would be on the whole image.
	'''
	ny, nx = selected.shape
	size, margin = _TILE_PIXELS, _TILE_MARGIN
	for y in range(0, ny, size):
		for x in range(0, nx, size):
			if not selected[y:y+size, x:x+size].any():
				continue
			x0, y0 = max(x - margin, 0), max(y - margin, 0)
			block = np.ascontiguousarray(selected[y0:y+size+margin, x0:x+size+margin])
			block_frameset = frameset.copy()
			block_frameset.remapframe(Ast.BASE, Ast.ShiftMap([-x0, -y0]))
			# pyast passes the numpy shape to AST as (first axis, second axis)
			# of the pixel grid, so the array is handed over shaped (nx, ny)
			moc.addpixelmask(block.reshape(block.shape[::-1]), Ast.EQ, 1, 0, block_frameset, 0, Ast.OR)

def _check_every_pixel_sampled(moc:Ast.Moc, selected:np.ndarray, frameset:Ast.FrameSet):
	'''
	Refuse to lose a selected pixel. The sampling order suits the central pixel;
	where an image's pixels are much smaller on the sky (near the pole of a
	cylindrical projection) one can lie between the cell centres. Every selected
	pixel that is on the sky must have some point of it in ``moc``.
	'''
	to_icrs = frameset.getframe(Ast.CURRENT).convert(Ast.SkyFrame("System=ICRS"))
	rows, columns = np.nonzero(selected)
	on_sky = 0
	missing = 0
	for start in range(0, len(rows), 2**20):
		row, column = rows[start:start + 2**20], columns[start:start + 2**20]
		# the centre settles nearly every pixel; the rest are tried on a grid
		# finer than the smallest cell that could cover part of them
		offsets = [(0.0, 0.0)] + [(dx, dy) for dx in (-0.4, -0.2, 0.0, 0.2, 0.4)
		                                  for dy in (-0.4, -0.2, 0.0, 0.2, 0.4) if dx or dy]
		for number, (dx, dy) in enumerate(offsets):
			grid = np.array([column + 1 + dx, row + 1 + dy], dtype=float)
			sky = to_icrs.tran(frameset.tran(grid, True), True)
			valid = np.all(sky != Ast.BAD, axis=0)
			if number == 0:
				on_sky += int(valid.sum())
				row, column, sky = row[valid], column[valid], sky[:, valid]
			else:
				sky = np.where(valid, sky, 0.0)
			if len(row) == 0:
				break
			outside = (moc.tran(sky, True)[0] == Ast.BAD)
			if number > 0:
				outside |= ~valid
			row, column = row[outside], column[outside]
			if len(row) == 0:
				break
		missing += len(row)
	if on_sky == 0:
		raise ValueError("None of the selected pixels is on the sky.")
	if missing:
		raise ValueError(f"{missing} selected pixels are smaller on the sky than the cells the image is "
		                 f"sampled on (order {moc.MaxOrder}), which would lose them. A larger 'max_order' samples more "
		                 "finely, at four times the time per order; isolated pixels beside the pole of an all-sky "
		                 "cylindrical image can be out of reach.")

@register_region("Moc")
class ASTMoc(ASTRegion):
	'''
	An IVOA Multi-Order Coverage (MOC) map: a HEALPix-based description of an
	arbitrary patch (or patches) of sky. A MOC describes its own cell set exactly,
	but represents an arbitrary input region only to the resolution of its
	smallest cells (set by ``max_order``).

	A MOC is a full :class:`ASTRegion`, so containment tests, overlap logic,
	bounding circles, meshes, and plotting all work on it directly. Because any
	region — including compound regions — can be added to a MOC, converting to a
	MOC is the recommended way to flatten complicated compound geometry
	(e.g. the union of many survey field footprints) into a single well-behaved object
	that can also be serialized to the standard IVOA string and FITS forms
	understood by Aladin, MOCpy, VizieR, pgsphere (``smoc``), etc.

	The ``max_order`` parameter sets the HEALPix resolution of the map; each
	increment halves the cell scale. Order 10 corresponds to ~3.4 arcmin cells,
	order 15 to ~6.4 arcsec, order 18 to ~0.8 arcsec.

	Accepted signatures:

	.. code-block:: python

	    moc = ASTMoc()                      # empty MOC, AST default resolution
	    moc = ASTMoc(max_order=12)          # empty MOC at the given resolution
	    moc = ASTMoc(ast_object=ast_object) # wrap an existing starlink.Ast.Moc

	:param ast_object: an existing :class:`starlink.Ast.Moc` object to wrap
	:param max_order: HEALPix order of the finest cells used, 1..27
	:param min_order: HEALPix order of the grid AST starts from when adding a
		region; a piece of the region smaller than such a cell can be missed, and
		an add that misses one the check can see raises
		:class:`~cornish.exc.IncorrectMOC`.
		The default, ``max_order - 1``, finds every cell whose centre is in the
		region, except some along parts narrower than one cell. A lower value is
		faster for large regions at high orders (the time grows with the area of
		the region's bounding box: about a second and 10 MB per million cells
		of ``max_order``). With no ``max_order``, AST takes cells of a thousandth of
		the region's radius, so adding a circle of any size takes several
		seconds. Given only with ``max_order``.
	'''
	def __init__(self, ast_object:Ast.Moc=None, max_order:int=None, min_order:int=None):
		if ast_object is not None:
			if max_order is not None or min_order is not None:
				raise ValueError("Cannot specify both 'ast_object' and 'max_order' or 'min_order'.")
			if isinstance(ast_object, Ast.Moc):
				super().__init__(ast_object=ast_object)
				return
			else:
				raise TypeError(f"The 'ast_object' provided was not of type starlink.Ast.Moc (got '{type(ast_object)}').")

		options = []
		if max_order is not None:
			max_order = as_integer(max_order, "max_order")
			# order 0 is refused: AST segfaults adding a region to such a MOC
			if not (1 <= max_order <= _AST_MAX_ORDER):
				raise ValueError(f"'max_order' must be in the range 1..{_AST_MAX_ORDER} (got {max_order}).")
			options.append(f"MaxOrder={max_order}")
		if min_order is not None:
			min_order = as_integer(min_order, "min_order")
			# at or above max_order AST counts every cell the region touches
			if max_order is None:
				raise ValueError("'min_order' needs 'max_order'.")
			if not (0 <= min_order < max_order):
				raise ValueError(f"'min_order' must be in the range 0..{max_order - 1} (got {min_order}).")
			options.append(f"MinOrder={min_order}")
		super().__init__(ast_object=Ast.Moc(",".join(options)))

	@classmethod
	def fromRegion(cls, region:Union[ASTRegion, Ast.Region], max_order:int=None, resolution:u.Quantity=None) -> ASTMoc:
		'''
		Create a MOC covering the provided region.

		:param region: the region to cover; must be defined in a sky frame
		:param max_order: HEALPix order of the finest cells used (see class docstring); 10 if neither is given
		:param resolution: instead of ``max_order``, the largest acceptable cell size (an angle)
		:raises cornish.exc.IncorrectMOC: AST's map of the region does not match it
		'''
		moc = cls(max_order=_order_for(max_order, resolution))
		moc.add(region)
		return moc

	@classmethod
	def fromRegions(cls, regions:Iterable[Union[ASTRegion, Ast.Region]], max_order:int=10) -> ASTMoc:
		'''
		Create a MOC covering the union of all provided regions,
		e.g. the total footprint of a collection of images.

		:param regions: regions to cover; each must be defined in a sky frame
		:param max_order: HEALPix order of the finest cells used (see class docstring)
		'''
		moc = cls(max_order=max_order)
		for region in regions:
			moc.add(region)
		return moc

	@classmethod
	def fromString(cls, moc_string:str) -> ASTMoc:
		'''
		Create a MOC from its IVOA string serialization (ASCII form, e.g.
		``"6/2463 7/9847-9850"``, or the equivalent JSON form).

		:param moc_string: MOC in IVOA ASCII or JSON encoding
		'''
		if not isinstance(moc_string, str):
			raise TypeError(f"ASTMoc.fromString expects a string (got '{type(moc_string).__name__}').")
		moc = cls()
		try:
			moc.astObject.addmocstring(moc_string, 0)
		except Ast.AstError as e:
			# pyast raises library-specific errors (e.g. Ast.INMOC) for malformed input;
			# surface them as a ValueError with the original error chained
			raise ValueError(f"The provided string could not be parsed as a MOC: '{moc_string}'") from e
		return moc

	@classmethod
	def fromFITS(cls, path_or_hdu:Union[str, os.PathLike, fits.BinTableHDU]) -> ASTMoc:
		'''
		Read a spatial MOC from a FITS file or binary table HDU (NUNIQ or RANGE
		ordering, MOC 1.x or 2.0). Every cell and the declared order are kept.

		:param path_or_hdu: a file name, or an ``astropy.io.fits.BinTableHDU``
		:raises ValueError: the file is not a spatial MOC in ICRS, its cells are
			finer than it declares, or it declares order 28 or 29 (the standard
			allows them; AST holds at most 27)
		'''
		if isinstance(path_or_hdu, (str, os.PathLike)):
			with fits.open(path_or_hdu) as hdu_list:
				tables = [hdu for hdu in hdu_list if isinstance(hdu, fits.BinTableHDU)]
				if len(tables) != 1:
					raise ValueError(f"A MOC file has one binary table; '{path_or_hdu}' has {len(tables)}.")
				return cls.fromFITS(tables[0])
		if not isinstance(path_or_hdu, fits.BinTableHDU):
			raise TypeError(f"ASTMoc.fromFITS expects a file name or a BinTableHDU (got '{type(path_or_hdu).__name__}').")

		header = path_or_hdu.header
		for key, wanted, required in (("ORDERING", ("NUNIQ", "RANGE"), True), ("COORDSYS", ("C",), False),
		                              ("MOCDIM", ("SPACE",), False), ("PIXTYPE", ("HEALPIX",), False)):
			value = header.get(key)
			if value is None and not required:
				continue
			if str(value).strip().upper() not in wanted:
				raise ValueError(f"Not a spatial MOC this can read: {key}={value!r} (expected {' or '.join(wanted)}).")

		declared = {header[key] for key in ("MOCORD_S", "MOCORDER") if key in header}
		if len(declared) != 1:
			raise ValueError(f"The header must give one MOC order in MOCORD_S or MOCORDER (got {sorted(declared)}).")
		order = as_integer(declared.pop(), "MOCORDER")
		if not (0 <= order <= _AST_MAX_ORDER):
			raise ValueError(f"The file declares MOC order {order}; AST holds orders 0..{_AST_MAX_ORDER} only.")

		if len(path_or_hdu.columns) != 1:
			raise ValueError(f"A MOC table has one column (got {len(path_or_hdu.columns)}).")
		values = np.asarray(path_or_hdu.data.field(0))
		if values.ndim != 1 or values.dtype.kind not in "iu" or values.dtype.itemsize not in (4, 8):
			raise ValueError(f"The MOC column must hold one 32 or 64 bit integer per row (got {values.dtype}).")

		moc = Ast.Moc(f"MaxOrder={order}")
		if len(values) > 0:
			if str(header["ORDERING"]).strip().upper() == "RANGE":
				_add_ranges(moc, values, order)
			else:
				_add_uniq(moc, values, order)
		return cls(ast_object=moc)

	@classmethod
	def fromImageMask(cls, mask:np.ndarray, wcs, value=True, max_order:int=None) -> ASTMoc:
		'''
		The coverage of the pixels of an image that equal ``value``.

		The image is sampled on HEALPix cells no larger than half the size of its
		central pixel: such a cell is covered when its centre falls on a selected
		pixel. A coarser ``max_order`` then keeps every cell that holds a covered
		one (MOC degradation). A selected pixel that no covered cell would reach
		is an error, never dropped.

		:param mask: 2-D array, indexed (row, column) as astropy returns image data
		:param wcs: where the image is on the sky: an :class:`ASTFrameSet`, a FITS
			header or an ``astropy.wcs.WCS``
		:param value: the pixel value that marks coverage (may be NaN)
		:param max_order: HEALPix order of the finest cells; by default the order
			the image is sampled at
		:raises ValueError: pixels are selected but none of them is on the sky,
			some are too small for the sampling cells (give a larger
			``max_order``), the central pixel of the array is off the sky or
			smaller than AST resolves, the WCS has distortion AST does not
			reproduce, or ``value`` is left True for a mask holding numbers
			other than 0 and 1

		The time taken grows with the number of pixels spanned: about a minute
		per million, whatever ``max_order`` up to the sampling order.
		'''
		if not isinstance(mask, np.ndarray) or isinstance(mask, np.ma.MaskedArray):
			raise TypeError(f"'mask' must be a plain numpy array (got '{type(mask).__name__}').")
		if mask.ndim != 2 or mask.size == 0:
			raise ValueError(f"'mask' must be a non-empty 2-D array (got shape {mask.shape}).")
		if np.ndim(value) != 0:
			raise TypeError("'value' must be a single pixel value.")
		if max_order is not None:
			max_order = as_integer(max_order, "max_order")
			if not (1 <= max_order <= _AST_MAX_ORDER):
				raise ValueError(f"'max_order' must be in the range 1..{_AST_MAX_ORDER} (got {max_order}).")
		if isinstance(value, (bool, np.bool_)) and value and mask.dtype != bool and not np.isin(mask, (0, 1)).all():
			raise ValueError("The mask is not boolean and holds values other than 0 and 1: "
			                 "give the pixel 'value' that marks coverage.")
		is_nan = isinstance(value, (float, np.floating)) and np.isnan(value)
		selected = (np.isnan(mask) if is_nan else mask == value).astype(np.uint8)
		frameset = _image_frameset(wcs, mask.shape)

		# AST segfaults on some builds (macOS arm64) if the central pixel is off the sky
		centre = frameset.tran([[(mask.shape[1] + 1) / 2], [(mask.shape[0] + 1) / 2]], True)
		if not (np.isfinite(centre).all() and np.all(centre != Ast.BAD)):
			raise ValueError("AST can't choose cells for this image: its central pixel is off the sky.")

		# with nothing selected, AST only sets the order that suits the pixel size
		probe = Ast.Moc()
		try:
			probe.addpixelmask(np.zeros(mask.shape[::-1], np.uint8), Ast.EQ, 1, 0, frameset, 0, Ast.OR)
		except Ast.INVAR as e:
			raise ValueError("AST can't choose cells for this image: its central pixel is off the sky, "
			                 f"or smaller than HEALPix order {_AST_MAX_ORDER} resolves.") from e
		pixel_order = probe.MaxOrder
		order = pixel_order if max_order is None else max_order

		# AST's default starting grid (order - 5) misses islands and fills holes
		# smaller than its cells; one order above the cells themselves does not,
		# provided those cells are no larger than the pixels
		sample_order = max(order, pixel_order)
		sampled = Ast.Moc(f"MaxOrder={sample_order},MinOrder={max(sample_order - 1, 0)}")
		_add_pixels(sampled, selected, frameset)
		if selected.any():
			_check_every_pixel_sampled(sampled, selected, frameset)
		moc = Ast.Moc(f"MaxOrder={order}")
		moc.addregion(sampled, Ast.OR)
		return cls(ast_object=moc)

	def add(self, region:Union[ASTRegion, Ast.Region], operation:int=Ast.OR):
		'''
		Combine the given region with this MOC (by default, the union — the region's
		coverage is added to this map's).

		The result is at this map's resolution: a finer MOC added here is rounded
		out to whole cells of this one. :meth:`union`, :meth:`intersection` and
		:meth:`subtract` keep the finer resolution.

		A region's cells are checked against the region, as for
		:meth:`ASTRegion.toMoc`.

		:param region: region to combine; must be defined in a sky frame
		:param operation: one of ``starlink.Ast.OR`` (default), ``AND``, ``XOR``
		:raises cornish.exc.IncorrectMOC: AST's map of the region does not match
			it; this MOC is left as it was
		'''
		if isinstance(region, ASTRegion):
			ast_region = region.astObject
		elif isinstance(region, Ast.Region):
			ast_region = region
		else:
			raise TypeError(f"ASTMoc.add: expected an ASTRegion or starlink.Ast.Region (got '{type(region)}').")
		# materialized first: the complement of an empty MOC with no order is of order 0
		cells = _plain_cells(self.astObject)
		if ast_region.Class == "Moc":
			operand = _plain_cells(ast_region)
		else:
			if cells.test("MaxOrder") and cells.MaxOrder == 0:
				raise ValueError("A region cannot be added to a MOC of order 0 (AST crashes).")
			if not cells.test("MaxOrder") and bridge.is_sky(ast_region):
				_check_order_exists(ast_region)
			# A region is made into cells first: AST's AND of a region that gets no
			# cell leaves a MOC of one range as it was, not empty
			try:
				operand = _region_cells(ast_region, cells)
			except Ast.NOSKY as e:
				raise NotASkyRegion(f"Only regions defined in a sky frame can be added to a MOC (got a region in a '{ast_region.getregionframe().Class}' frame).") from e

		if operation == Ast.AND and cells.MocLength == 0:
			# and AST's AND of a MOC into one with no cells copies the operand
			if operand.test("MaxOrder") and not cells.test("MaxOrder"):
				cells.MaxOrder = operand.MaxOrder
		else:
			cells.addregion(operand, operation)
		self.astObject = cells # only now: a refused add leaves this MOC as it was

	def toMoc(self, max_order:int=None, resolution:u.Quantity=None) -> ASTMoc:
		''' A copy of this MOC; with ``max_order`` or ``resolution``, one at that resolution (rounded out to whole cells). '''
		if max_order is None and resolution is None:
			return ASTMoc(ast_object=_plain_cells(self.astObject).copy())
		return super().toMoc(max_order=max_order, resolution=resolution)

	def union(self, *others:Union[ASTRegion, Ast.Region]) -> ASTMoc:
		'''
		A new MOC covering this one and every operand (MOCs or sky regions), at
		the finest resolution among the MOCs. (The ``|`` operator instead builds
		an :class:`ASTCompoundRegion`, as for any region.)

		A region operand is sampled at that resolution, at a cost of about a
		second and 10 MB per million cells of its bounding box: a 1 degree circle
		against a MOC of order 18 takes 100 s, and four times more per order
		above that (``fromImageMask`` picks orders 16 to 21 for sharp images). A
		MOC made with a lower ``min_order`` hands it on and is cheaper, at the
		risk of missing what is smaller than its starting cells.

		:raises cornish.exc.IncorrectMOC: a region operand's map does not match it
		  (also from :meth:`intersection` and :meth:`subtract`)
		'''
		return self._combined(others, Ast.OR, "union")

	def intersection(self, *others:Union[ASTRegion, Ast.Region]) -> ASTMoc:
		''' A new MOC covering what this one and every operand cover; see :meth:`union`, also for the cost. '''
		return self._combined(others, Ast.AND, "intersection")

	def subtract(self, other:Union[ASTRegion, Ast.Region]) -> ASTMoc:
		'''
		A new MOC covering what this one covers and ``other`` does not; see
		:meth:`union`, also for the cost. (:meth:`difference` and :meth:`symmetricDifference` build an
		:class:`ASTCompoundRegion`, as for any region.)
		'''
		common = self.intersection(other)
		return self._combined((common,), Ast.XOR, "subtract") # a - b = a ^ (a & b)

	def _combined(self, others:tuple, operation:int, name:str) -> ASTMoc:
		if not others:
			raise ValueError(f"ASTMoc.{name} requires at least one operand.")
		orders = [self.maxOrder]
		for other in others:
			ast_other = other.astObject if isinstance(other, ASTRegion) else other
			if isinstance(ast_other, Ast.Moc) and ast_other.test("MaxOrder"):
				orders.append(ast_other.MaxOrder)
		order = max((o for o in orders if o is not None), default=None)
		options = [] if order is None else [f"MaxOrder={order}"]
		if self.astObject.test("MinOrder"):
			options.append(f"MinOrder={self.astObject.MinOrder}")
		result = ASTMoc(ast_object=Ast.Moc(",".join(options)))
		result.add(self)
		for other in others:
			result.add(other, operation)
		return result

	@property
	def maxOrder(self) -> Union[int, None]:
		'''
		The HEALPix order of the finest cells in this MOC.

		Returns ``None`` for an empty MOC created without an explicit ``max_order``
		(the order is not determined until a region is added; AST reports this
		internally with a sentinel value of -1).
		'''
		max_order = int(self.astObject.MaxOrder)
		return None if max_order == -1 else max_order

	@property
	def minOrder(self) -> int:
		''' The HEALPix order of the grid AST starts from when adding a region (see the class docstring). '''
		if self.astObject.test("MinOrder"):
			return int(self.astObject.MinOrder)
		return max((self.maxOrder or 0) - 1, 0)

	@property
	def resolution(self) -> astropy.units.Quantity:
		''' The best resolution of this MOC (the scale of its smallest cells). '''
		return float(self.astObject.MaxRes) * u.arcsec

	@property
	def area(self) -> astropy.units.Quantity:
		''' The sky area covered by this MOC. '''
		# MocArea is in square arcminutes
		return (float(_plain_cells(self.astObject).MocArea) * u.arcmin * u.arcmin).to(u.deg * u.deg)

	@property
	def nCells(self) -> int:
		''' The number of cells, of mixed orders, that make up this MOC. '''
		return int(_plain_cells(self.astObject).MocLength)

	def cells(self) -> np.ndarray:
		''' The cells of this MOC as an (n, 2) array of (HEALPix order, nested pixel number). '''
		moc = _plain_cells(self.astObject)
		return np.array([moc.getcell(i) for i in range(moc.MocLength)], dtype=np.int64).reshape(-1, 2)

	def toFITS(self) -> fits.BinTableHDU:
		'''
		This MOC as a FITS binary table HDU (NUNIQ ordering, ICRS).

		:raises cornish.exc.SerializationNotPossible: an empty MOC with no order
		'''
		moc = _plain_cells(self.astObject)
		if not moc.test("MaxOrder"):
			raise SerializationNotPossible("An empty MOC with no 'max_order' has no FITS form.")
		uniq = moc.getmocdata()
		column = fits.Column(name="UNIQ", format="1J" if uniq.dtype.itemsize == 4 else "1K", array=uniq)
		hdu = fits.BinTableHDU.from_columns([column])
		header = moc.getmocheader()
		header.clear("Card")
		while True:
			found, image = header.findfits("%f", 1)
			if not found:
				break
			card = fits.Card.fromstring(image)
			if card.keyword not in hdu.header: # astropy has written the table's structure
				hdu.header.append(card)
		return hdu

	def writeTo(self, path:Union[str, os.PathLike]):
		''' Write this MOC to a new FITS file (see :meth:`toFITS`). '''
		fits.HDUList([fits.PrimaryHDU(), self.toFITS()]).writeto(path)

	def toString(self, json:bool=False) -> str:
		'''
		Return the IVOA string serialization of this MOC.

		:param json: if True, return the JSON encoding rather than the ASCII encoding
		'''
		# note: pyast's getmocstring rejects keyword arguments; pass positionally
		return _plain_cells(self.astObject).getmocstring(json)

	def toPolygon(self, npoints=200, maxerr:astropy.units.Quantity=1.0*u.arcsec) -> "ASTPolygon":
		'''
		Not yet implemented for MOCs.

		A MOC boundary is a staircase of HEALPix cell edges and the points of its
		boundary mesh are not ordered, so they cannot be used directly as polygon
		vertices (doing so was verified to produce an invalid polygon). A correct
		implementation needs to trace the boundary contour in order first.
		Until then, prefer using the MOC itself: it already supports containment,
		overlap, area, and bounding-circle operations.
		'''
		raise NotImplementedError(
			"ASTMoc.toPolygon is not yet implemented: the MOC boundary mesh is unordered "
			"and would produce an invalid polygon. Use the ASTMoc directly for containment, "
			"overlap, area, and boundingCircle operations."
		)
