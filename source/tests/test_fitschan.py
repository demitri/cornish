
import numpy as np
import pytest

import fitsio
import astropy
from astropy.io import fits
from astropy.wcs import WCS

from cornish import ASTFITSChannel, ASTFrameSet

def test_read_fits_header_astropy():
	'''
	
	'''
	#astropy.io.fits.open(...
	#channel = ASTFITSChannel(header=...)

def test_read_fits_header_fitsio():
	'''
	
	'''
	#fitsio.open(...
	#channel = ASTFITSChannel(header=...)


@pytest.mark.parametrize("unit, per_degree", [("arcsec", 3600.0), ("arcmin", 60.0), ("mas", 3.6e6), ("rad", np.pi / 180)])
@pytest.mark.parametrize("ctype", [("RA---TAN", "DEC--TAN"), ("GLON-CAR", "GLAT-CAR"), ("DEC--SIN", "RA---SIN")])
@pytest.mark.parametrize("scale", ["CDELT", "CD"])
def test_sky_axes_in_other_units_than_degrees(unit, per_degree, ctype, scale):
	''' astropy, which converts the units of sky axes, says where the pixels are '''
	header = {"NAXIS": 2, "NAXIS1": 100, "NAXIS2": 60, "CRPIX1": 50.0, "CRPIX2": 30.0,
	          "CTYPE1": ctype[0], "CTYPE2": ctype[1], "CUNIT1": unit, "CUNIT2": unit,
	          "CRVAL1": 40.0 * per_degree, "CRVAL2": 20.0 * per_degree}
	if scale == "CD":
		header.update(CD1_1=-0.01 * per_degree, CD1_2=0.002 * per_degree,
		              CD2_1=0.001 * per_degree, CD2_2=0.01 * per_degree)
	else:
		header.update(CDELT1=-0.01 * per_degree, CDELT2=0.01 * per_degree)
	pixels = np.array([[1.0, 1.0], [10, 30], [90, 5]])
	expected = WCS(fits.Header(list(header.items()))).wcs_pix2world(pixels, 1)

	frame_set = ASTFrameSet.fromFITSHeader(header)
	found = np.degrees(frame_set.astObject.tran(np.ascontiguousarray(pixels.T))).T
	assert (found - expected + 180) % 360 - 180 == pytest.approx(0, abs=1e-9)


@pytest.mark.parametrize("cards, named", [
	({"CUNIT1": "m"}, "'CUNIT1' = 'm'"),
	({"CUNIT2": "arcsecs"}, "'CUNIT2' = 'arcsecs'"),
	({"CUNIT1": "arcsec", "PV1_1": 1.0}, "'CUNIT1' = 'arcsec'"),
])
def test_sky_axes_in_unreadable_units_raise(cards, named):
	header = {"NAXIS": 2, "NAXIS1": 10, "NAXIS2": 10, "CRPIX1": 5.0, "CRPIX2": 5.0,
	          "CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN", "CRVAL1": 40.0, "CRVAL2": 20.0,
	          "CDELT1": -0.1, "CDELT2": 0.1, **cards}
	with pytest.raises(ValueError, match=named):
		ASTFrameSet.fromFITSHeader(header)


@pytest.mark.parametrize("unit", ["m/s", "km s-1"])
def test_unit_of_an_axis_that_is_not_on_the_sky_is_left_alone(unit):
	header = {"NAXIS": 3, "NAXIS1": 10, "NAXIS2": 10, "NAXIS3": 4, "CRPIX1": 5.0, "CRPIX2": 5.0, "CRPIX3": 1.0,
	          "CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN", "CTYPE3": "VRAD", "CUNIT3": unit,
	          "CRVAL1": 40.0, "CRVAL2": 20.0, "CRVAL3": 5.0, "CDELT1": -0.1, "CDELT2": 0.1, "CDELT3": 1.0}
	frame_set = ASTFrameSet.fromFITSHeader(header)
	found = frame_set.astObject.tran([[5.0], [5.0], [2.0]])
	assert np.degrees(found[:2, 0]) == pytest.approx((40, 20))
