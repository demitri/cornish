
import pytest

import fitsio
from astropy.io import fits

from cornish import ASTFITSChannel, ASTFrameSet


@pytest.mark.parametrize("value, comment", [
	("/data/" + "night/" * 15 + "catalog.fits", ""),
	("/data/CONTINUE/" + "visit/" * 25 + "catalog.fits", "Please CONTINUE here"),
	("x" * 66 + "'s catalog.fits", ""),  # Astropy splits the escaped quote across records
	("x" * 65 + "''s catalog.fits", ""),  # an intact pair on each side
])
def test_long_astropy_card_preserves_value_and_comment(value, comment):
	"""Long strings must survive a round trip through the native FitsChan."""
	header = fits.Header()
	header["SEXCAT"] = (value, comment)
	channel = ASTFITSChannel(header=header)
	restored = fits.Header.fromstring("".join(channel.astObject))
	assert restored["SEXCAT"] == value
	assert restored.comments["SEXCAT"] == comment


def test_frameset_from_header_with_padded_continuation():
	"""Issue #1: a long string may continue before the first record fills up."""
	header = fits.Header.fromstring(
		"SEXCAT  = '/data/observations/first-visit/&'".ljust(80) +
		"CONTINUE  'processed/images/combined/source-catalog.fits'".ljust(80))
	header.update({"NAXIS": 2, "NAXIS1": 100, "NAXIS2": 100,
	               "CRPIX1": 50.5, "CRPIX2": 50.5, "CRVAL1": 30.0, "CRVAL2": 45.0,
	               "CDELT1": -0.001, "CDELT2": 0.001,
	               "CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN"})
	assert ASTFrameSet.fromFITSHeader(header).currentFrame.isSkyFrame


def test_read_fits_header_fitsio():
	'''
	
	'''
	#fitsio.open(...
	#channel = ASTFITSChannel(header=...)
