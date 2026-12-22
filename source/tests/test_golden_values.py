'''
SPEC-11 tier 2: golden values, each analytic or computed independently of AST
(astropy for coordinates and WCS).

The spherical-triangle area (pi/2 sr) is in test_polygons.py and the MOC area
in test_moc_stcs.py.
'''

import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS

from cornish import ASTICRSFrame, ASTRegion


# ---------------------------------------------------------------------------
# footprints: points 0.6 px inside and outside the image edge, placed on the
# sky by astropy
# ---------------------------------------------------------------------------

SCALE = 0.396 / 3600.0 # degrees per pixel


def footprint_header(crval1, crval2, rotation=None):
	header = {"NAXIS": 2, "NAXIS1": 2048, "NAXIS2": 1489,
	          "CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN",
	          "CRPIX1": 1024.5, "CRPIX2": 745.0, "CRVAL1": crval1, "CRVAL2": crval2}
	if rotation is None:
		header.update(CDELT1=-SCALE, CDELT2=SCALE)
	else:
		angle = np.radians(rotation)
		header.update(CD1_1=-SCALE * np.cos(angle), CD1_2=SCALE * np.sin(angle),
		              CD2_1=SCALE * np.sin(angle), CD2_2=SCALE * np.cos(angle))
	return header


def edge_points(width, height, inset, count=2000):
	''' pixel positions around the image edge, ``inset`` pixels inside it (negative: outside) '''
	x0, x1 = 0.5 + inset, width + 0.5 - inset
	y0, y1 = 0.5 + inset, height + 0.5 - inset
	per_side = count // 4
	s = (np.arange(per_side) + 0.5) / per_side
	along_x, along_y = x0 + s * (x1 - x0), y0 + s * (y1 - y0)
	x = np.concatenate([along_x, np.full(per_side, x1), along_x, np.full(per_side, x0)])
	y = np.concatenate([np.full(per_side, y0), along_y, np.full(per_side, y1), along_y])
	return x, y


@pytest.mark.parametrize("header", [
	pytest.param(footprint_header(150.0, 2.2), id="TAN"),
	pytest.param(footprint_header(210.0, 54.0, rotation=33.0), id="rotated CD"),
	pytest.param(footprint_header(0.0, -30.0), id="RA wrap"),
])
def test_footprint_edge_membership(header):
	region = ASTRegion.fromFITSHeader(header)
	wcs = WCS(header)
	correct = []
	for inset, inside in ((0.6, True), (-0.6, False)):
		ra, dec = wcs.all_pix2world(*edge_points(header["NAXIS1"], header["NAXIS2"], inset), 1)
		correct += [region.pointInRegion([a, d]) == inside for a, d in zip(ra, dec)]
	assert len(correct) == 4000
	assert np.mean(correct) >= 0.999


# ---------------------------------------------------------------------------
# distances, angles and offsets against astropy
# ---------------------------------------------------------------------------

def random_pairs(count=20):
	''' seeded pairs of points uniform on the sphere '''
	rng = np.random.default_rng(20260709)
	ra = rng.uniform(0.0, 360.0, (count, 2))
	dec = np.degrees(np.arcsin(rng.uniform(-1.0, 1.0, (count, 2))))
	return [(SkyCoord(r[0] * u.deg, d[0] * u.deg), SkyCoord(r[1] * u.deg, d[1] * u.deg))
	        for r, d in zip(ra, dec)]


@pytest.mark.parametrize("first, second", random_pairs())
def test_distance_angle_and_offset_match_astropy(first, second):
	frame = ASTICRSFrame()

	distance = frame.distance(first, second)
	assert distance.to_value(u.deg) == pytest.approx(first.separation(second).deg, abs=1e-9)

	# the angle at `first` from the north pole to `second` is the position angle
	north = [first.ra.deg, 90.0]
	angle = frame.angle(vertex=first, points=(north, second))
	difference = (angle - first.position_angle(second)).to_value(u.deg)
	assert (difference + 180.0) % 360.0 - 180.0 == pytest.approx(0.0, abs=1e-8)

	offset = 0.3 * distance
	moved = frame.offsetAlongGeodesicCurve(first, second, offset)
	expected = first.directional_offset_by(first.position_angle(second), offset)
	assert SkyCoord(moved[0], moved[1]).separation(expected).deg < 1e-8
