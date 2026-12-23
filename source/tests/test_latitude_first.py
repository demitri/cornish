'''
Regions and frame sets on a (latitude, longitude) sky frame. The expected
values are spherical geometry and astropy.
'''

import numpy as np
import pytest
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from cornish import ASTCircle, ASTFrameSet, ASTICRSFrame, ASTPolygon


def _latitude_first():
	frame = ASTICRSFrame()
	frame.astObject.permaxes([2, 1])
	return frame


def _separation(a, b):
	''' degrees between (latitude, longitude) positions '''
	a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
	return SkyCoord(a[..., 1], a[..., 0], unit="deg").separation(SkyCoord(b[..., 1], b[..., 0], unit="deg")).deg


def _tan_header(latitude, longitude):
	''' a DEC, RA TAN image 1 x 0.6 degrees on the tangent plane '''
	return fits.Header([("NAXIS", 2), ("NAXIS1", 1000), ("NAXIS2", 600), ("CTYPE1", "DEC--TAN"), ("CTYPE2", "RA---TAN"),
	                    ("CRVAL1", latitude), ("CRVAL2", longitude), ("CRPIX1", 500.5), ("CRPIX2", 300.5),
	                    ("CD1_2", 0.001), ("CD2_1", -0.001)])


@pytest.mark.parametrize("latitude, longitude", [(0.0, 0.0), (2.0, 150.0), (60.0, 210.0), (-75.0, 359.9)])
def test_footprint_bounds_and_circle(latitude, longitude):
	header = _tan_header(latitude, longitude)
	polygon = ASTPolygon.fromFITSHeader(header)
	corners = WCS(header).all_pix2world([[0.5, 0.5], [1000.5, 0.5], [1000.5, 600.5], [0.5, 600.5]], 1)
	corners = corners[:, ::-1] if WCS(header).wcs.lng == 0 else corners # (latitude, longitude)

	circle = polygon.boundingCircle()
	half = np.radians([0.5, 0.3])
	assert circle.radius.to_value(u.deg) == pytest.approx(np.degrees(np.arctan(np.hypot(*half))), rel=1e-4)
	assert _separation(circle.center, (latitude, longitude)) < 1e-4

	lower, upper = polygon.bounds
	assert upper[0] - lower[0] < 1.0 # not the whole sky
	for lat, lon in corners:
		assert lower[0] - 1e-5 <= lat <= upper[0] + 1e-5
		assert (lon - lower[1] + 1e-5) % 360 <= (upper[1] - lower[1]) % 360 + 2e-5


@pytest.mark.parametrize("latitude, longitude", [(0.0, 10.0), (-30.0, 100.0), (60.0, 0.0)])
def test_circle_polygon(latitude, longitude):
	circle = ASTCircle(frame=_latitude_first(), center=[latitude, longitude], radius=1.0*u.deg)
	polygon = circle.toPolygon()
	np.testing.assert_allclose(_separation(polygon.points, (latitude, longitude)), 1.0, atol=1e-4)
	assert polygon.containsPoint([latitude + 0.9, longitude])
	assert not polygon.containsPoint([latitude + 1.1, longitude])


@pytest.mark.parametrize("latitude", [0.0, 60.0])
def test_union_polygon_and_circle(latitude):
	''' two 1.2 degree circles 1.5 degrees apart '''
	frame = _latitude_first()
	centres = [(latitude, 10.0), (latitude, 10.0 + 1.5 / np.cos(np.radians(latitude)))]
	union = (ASTCircle(frame=frame, center=list(centres[0]), radius=1.2*u.deg)
	         | ASTCircle(frame=frame, center=list(centres[1]), radius=1.2*u.deg))
	polygon = union.toPolygon()
	from_centres = np.array([_separation(polygon.points, centre) for centre in centres])
	np.testing.assert_allclose(from_centres.min(axis=0), 1.2, atol=1e-4)

	circle = union.boundingCircle()
	assert np.all(_separation(polygon.points, circle.center) <= circle.radius.to_value(u.deg) + 1e-4)


@pytest.mark.parametrize("forward", [True, False])
def test_convertRaDec_takes_ra_first(forward):
	header = _tan_header(2.0, 150.0)
	frames = ASTFrameSet.fromFITSHeader(header)
	pixel = [10.0, 20.0]
	latitude, longitude = WCS(header).all_pix2world([pixel], 1)[0]
	given, expected = (pixel, (longitude, latitude)) if forward else ((longitude, latitude), pixel)
	np.testing.assert_allclose(frames.convertRaDec(*given, forward=forward), expected, atol=1e-6)
