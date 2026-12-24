[![CI](https://github.com/demitri/cornish/actions/workflows/ci.yml/badge.svg)](https://github.com/demitri/cornish/actions/workflows/ci.yml)
[![Documentation Status](https://readthedocs.org/projects/cornish/badge/?version=latest)](https://cornish.readthedocs.io/en/latest/?badge=latest)

# Cornish

Cornish is a Python interface over the [Starlink AST](http://starlink.eao.hawaii.edu/starlink/AST) astronomical software library, part of the [Starlink Software Collection](http://starlink.eao.hawaii.edu/). Cornish is designed and written by Demitri Muna.

The Starlink AST library is a collection of tools for working with world coordinate systems and excels at coordinate system transformations, representing and working with regions on the celestial sphere (e.g. polygons, circles, boxes, etc.), plotting, and more.

A [Python interface](http://starlink.github.io/starlink-pyast/pyast.html) called [starlink-pyast](https://pypi.org/project/starlink-pyast/) written by the library's authors, David Berry and Tim Jenness, is available, however it thinly exposes the C interface. A working knowledge of the C API is realistically a prerequisite to using `starlink-pyast`. Similarly, the primary [documentation for the library](http://www.starlink.ac.uk/cgi-bin/htxserver/sun211.htx/sun211.html) is that of the C version, which does not refer to the Python interface.

The aim of Cornish is to be a fully Pythonic interface to the library. It doesn't replace the existing `starlink-pyast` Python interface; rather, it is a wrapper around it. The current development focus is defining and working with regions on the sky. It accepts and returns [Astropy](https://www.astropy.org) objects where possible.

Cornish is currently under active development and all APIs are subject to change. It is not recommended to be used in a pipeline yet, but it is becoming increasingly mature and particularly useful for interactive use. The project is being released in this state as it is a dependency of the Trillian and SciDD projects.

Many thanks to David Berry for the generous and extremely responsive help and advice in the development of the library.

## Installation

Cornish needs Python 3.11 or later. It depends on `starlink-pyast`, `numpy` and `astropy`.

    pip install cornish

From source:

    git clone https://github.com/demitri/cornish.git
    pip install ./cornish/source

Some features use packages that are not installed for you:

* `matplotlib`: PNG and PDF output of plots
* `flask`: the Flask blueprint of the plot viewer
* `fitsio`: reading headers from `fitsio` objects

## Documentation

Code examples and API documentation: [https://cornish.readthedocs.io/en/latest/](https://cornish.readthedocs.io/en/latest/). Changes between versions: [CHANGELOG.md](https://github.com/demitri/cornish/blob/master/CHANGELOG.md).

## Examples

The footprint of an image on the sky, and what can be asked of it:

```python
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from cornish import ASTCircle, ASTRegion

# the header of a 2D image with a WCS; from a file: fits.getheader("my_file.fits")
header = fits.Header({"NAXIS": 2, "NAXIS1": 1024, "NAXIS2": 1024,
                      "CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN",
                      "CRVAL1": 150.1, "CRVAL2": 2.2, "CRPIX1": 512.5, "CRPIX2": 512.5,
                      "CDELT1": -2e-4, "CDELT2": 2e-4})

# a polygon around the border of the image
footprint = ASTRegion.fromFITSHeader(header)
print(footprint.area)

# a circle that bounds that polygon, and a polygon made from the circle
circle = footprint.boundingCircle()
polygon = circle.toPolygon(npoints=20)

# does a region overlap the image, and is a position inside it?
aperture = ASTCircle(center=[150.2, 2.3], radius=3*u.arcmin)
print(footprint.overlaps(aperture))
print(footprint.containsPoint(SkyCoord(150.1*u.deg, 2.2*u.deg)))

# regions combine with | & - ^ and ~
combined = footprint | aperture
print(combined.toMoc(max_order=14).area)
```

The same regions plotted on the sky, written to an SVG file (no plotting library needed):

```python
from cornish.plot import SkyPlot

plot = SkyPlot(extent=circle*1.25)
plot.addRegionOutline(footprint)
plot.addRegionOutline(aperture, colour="red")
plot.save("footprint.svg")
```

(If it seems too simple... that's kind of the point.)
