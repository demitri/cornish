# Changelog

## 2.0.0 (2026-12-26)

Changes since 1.1. The 1.1 package on PyPI cannot be imported: its subpackages
are missing.

### Requirements

Python 3.11 or later, `numpy` 2.0, `astropy` 7.0 and `starlink-pyast` 4.3.1,
or later versions.

### Wrong in 1.1, right now

Check results computed with 1.1 (installed from its source).

* **Intersections and symmetric differences were unions.** Every compound
  region was built with "or", whatever operation was asked for.
* **Areas of boxes and polygons** could be negative or the wrong size (an image
  footprint of a quarter of a square degree read as about -12.57, the whole
  sky). The area is now that of the positions `containsPoint` calls inside. A
  sky box has sides of constant latitude.
* **Uncertainty given to a region was ignored.** It now reaches AST; on sky
  frames the default is 1 arcsec.
* **Bounds.** A box around a region crossing longitude 0 could be the
  complement of the right one; the bounds and bounding circles of polygons,
  compounds and negated regions could fall short of the region.
* **Negated regions:** `toPolygon()` could return the shape that had been
  negated.
* **Boxes as polygons:** `ASTBox.toPolygon()` follows sides of constant
  latitude, to 0.1 arcsec by default, so it returns more than four vertices.
* **`ASTFrameSet.convertRaDec`** returned wrong numbers.
* **FITS headers:** latitude-first and rotated CAR images could be placed
  wrongly on the sky, and a sky axis with `CUNIT` other than degrees was read
  as degrees.
* **Latitude-first sky frames:** wrong bounds, circles and polygons.
* These failed on every call, or for ordinary input:
  `ASTRegion.fromFITSHeader`, `ASTSkyFrame.fromFITSHeader`,
  `ASTCircle(ast_object=...)`, `ASTCompoundRegion.componentRegions()` and
  `toPolygon()`, `ASTFrameSet.convertPoints` with a list, adding an `astropy`
  quantity to a circle's radius, pickling a region, the matplotlib `SkyPlot`,
  `ASTFrameSet.addToBaseFrame` and `ASTRegion.mapRegionMesh`.
* **`ASTRegion.maskOnto` raised `TypeError` on every call.** It now masks, on
  any projection: each pixel's centre is tested against the region. With
  `fits_coordinates=False`, `lower_bounds` are the pixel indices of the first
  pixel (whole numbers), not the coordinates of its corner.

### Raises now, and answered before

* `+` between regions raises `TypeError`. Use `|`, `&`, `-`, `^`, or
  `ASTCircle.dilatedBy` to grow a circle.
* `ASTRegion.fromFITSHeader` and `ASTPolygon.fromFITSHeader` raise `ValueError`
  when no polygon matches the image to 1% of each side: images that go round
  the sky or past a pole, and some wide fields that are not TAN.
* A negated region (one that is the outside of a shape) raises `ValueError`
  from `bounds`, `boundingBox()` and `boundingCircle()`; a region covering
  every longitude raises from `boundingBox()`.
* `bounds` and `boundingCircle()` also raise `ValueError` for some polygons and
  compounds that cannot be bounded exactly: built in pixels and mapped through
  a WCS, a non-union compound holding a MOC or an ellipse, or an intersection
  or difference holding a polygon whose sides cross.
* A `CUNIT` on a sky axis that is no angle unit (for example `arcsecs`) raises.
* Wrong types raise `TypeError` and bad values `ValueError`, instead of being
  clamped, ignored or passed to AST: `meshSize` below 5, a float where an
  integer is wanted, a frame or axis index out of range, an empty header,
  fewer than three distinct or collinear points for a hull.

### Removed or changed calls

* `fromFITSHeader` no longer takes `uncertainty`; it takes `maxerr` (an angle)
  and `maxvert`.
* `ASTFrameSet.convert()` no longer takes `ra=` and `dec=`; it is deprecated in
  favour of `convertPoints`.
* `cornish.plot.matplotlib.SkyPlot.addPoints` takes `points` first:
  `(points, ra, dec)`, where it took `(ra, dec, points)`.
* A 2 x 2 array of points is read as two (x, y) pairs; `parallel_axes=True`
  reads it as a column per point.
* `componentRegions()` is deprecated in favour of `components`, and the
  constants in `cornish.constants` in favour of `cornish.enums`.
* The package's exceptions descend from `cornish.exc.CornishError`.

### New

* Region algebra: `|`, `&`, `-`, `^`, `~`, `union()`, `intersection()`,
  `difference()`, `symmetricDifference()`, `simplified()`, `flattened()`.
* `ASTMoc`: multi-order coverage maps from regions and image masks, FITS
  reading and writing, set operations.
* Plotting: `cornish.plot.SkyPlot` writes SVG and JSON without matplotlib, and
  a browser viewer and Flask blueprint (`cornish.view`) show plots.
* Text forms: STC-S (`toSTCS`, `fromSTCS`), AST's own (`toAstString`,
  `fromAstString`) and DS9 (`toDS9`, write only).
* Regions can be pickled and copied, and a region made from a FITS header
  carries its WCS in `.wcs`.
* `ASTCircle.scaledBy` and `dilatedBy`; enumerations in `cornish.enums`.

### Known limits

* AST's polygon containment can answer wrongly at isolated positions, most
  often for sides under about an arcsecond.
* On a frame that is not on the sky (pixels), `bounds` and `boundingCircle()`
  of an intersection can fall short at its corners.
* `cornish.plot.matplotlib.SkyPlot`, the older plotting class, is not developed
  further.
