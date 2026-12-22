.. _plotting-examples-label:

Plotting Examples
=================

The plotting class is :class:`~cornish.plot.sky.SkyPlot`, imported from
``cornish.plot``. A plot covers either the area of a region (``extent=``) or the
whole sky (``all_sky=True``). Writing SVG or JSON needs no plotting library.

Regions on the sky
------------------

.. code-block:: python

	import astropy.units as u
	from astropy.coordinates import SkyCoord
	from cornish import ASTCircle
	from cornish.plot import SkyPlot

	center = SkyCoord(ra="12h42m22s", dec="-32d18m58s")
	circle = ASTCircle(center=center, radius=2.0*u.deg)

	# the extent is the area to show: here, a little more than the circle
	plot = SkyPlot(extent=circle*1.25)
	plot.addRegionOutline(circle)
	plot.addRegionOutline(circle.toPolygon(npoints=8), colour="#3b85f7")

	plot.save("circle.svg")

.. image:: _static/plot_circle.svg

In a Jupyter notebook the plot displays itself; ``plot.show()`` does the same
there, and elsewhere opens the browser viewer (below).

AST takes the inside of a polygon from the order of its vertices. A polygon
given in the other order covers everything *outside* the outline, and the plot
colours the frame border along with the outline to say so.

Points, text, scale bar and compass
-----------------------------------

A ``SkyCoord`` is converted from its own frame into the plot's. Bare numbers are
degrees in the plot's system, longitude then latitude.

.. code-block:: python

	import astropy.units as u
	from astropy.coordinates import SkyCoord
	from cornish import ASTCircle, ASTICRSFrame
	from cornish.enums import LineStyle
	from cornish.plot import SkyPlot

	field = ASTCircle(frame=ASTICRSFrame(), center=[150.0, 2.2], radius=20*u.arcmin)
	plot = SkyPlot(extent=field)

	stars = SkyCoord([150.0, 150.08, 149.93]*u.deg, [2.2, 2.26, 2.17]*u.deg)
	plot.addPoints(stars, marker="star", size=2.0, colour="red", name="stars")
	plot.addText("target", SkyCoord(150.0*u.deg, 2.23*u.deg))
	plot.addRegionOutline(ASTCircle(frame=ASTICRSFrame(), center=[150.0, 2.2], radius=8*u.arcmin),
	                      style=LineStyle.DASHED, name="aperture")
	plot.addScaleBar(5*u.arcmin, label="5 arcmin")
	plot.addCompass()
	plot.save("field.svg")

	print(plot.layers)              # the names of the layers
	plot.removeLayer("aperture")    # a layer can be taken off again by name

.. image:: _static/plot_field.svg

The whole sky, in another system
--------------------------------

``system=`` chooses the coordinates the plot is drawn in: ``ICRS``, ``FK5``,
``FK4``, ``GALACTIC`` or ``ECLIPTIC``. Regions and ``SkyCoord`` positions given
in another system are converted.

.. code-block:: python

	import astropy.units as u
	from astropy.coordinates import SkyCoord
	from cornish import ASTCircle, ASTICRSFrame
	from cornish.plot import SkyPlot

	plot = SkyPlot(all_sky=True, system="GALACTIC")
	plot.addRegionOutline(ASTCircle(frame=ASTICRSFrame(), center=[60, 30], radius=25*u.deg))
	plot.addPoints(SkyCoord([83.82, 266.42]*u.deg, [-5.39, -29.01]*u.deg), size=2.0)
	plot.save("all_sky.svg")

.. image:: _static/plot_all_sky.svg

An image and its WCS
--------------------

``SkyPlot.fromFITSHeader`` plots in the header's own WCS. The array given to
``addImage`` has the header's shape, ``(NAXIS2, NAXIS1)``, with row 0 at the
bottom; the header's pixels must be square.

.. code-block:: python

	import numpy as np
	from astropy.io import fits
	from cornish.plot import SkyPlot

	header = fits.Header({"NAXIS": 2, "NAXIS1": 600, "NAXIS2": 400,
	                      "CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN",
	                      "CRVAL1": 150.0, "CRVAL2": 2.2, "CRPIX1": 300.5, "CRPIX2": 200.5,
	                      "CDELT1": -5e-4, "CDELT2": 5e-4})
	y, x = np.mgrid[0:400, 0:600]
	image = np.exp(-((x - 300)**2 + (y - 200)**2) / 2000.0)

	plot = SkyPlot.fromFITSHeader(header)
	plot.addImage(image, cmap="greys")
	plot.addPoints(ra=150.0, dec=2.2, colour="red", size=2.0)
	plot.save("image.svg")

.. image:: _static/plot_image.svg

Saving, rendering and matplotlib
--------------------------------

``save()`` writes ``.svg`` or ``.json``. The JSON document can be rendered later,
or served by a web application, without the ``SkyPlot``. For a PNG or PDF, go
through matplotlib (which must be installed).

.. code-block:: python

	import json
	import astropy.units as u
	from cornish import ASTCircle, ASTICRSFrame
	from cornish.plot import SkyPlot, render_svg

	circle = ASTCircle(frame=ASTICRSFrame(), center=[30, 45], radius=2*u.deg)
	plot = SkyPlot(extent=circle*1.25)
	plot.addRegionOutline(circle)

	plot.save("plot.json")
	with open("plot.json") as f:
		svg = render_svg(json.load(f), width=800)    # an SVG string

	figure = plot.to_matplotlib()
	figure.savefig("plot.png")

The browser viewer
------------------

``show()`` (outside a notebook) starts the viewer's server on this machine if it
is not running, opens a browser on the plot and keeps it up to date: each later
drawing call appears there.

.. code-block:: python

	import astropy.units as u
	from cornish import ASTCircle, ASTICRSFrame
	from cornish.plot import SkyPlot

	circle = ASTCircle(frame=ASTICRSFrame(), center=[30, 45], radius=2*u.deg)
	plot = SkyPlot(extent=circle*1.25, plot_id="demo")
	plot.show()                        # http://127.0.0.1:8765/view/demo
	plot.addRegionOutline(circle)      # appears in the open page
	plot.save("demo.json")

The server can also be run by hand with ``python -m cornish.view``, and a saved
document sent to it from anything that speaks HTTP:

.. code-block:: bash

	curl -d @demo.json -H "Content-Type: application/json" \
	     -H "Authorization: Bearer $(cat ~/.cornish/view_token)" \
	     http://127.0.0.1:8765/plot/demo

See :doc:`api_plotting` for who can read and write, and for serving plots from a
Flask application.
