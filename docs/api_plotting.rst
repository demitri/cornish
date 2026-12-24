Plotting APIs
=============

.. module:: cornish

See :doc:`examples_plotting` for examples.

A :class:`~cornish.plot.sky.SkyPlot` records what AST draws as a stream of
drawing commands. The SVG, the JSON document, the browser viewer and the
matplotlib figure are all replays of that one stream, so none of them needs
matplotlib except :meth:`~cornish.plot.sky.SkyPlot.to_matplotlib`.

SkyPlot
-------

.. autoclass:: cornish.plot.sky.SkyPlot
	:members:

.. autoclass:: cornish.enums.Marker
	:members:
	:undoc-members:

.. autoclass:: cornish.enums.LineStyle
	:members:
	:undoc-members:

Rendering a document
--------------------

A *document* is the dictionary returned by ``SkyPlot.document()``: the canvas
and every layer in the order it is drawn.

.. autofunction:: cornish.plot.svg.render_svg

.. autofunction:: cornish.plot.envelope.validate_document

.. autofunction:: cornish.plot.envelope.canonical_json

The browser viewer
------------------

``python -m cornish.view`` runs a server (standard library only) on
``127.0.0.1``, port 8765 unless ``--port`` says otherwise.

* A request whose ``Host`` header is not ``127.0.0.1`` or ``localhost`` with the
  served port is refused (403).
* Writing (``POST`` and ``DELETE`` on ``/plot/{id}``) needs
  ``Authorization: Bearer <token>``. The token is in ``~/.cornish/view_token``.
* Reading needs no token: any account on the same machine can see any plot, at
  ``/view/{id}``, ``/plot/{id}.json``, ``/plot/{id}.svg`` and ``/events/{id}``.

To serve the same routes from a Flask application, use the blueprint. It does
not check the ``Host`` header and its reads are open, so the application decides
who can reach it. Flask is not a dependency of cornish.

.. autofunction:: cornish.view.blueprint.flask_blueprint

.. autofunction:: cornish.view.server.serve

.. autofunction:: cornish.view.server.ensure_daemon

.. autoclass:: cornish.view.registry.PlotRegistry
	:members:

The earlier matplotlib interface
--------------------------------

``cornish.plot.matplotlib.SkyPlot`` is a separate, older class that draws
directly with matplotlib. It is not developed further and will be removed in a
later release.

.. autoclass:: cornish.plot.matplotlib.SkyPlot
	:members:
	:undoc-members:
	:inherited-members:
	:show-inheritance:
