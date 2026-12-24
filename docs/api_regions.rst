Region APIs
===========

.. module:: cornish

Classes that describe regions are documented here.

Keeping and exchanging regions
------------------------------

============  =======================================  ==========================================
Format        Methods                                  Use
============  =======================================  ==========================================
AST text      ``toAstString()``, ``fromAstString()``   keeping a region (a database column): its
                                                       shape, frame and boundary uncertainty, not
                                                       ``.wcs`` or the ``.uncertainty`` value.
STC-S         ``toSTCS()``, ``fromSTCS()``             exchange with VO services; no uncertainty
DS9           ``toDS9()`` (write only)                 showing a region in DS9
MOC           ``toMoc()``                              coverage and indexing; to a cell size
============  =======================================  ==========================================

``toDS9()`` writes circles, boxes, polygons, their unions and their differences,
in ``icrs``. A DS9 polygon side is read as a great circle, so the constant
declination sides of a box are written with as many vertices as keep them within
0.1 arcsec; the region itself stays a box. What the format cannot say raises
:class:`~cornish.exc.SerializationNotPossible`.

ASTRegion
---------

.. inheritance-diagram:: ASTRegion
   :parts: 1

.. autoclass:: ASTRegion
	:members:
	:undoc-members:
	:inherited-members:
	:show-inheritance:

ASTBox
------

.. inheritance-diagram:: ASTBox
   :parts: 1

.. autoclass:: ASTBox
	:members:
	:undoc-members:
	:inherited-members:
	:show-inheritance:

ASTCircle
---------

.. inheritance-diagram:: ASTCircle
   :parts: 1

.. autoclass:: ASTCircle
	:members:
	:undoc-members:
	:inherited-members:
	:show-inheritance:

ASTCompoundRegion
-----------------

.. inheritance-diagram:: ASTCompoundRegion
   :parts: 1

.. autoclass:: ASTCompoundRegion
	:members:
	:undoc-members:
	:inherited-members:
	:show-inheritance:

ASTMoc
------

.. inheritance-diagram:: ASTMoc
   :parts: 1

.. autoclass:: ASTMoc
	:members:
	:undoc-members:
	:inherited-members:
	:show-inheritance:

ASTPolygon
----------

.. inheritance-diagram:: ASTPolygon
   :parts: 1

.. autoclass:: ASTPolygon
	:members:
	:undoc-members:
	:inherited-members:
	:show-inheritance:



