
from __future__ import annotations # remove in Python 3.10
# Needed for forward references, see:
# https://stackoverflow.com/a/33533514/2712652

import logging
import numbers
from typing import Union, Iterator, Tuple

import astropy
import astropy.units as u

import numpy as np
import starlink
import starlink.Ast as Ast

from .region import ASTRegion, DEFAULT_UNCERTAINTY, _PLUS_REMOVED_MSG
from .polygon import ASTPolygon
from ..mapping.frame import ASTFrame
from ..mapping.frame.sky_frame import ASTICRSFrame
from .. import _pyast_bridge as bridge
from ..exc import UncertaintyUnknown
from .._registry import register_region

__all__ = ["ASTCircle"]

CENTER_EDGE = 0
CENTER_RADIUS = 1

logger = logging.getLogger("cornish")

@register_region("Circle")
class ASTCircle(ASTRegion):
	'''
	ASTCircle is an :class:`ASTRegion` that represents a circle.

	Accepted signatures for creating an ASTCircle

	.. code-block:: python

		c = ASTCircle(ast_object)     # where ast_object is a starlink.Ast.Circle object
		c = ASTCircle(frame=frame, center=center, edge_point=edge_point)
		c = ASTCircle(frame=frame, center=center, radius=radius)

	Points and the radius may be given in any of the bridge-accepted forms:
	SkyCoord (any system — converted), Quantities, or bare values read as
	degrees on sky frames and native units otherwise.

	:param ast_object: a circle object from the ``starlink-pyast`` module
	:param frame: a frame the circle is to be defined in — a cornish or ``starlink.Ast`` frame, frame set (current frame governs), or region; uses :class:`ASTICRSFrame` if `None`
	:param center: two elements that describe the center point of the circle in the provided frame
	:param edge_point: two elements that describe a point on the circumference of the circle in the provided frame
	:param radius: radius of the circle: a Quantity (angular, sky frames only) or a number (degrees on sky frames, native units otherwise)
	:param uncertainty: uncertainty of the boundary: a Quantity (angular, sky frames only), a number (degrees on sky frames), or a Region; omit for the 1 arcsec default (sky frames), or pass ``None`` explicitly for AST's internal default
	'''
	def __init__(self, \
				 ast_object:starlink.Ast.Circle=None, \
				 frame:Union[ASTFrame,Ast.Frame,astropy.coordinates.ICRS]=None, \
				 center:Union[astropy.coordinates.SkyCoord,Iterator]=None, \
				 edge_point:Union[np.ndarray,Iterator]=None, \
				 radius:Union[float,astropy.units.quantity.Quantity]=None, \
				 uncertainty:Union[None, float, u.Quantity, ASTRegion, Ast.Region]=DEFAULT_UNCERTAINTY):

		if ast_object is not None:
			if any([x is not None for x in [frame, center, edge_point, radius]]):
				raise ValueError("Cannot specify both 'ast_object' and any other parameter.")

			if isinstance(ast_object, Ast.Circle):
				# an externally-created circle: its uncertainty (if any) is unknown here
				super().__init__(ast_object=ast_object)
				self._uncertainty_unreadable = True
				return
			else:
				raise TypeError("The 'ast_object' provided was not of type starlink.Ast.Circle.")

		# check valid combination of parameters
		# -------------------------------------

		# make sure we have a frame we can work with
		if frame is None:
			ast_frame = ASTICRSFrame().astObject
		elif isinstance(frame, astropy.coordinates.ICRS):
			ast_frame = ASTICRSFrame().astObject
		else:
			ast_frame = bridge._unwrap(frame) # frame sets and regions are legal: the current/encapsulated frame governs

		if all([x is not None for x in [edge_point, radius]]):
			raise ValueError("Both 'edge_point' and 'radius' cannot be simultaneously specified.")
		if center is None:
			raise ValueError("The 'center' parameter must be set.")
		if all([x is None for x in [edge_point, radius]]):
			raise ValueError("Along with 'center', a 'radius' or 'edge_point' must be specified.")

		# input forms:
		#	CENTER_EDGE   (0) : circle specified by center point and any point on the circumference (p1 = [float,float], p2 = [float,float])
		#	CENTER_RADIUS (1) : circle specified by center point and radius                         (p1 = [float,float], p2 = float)
		p1 = bridge.to_frame_units(center, ast_frame, squeeze=True)
		if edge_point is not None:
			input_form = CENTER_EDGE
			p2 = bridge.to_frame_units(edge_point, ast_frame, squeeze=True)
		else:
			input_form = CENTER_RADIUS
			p2 = [bridge.to_frame_distance(radius, ast_frame)]

		if uncertainty is DEFAULT_UNCERTAINTY and not bridge.is_sky(ast_frame):
			uncertainty = None # the angular 1 arcsec default is meaningless on a basic frame; AST's internal default governs
		unc_region = bridge.as_uncertainty_region(uncertainty, ast_frame, p1)

		# pyast SILENTLY IGNORES the `unc=` keyword on region constructors and
		# rejects a positional None, so the uncertainty region must be appended
		# POSITIONALLY and only when non-None (SPEC-04A §8 / D15). Do not "clean
		# this up" into the kwarg form — it parses fine and silently drops the
		# uncertainty.
		args = (ast_frame, input_form, p1, p2) + ((unc_region,) if unc_region is not None else ())
		super().__init__(ast_object=Ast.Circle(*args), uncertainty=uncertainty)

	def __repr__(self):
		return "<{0}.{1} {2}: center={3}, r={4:0.6}>".format(self.__class__.__module__, self.__class__.__name__, hex(id(self)),
														self.center, self.radius)

	def _validateDilationOperand(self, value, operation:str):
		'''
		Shared validation for the dilation operators below; returns the numeric operand.
		'''
		if isinstance(value, (ASTRegion, Ast.Region)):
			raise TypeError(f"A region cannot be used to {operation} a circle; "
			                f"pass a number (or an angular Quantity on a sky frame).")
		if isinstance(value, bool) or not isinstance(value, (numbers.Real, u.Quantity)):
			raise TypeError(f"Cannot {operation} a circle's radius by an object of type '{type(value).__name__}'.")
		return value

	def _withRadius(self, new_radius) -> "ASTCircle":
		'''
		A new circle of this one's frame and centre with the given radius.

		The uncertainty must be threaded through explicitly: omitting it would
		re-run the D15 three-way default and silently replace the source
		circle's uncertainty with a freshly-materialized 1 arcsec one — turning
		an explicit ``None`` opt-out into a delivered default. Passing
		``self._uncertainty`` is faithful for all three states, because the
		DEFAULT_UNCERTAINTY sentinel passes through by identity.
		'''
		if getattr(self, "_uncertainty_unreadable", False):
			raise UncertaintyUnknown(
				"This circle wraps an AST region whose uncertainty cornish cannot read, so "
				"rebuilding it with a new radius would silently drop that uncertainty. Build "
				"the circle with ASTCircle(center=..., radius=..., uncertainty=...) instead.")
		new = ASTCircle(frame=self.frame(), center=self.centre, radius=new_radius,
		                uncertainty=self._uncertainty)
		new.wcs = self.wcs # single-parent operation preserves provenance (§2.3)
		if self.isNegated: # the constructor builds an un-negated circle; membership must not flip
			new.negate()
		return new

	def dilatedBy(self, distance:Union[float, u.Quantity]) -> "ASTCircle":
		'''
		A new circle with its radius increased by ``distance`` (negative shrinks).

		On a sky frame ``distance`` may be an angular
		:class:`astropy.units.Quantity` or a bare number read as DEGREES. On a
		basic frame it must be a bare number in the frame's native units — a
		Quantity's unit cannot be reconciled with unknowable native units (D12).

		This region is untouched; ``.wcs`` and the uncertainty are carried over.

		:raises TypeError: a bool or a region operand
		:raises ValueError: a Quantity on a basic frame, or a resulting radius
			that is not positive
		'''
		distance = self._validateDilationOperand(distance, "dilate")
		if bridge.is_sky(self.astObject):
			if not isinstance(distance, u.Quantity):
				distance = float(distance) * u.deg
			new_radius = self.radius + distance
			old_value = float(self.radius.to_value(u.deg))
			new_value = float(new_radius.to_value(u.deg))
			units = " deg"
		else:
			if isinstance(distance, u.Quantity):
				raise ValueError("A Quantity cannot dilate a circle on a non-sky frame: its unit "
				                 "cannot be reconciled with unknowable native frame units — pass a bare number.")
			new_radius = self.radius + float(distance)
			old_value, new_value = float(self.radius), float(new_radius)
			units = ""
		if not (np.isfinite(new_value) and new_value > 0):
			raise ValueError(f"Dilating a circle of radius {old_value:g}{units} by {distance} would "
			                 f"give a radius of {new_value:g}{units}; a circle's radius must be "
			                 f"positive and finite.")
		return self._withRadius(new_radius)

	def scaledBy(self, factor:float) -> "ASTCircle":
		'''
		A new circle with its radius multiplied by ``factor``.

		``factor`` is dimensionless, finite and positive. This region is
		untouched; ``.wcs`` and the uncertainty are carried over.

		:raises TypeError: a bool, a Quantity, or a region operand
		:raises ValueError: a non-positive or non-finite factor
		'''
		factor = self._validateDilationOperand(factor, "scale")
		if isinstance(factor, u.Quantity):
			raise TypeError("A circle's radius can only be scaled by a plain number, not a Quantity.")
		if not (np.isfinite(factor) and factor > 0):
			raise ValueError(f"A circle's radius can only be scaled by a positive, finite value (got {factor!r}).")
		return self._withRadius(self.radius * float(factor))

	def __add__(self, value):
		'''
		``circle + distance`` — documented sugar for :meth:`dilatedBy`.

		A region operand raises: ``+`` between regions was removed (D4), and its
		old base-class meaning (intersection) is what contradicted this
		dilation meaning in the first place.

		Note the deliberate asymmetry: ``5 + circle`` raises. The dilation
		operators are sugar for named methods, and sugar is not owed
		commutativity; the base-class message already points at ``dilatedBy``.
		'''
		if isinstance(value, (ASTRegion, Ast.Region)):
			raise TypeError(_PLUS_REMOVED_MSG)
		return self.dilatedBy(value)

	def __mul__(self, value):
		'''
		``circle * factor`` — documented sugar for :meth:`scaledBy`.

		:param value: numeric value to scale the radius by, e.g. 1.2 increases the radius by 20%
		'''
		return self.scaledBy(value)

	def __truediv__(self, value):
		'''
		``circle / factor`` — documented sugar for ``scaledBy(1 / factor)``.

		:param value: numeric value to divide the radius by, e.g. 2 decreases the radius by 50%
		'''
		value = self._validateDilationOperand(value, "scale")
		if isinstance(value, u.Quantity):
			raise TypeError("A circle's radius can only be scaled by a plain number, not a Quantity.")
		if not (np.isfinite(value) and value > 0):
			raise ValueError(f"A circle's radius can only be divided by a positive, finite value (got {value!r}).")
		return self.scaledBy(1.0 / float(value))

	@property
	def radius(self) -> Union[astropy.units.quantity.Quantity, float]:
		'''
		The radius of this circle region.

		:returns: for a circle on a sky frame, an :class:`astropy.units.Quantity`
			in degrees (a geodesic distance); for a circle on a basic (non-sky)
			frame, a bare float in the frame's native units — never labeled with
			a unit that AST does not know
		'''
		( center, radius, some_point_on_circumference ) = self.astObject.circlepars()

		r = bridge.from_frame_distance(radius, self.astObject)
		if bridge.is_sky(self.astObject):
			return r * u.deg
		return r

	@property
	def center(self) -> Tuple[float]:
		'''
		The center of this circle region (a synonym for :func:`self.centre`" for the Americans).

		Returns
		-------
		:returns: a tuple of points (x,y) that describe the centre of the circle, in degrees if a sky frame
		'''
		return self.centre

	@property
	def centre(self) -> Tuple[float]:
		'''
		The centre of this circle region, in degrees if a sky frame (native frame units otherwise).

		Returns
		-------
		:returns: a tuple of points (x,y) that describe the centre of the circle
		'''
		( center, radius, some_point_on_circumference ) = self.astObject.circlepars()

		return tuple(bridge.from_frame_units(center, self.astObject))

	def toPolygon(self, npoints=200, maxerr:astropy.units.Quantity=1.0*u.arcsec):
		'''
		Returns a new polygon region that approximates this circle in the same frame.

		The algorithm used in this method leads to the new polygon being fully inscribed by the
		originating circle; all points generated are on the circle's circumference. Although the
		default number of points is 200, typically a much smaller number (e.g. 20) is
		sufficient.

		A NEGATED circle polygonizes to the complement — the same boundary curve,
		wound the other way. That correction is what this method used to lack
		entirely: it had no orientation logic at all, so ``(~circle).toPolygon()``
		silently returned the UN-negated circle's polygon (§4.6).

		:param npoints: number of points to sample from the circle for the resulting polygon
		:param maxerr: accepted and ignored — the vertices lie exactly on the
			circle, so ``npoints`` alone governs fidelity
		'''
		view = self._longitudeFirst()
		if view is not None:
			return self._fromLongitudeFirst(view.toPolygon(npoints=npoints, maxerr=maxerr))
		points = self.boundaryPointMesh(npoints=npoints)
		return self._orientedPolygon(points)

	def boundingCircle(self) -> ASTCircle:
		'''
		This circle, which is its own bounding circle.

		A NEGATED circle is the one case this shortcut cannot serve: it is the
		complement of the circle, which no circle bounds. Returning ``self``
		there would hand back a "bound" that excludes everything the region
		contains — and would bypass the base class's verification entirely, so
		the check lives here rather than being inherited (§4.4).

		:raises ValueError: this circle is negated
		'''
		if self.isNegated:
			from .region import _NEGATION_BLIND_MSG
			raise ValueError(f"boundingCircle: {_NEGATION_BLIND_MSG} (This circle is negated, so "
			                 f"it covers everything OUTSIDE its own circumference.)")
		return self

	@property
	def area(self):
		'''
		The area of the circle within its frame (e.g. on a Cartesian plane or sphere). [Not yet implemented.]
		'''
		# see: https://math.stackexchange.com/questions/1832110/area-of-a-circle-on-sphere
		raise NotImplementedError()
