# Region algebra, the type registry, and compound repair (SPEC-03)

Implemented and merged to master (merge 384172d), against the frozen
`specs/SPEC-03A_algebra_design.md` in the machine-local design corpus
(`local_development/2026-07-09 Claude Fable project review/`). The suite also passes under
`-W error::DeprecationWarning`.

## What you can now write

```python
a | b        a.union(b, c, d)            # union; n-ary folds to a balanced tree
a & b        a.intersection(b, c)        # intersection
a - b        a.difference(b)             # a with b removed (a & ~b)
a ^ b        a.symmetricDifference(b)    # symmetric difference
~a                                       # negation: same class, not a compound
a.simplified()                           # AST's simplify(), registry-wrapped
circle.dilatedBy(30*u.arcmin)            # also circle + 0.5
circle.scaledBy(1.2)                     # also circle * 1.2, circle / 1.2
```

`+` between two regions **raises** (D4): its old base-class meaning was
intersection, which contradicted `ASTCircle.__add__`'s "grow the radius". Use
`&`. Raw `starlink.Ast` regions define no Python operators, so a raw left
operand reaches the reflected form; every reflected form preserves the order you
wrote, because the result's frame is the first-written operand's and `-` is not
commutative.

`ASTCompoundRegion` gained `components` (the two children, as COPIES),
`flattened()` (all leaves, iteratively, left to right), `operation`, and a real
`toPolygon()`. `componentRegions()` still works as a deprecated delegate.

## Three things that will bite you if you forget them

**1. AST does not refuse a sky × basic region pair.** At equal axis counts it
identity-maps the basic frame's native values *as radians* into the sky frame —
a pixel-frame circle at (50, 50) silently becomes a sky region near (50 rad,
50 rad), and containment, overlap, disc and mesh are all garbage with no
exception anywhere. `overlap()` even answers `NONE` rather than
`NO_FRAME_MAPPING`. Cornish gates this itself, on **every** construction path
including the plain `ASTCompoundRegion(regions=..., operation=...)` constructor,
and `overlapType` answers `NO_FRAME_MAPPING` for a mixed pair without consulting
AST. Operand coercion is region-only: a frame satisfies the gate's own checks,
so it must be rejected as a TYPE error at the boundary.

**2. AST's bounds machinery ignores negation; its membership machinery does
not.** `getregiondisc` and `getregionbounds` answer about the un-negated shape,
so `(~a).bounds` used to hand back `a`'s own box while `~a` covers the rest of
the sky. Where `.bounds`, `boundingBox()` and `boundingCircle()` return AST's
values, they probe just outside them and raise if the region has members
there. `ASTCircle.boundingCircle()`'s `return self` shortcut carried the same
hole and now refuses a negated circle.

**3. Tree shape is not cosmetic.** Every `Ast.CmpRegion` deep-copies its
operands, so a left fold re-copies the growing tree. Measured at n = 1000:
1.34 s to build left-folded versus 37 ms balanced, and `overlap`/`getregiondisc`
blow a two-minute budget versus ~8 s. `pointinregion` is shape-INsensitive, so a
regression test must watch build and overlap, not containment.

## AST defects found while building this

All verified live against AST 9.3.0 / starlink-pyast 4.0.1 / Python 3.13. The
first three are recorded in the frozen spec's Appendix B as corrections to it.

| # | defect | how it shows |
|---|---|---|
| 1 | `Ast.CmpRegion` **recognizes** the composition `(a & ~b) \| (~a & b)` and stores it as a native XOR node | so cornish cannot avoid building native XOR, `(a ^ b).operation` reads XOR, and the spec's plan for conformant STC-S output does not work |
| 2 | an XOR node **nested** inside another compound serializes to STC-S as a plain `Union` of its operands | `(a ^ b) \| c` writes as `Union ( a b c )`, a different region — membership differs at the a∩b overlap. A post-write text guard misses it; the guard here is structural |
| 3 | `getregionmesh(SURFACE)` is **negation-blind for `Ast.Box`** — and only for Box | a negated box's interior mesh is the un-negated box's, 0 of 195 points of which are members; Circle, Polygon and CmpRegion all honour negation |
| 4 | AST's **spherical-polygon `pointinregion` has isolated, measure-zero True answers outside the polygon** | one sits on the ordinary FITS-field polygon of a 512×512 TAN header: (31.357°, 44.016°) reads True for a 0.36°-radius polygon while every neighbour 0.02° away reads False. This is why every escape probe is corroborated by four neighbours |
| 5 | AST reads and writes STC-S `Difference` as the **symmetric** difference | IVOA STC 1.33 defines it as asymmetric (`R1 AND NOT R2`) and says explicitly it is not symmetrical. `toSTCS()` refuses to emit it; `fromSTCS()` warns (`STCSDifferenceWarning`) and still parses. Ready-to-post report: `local_development/ast_stcs_difference_bug_report.md` |

Pre-existing cornish bugs the spec had already identified and this work fixed:
leaf `toPolygon()` was negation-broken in **both** leaf classes (`ASTCircle` had
no orientation logic at all; `ASTBox`'s `containsPoint(centre)` guard tested the
freshly built, never-negated polygon against the box's own structural centre and
so was trivially always True), and `ASTFrame.isSkyFrame` answered `False` for
every `ASTFrameSet` on a sky frame and every `ASTRegion` defined on one.

## `toPolygon()` on a compound: what it refuses, and why

The boundary mesh is split at its seams into per-component arcs, the arcs are
chained into loops, and the single loop becomes the polygon. Every step is a
heuristic over a finite sample, so the output is CHECKED, not trusted: the
compound's own interior mesh must lie inside the polygon and its complement's
outside it. Without that post-condition an ordinary two-circle union at
`npoints=8` returns a polygon that disagrees with the compound almost
everywhere.

It raises rather than guessing when:

- the compound is empty. Two conduct classes: the disjoint-AND class returns a
  BAD bounding disc, but `a - a` / `a ^ a` return a **finite** disc of about the
  operand's scale and a full, ordinary-looking boundary mesh — only the SURFACE
  mesh's `Ast.NPTIN` gives it away;
- the boundary is more than one loop, or is pinched at a crossing point
  (`RegionNotConnected`) — but only when the arcs are resolved well enough to
  support that claim; under-resolved sampling says "increase npoints" instead of
  asserting a topological fact about a region that may well be connected;
- the sample cannot support verification at all.

A pinch joins two lobes of the boundary loop. Loop vertices fewer than 11
steps apart (`_LOCAL_MEDIAN_WINDOW`) are never a revisit, so the acute tips of
a connected crescent
(`ASTCircle(center=[10,10], radius=2) - ASTCircle(center=[11,10], radius=2)`)
and the notches of two barely overlapping circles polygonize. Truly disjoint
pieces still raise `RegionNotConnected` (more than one loop).

Known limitations, loud rather than silent: a union of two boxes sharing a
corner cannot be chained (their arcs do not meet endpoint-to-endpoint), and a
very thin lens can read as pinched at a given `npoints`. A pinch whose smaller
lobe holds fewer than 11 loop vertices is not flagged as a revisit (a loop of
fewer than 22 vertices never is); nothing but the polygon-versus-region
post-condition (untested for this case) guards such a polygon. Turning a small
circle into a polygon of 5 or 6 points can raise `ValueError` (the interior
probe falls outside so few vertices); 7 or more points work.

On a sky frame, `bounds` of a circle, polygon or compound region, and
`boundingCircle()` of a polygon or compound, are computed by cornish from the
boundary as arcs of circles (`region/_sphere_bounds.py`), not by AST, whose
polygon bounds are those of the vertices and whose intersection bounds and discs
miss the corners. A side of a polygon is a great circle; a box is two caps about
the pole and two hemispheres. Bounds are exact to rounding; the circle is the
smallest under 90 degrees and holds the region above that. A box keeps AST's
bounds and disc, and so does a circle mapped by more than a change of sky
coordinates. A polygon or compound so mapped (e.g. a compound built in pixel
coordinates and mapped to the sky through a WCS) raises `ValueError`, as does a
compound holding a MOC that is not a union; such a union is bounded by the cover
of its members' bounds. A compound that is not a union and holds a polygon
whose sides cross each other raises too. A mapped region is checked against AST's boundary mesh
before its arcs are believed. A pole is asked about through the positions round
it, not at it: it can lie on a side of a member that is not boundary of the
whole. An empty region raises, and so does one that is the outside of a shape:
a negated circle or box, a polygon covering more than a hemisphere, and the
compounds that follow from those (`a | ~b`).
A region with every longitude reads lower == upper longitude.
`boundingBox()` of any region on a sky frame builds the box from centre and
corner (`_sky_box_from_frame_bounds`), which describes a box across RA=0
correctly; two opposite corners would read it as the complementary box. A region
covering every longitude raises `ValueError` there; its raw bounds run longitude
0 to 2pi, whereas a zero-width meridian region, even one ending at a pole, has
equal raw longitudes and keeps its box. Regions on a non-sky frame keep the
two-corner box and AST's bounds, which fall short at the corners of an
intersection (two radius-10 circles 10 apart: y to 8.607, not 8.660).

`ASTBox.toPolygon` adds vertices along a sky box's constant-latitude sides, in
the frame the box was defined in, until the polygon is within `maxerr` (0.1
arcsec) of them; meridian sides and a side on the equator get none, and the box
itself gets no points (a pole to pole box, which has no such side, gets one on
each meridian side). A box covering every longitude raises `ValueError`. `fromFITSHeader` does not use it: a footprint whose pixel
box AST maps to a sky box gets the four corners alone.

Note `MeshSize` applies **per component**, so an n-leaf union at `npoints=200`
yields roughly n × 200 boundary points, and setting it on a parent propagates
into its children (they are live).

## MOC limits

`astAddRegion` can return a wrong map with no error: nearly the whole sky, or
about twice the region, for a side on or near longitude 0, 90, 180 or 270 (at
some orders and not others), and an empty map for a region covering all but a
part too small to hold a cell centre.
`region/_moc_check.py` checks every MOC made from a region against it (area for
boxes and polygons; positions clear of the boundary for all), retries with the
sides moved 1e-5 degrees inward (the region AND its two copies shifted east and
west), and raises `IncorrectMOC` if that fails too (also for a self-crossing
polygon whose crossing is at a vertex lying on another side, which the area
check does not recognize as crossing), as it does for an eastern
side 1e-5 degrees or more past such a meridian and for the second fault. A part smaller
than a `min_order` cell that AST misses is refused the same way.

AST starts from a grid of cells of order `MinOrder` and misses what falls
between their sample points; its default (`max_order - 5`) leaves a one-degree
circle at order 8 empty more often than not, so `ASTMoc` uses `max_order - 1`
unless `min_order` is given. A cell then belongs to the MOC when its centre is
in the region, except that a circle of radius under one cell can get no cell
and a shape narrower than one cell loses some: `add` says nothing when that
happens. The time and memory grow with the area of the region's bounding box,
about a second and 10 MB per million cells of `max_order`, so large regions at
high orders, and far-apart pieces of one compound, are expensive. This is why
`boundingCircle()`'s error text does **not** point users at `toMoc()` for
negated geometry. AST segfaults adding a region to a MOC of order 0, and
adding one under about 1.1 arcsec in radius to a MOC with no order, both of
which `ASTMoc` refuses. Not guarded (hand-built pyast regions only): a sky
region that small with an extra non-sky axis (`Ast.Prism`) still segfaults, and
a region with no bounding disc, such as a half-sky `Ast.Interval`, gets order 0. `Negated` changes a MOC's containment only, so `ASTMoc`
materializes the complement before reporting area, cells or serializations.

`fromImageMask` refuses an image with a selected pixel too thin for its
sampling cells, which happens beside the pole of a cylindrical projection. A
larger `max_order` helps at four times the time per order, and isolated pixels
there can stay out of reach.

## Latitude-first sky frames (a `DEC`, `RA` header)

AST's polygons there are not to be trusted for their side: some give the
outside for both windings, and `Negated` says nothing reliable. Footprints and
hulls are therefore built longitude-first and the winding, negated if need be,
chosen by testing points; one with a side under about an arcminute may be
refused.

`getregiondisc` of a circle, box, polygon or compound is wrong there, a polygon
that reports `Negated` has the whole sky as its bounds, and a compound may not
mesh. So `bounds`, `boundingBox()`, `boundingCircle()` and the `toPolygon()` of
a circle or compound rebuild the region longitude-first (`region/_axis_order.py`),
compare the two, and raise `ValueError` if they differ (a shape mapped from
other coordinates, or a box whose containment AST gets wrong). Results are in the
region's own axis order. `interiorPointMesh()`, `boundaryPointMesh()`,
`overlapType()` and `containsPoint()` are AST's own answers.

A latitude-first `ASTBox` with the default uncertainty and a centre at or south of
the equator can hold every latitude (AST's `astOffset2`, report in
`local_development/upstream-reports/skyframe-offset2/`).

## Image footprints (`fromFITSHeader`), either axis order

A footprint is right or it raises. `region/_footprint_check.py` judges it against
the header's WCS (`tran`, both ways), which uses none of AST's Region code:

- before any AST region is made, every sampled pixel must be on the sky and no two
  parts of the image the same place; otherwise AST 9.6.0 can end the process in
  `mapregion` (`box.c`, `Simplify`, an unchecked NULL);
- the finished polygon must hold the image and nothing else to within 1% of each
  image side.

So an image that goes round the sky, runs past a pole or off its projection, or has
edges far from great circles (a wide field of most projections other than TAN)
raises `ValueError`. There is no other way of building such a footprint.

- Membership in a returned footprint has AST's isolated wrong answers (defect 4
  below) at any size, and more of them for a side under about an arcsecond.
- AST maps some pixel boxes to a sky box, which the image need not be: the
  footprint is its four corners. Where that polygon does not reproduce AST's
  box, the footprint comes from the boundary mesh.
  Where it does, but misses the header's image by over 1% of a side, the header
  is refused: AST's `downsize`, on the mesh path, can end the process on some
  wide fields.
- AST's reading of the header is taken as the truth. For CAR it moves CRPIX on
  the wrong pixel axis of a latitude-first or rotated image whose reference point
  is far from it, so `channel/_car.py` checks every CAR reading (in
  `ASTFITSChannel.frameSet`, so frame sets as well as footprints) against AST's
  reading with CRPIX left as written, and uses that one when AST's gives a wrong
  position or covers less of the image (a frame set stored in the header in AST's
  own form is not checked). Of an image that straddles half a turn from its
  reference point, only the side AST or the header keeps has positions.
  `CarLin` is used only to find pixels a whole turn apart: its sky-to-pixel
  direction does not wrap longitude. A header with two CAR systems of which one is
  read wrongly raises.

## Review state

Silent-skip audit clean. Sonnet and Opus rounds closed dry. Codex reviewed
`f2c38bf..` in four rounds until its usage limit; Sonnet followed. A codex
reading of the final tip is still owed.
