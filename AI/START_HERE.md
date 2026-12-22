# START HERE

Cornish is a Pythonic OO wrapper around Starlink AST (via `starlink-pyast`), currently focused on regions and actively growing broader AST function coverage.

## What this is

Cornish wraps the C-flavored `starlink-pyast` interface to the Starlink AST library (world coordinate systems, coordinate transforms, regions on the celestial sphere, plotting) in a proper Pythonic object model. It accepts and returns Astropy objects where possible. The initial impetus was region support (polygons, circles, boxes, compound regions), but the broader goal is a complete OO wrapper around AST's C API surface — extending use cases and function coverage over time. It's a dependency of the Trillian and SciDD projects; not yet recommended for pipeline use, but increasingly mature for interactive use.

## Current state

- Regions (box, circle, polygon) are fairly mature and the primary use case so far.
- **SPEC-03 (region algebra, type registry, compound repair) is IMPLEMENTED and MERGED to master** (merge 384172d). Regions have an algebra (`|` `&` `-` `^` `~`, n-ary `union()`/`intersection()`, the named binary forms), `+` between regions is REMOVED (D4), and `ASTCompoundRegion` is repaired (`components`/`flattened()`, `operation`, a working `toPolygon()`, `simplified()` on every region). **Read `AI/region_algebra.md` before touching region code** — it carries the AST defects the work uncovered.
- Compound regions are usable. `toMoc()` remains the answer for coverage a polygon cannot represent (disjoint pieces, holes, symmetric differences); `toPolygon()` raises `RegionNotConnected` pointing there rather than inventing a shape.
- `ASTMoc` (IVOA Multi-Order Coverage maps): FITS reading (`NUNIQ` and `RANGE`) and writing, strings, `union`/`intersection`/`subtract`, `fromImageMask`; STC-S serialization (`region.toSTCS()` / `ASTRegion.fromSTCS()`). Tests in `source/tests/test_moc_stcs.py`. MOC is a format and a coverage type a user asks for, not the default way cornish holds, returns or saves a region. Coverage of parts narrower than a cell, and its cost: see "MOC limits" in `AI/region_algebra.md`.
- **SPEC-04 + SPEC-10 are MERGED to master (2026-07-10)**: the private `cornish/_pyast_bridge.py` module is the ONLY place unit/shape conversions happen (machine-enforced by `test_no_conversions_outside_bridge`); `cornish/enums.py` holds AST-welded enums; all exceptions descend from `cornish.exc.CornishError` (no bare `Exception` raised — gate-enforced); regions pickle via `__reduce__`; `fromFITSHeader` has a fast mapregion path and carries `.wcs`. Suite 379/379; review cycle closed dry across codex/sonnet/opus.
- **Plotting v2 and the browser viewer (SPEC-09 stages 0–1)**: `SkyPlot` in `cornish/plot/sky.py` drives `Ast.Plot` through the recording `GrfSequence` backend; SVG, JSON, browser and matplotlib are replays of that one command stream (D17). v1 (`cornish/plot/matplotlib.py`) is frozen and removed at 2.0. **Read `AI/plotting.md` before touching it.**
- `addPoints` accepts the full bridge input contract (SkyCoord/Quantity/bare degrees).
- FITS header handling (`ASTRegion.fromFITSHeader`, `channel/fits_channel.py`) is in active use; `ASTRegion.fromFITSHeader` works again as a dispatcher (the README's first example is valid).
- A full project evaluation + implementation-ready spec corpus (API gaps, C-vs-pyast verdict, recipes, plotting/`cornish-view` design) lives in `local_development/2026-07-09 Claude Fable project review/` (gitignored; machine-local; has its own local git repo). **Resuming that effort? Read its ORCHESTRATION board first** — it tracks what's done and the next action. All three design freezes are done (SPEC-04A 2026-07-09; SPEC-09A plotting/cornish-view 2026-07-10; SPEC-03A region algebra/registry/compound repair 2026-07-11, heavily reviewed — see ORCHESTRATION row 2 for its exact review state) — SPEC-03 is implemented and merged; the other specs' implementation phases remain. The SPEC-03A cycle also identified several live bugs in current region/MOC code (negated-region toPolygon/boundingCircle/MOC-add paths — repairs are frozen in that spec) — negated-region geometry is REPAIRED on master by SPEC-03. Implementing that spec proved five of its frozen claims wrong; the evidence is in the spec's own Appendix B and summarized in `AI/region_algebra.md`.
- The pyast kwarg-swallowing bug class (SPEC-04A §8; `unc=`/`oper=`/`frame=` silently dropped): FIXED here — all pyast constructor arguments are passed positionally (gate-enforced), uncertainties are delivered and a 1-arcsec default is materialized on sky frames. Before 2026-07-10 no cornish-built region ever carried its stated uncertainty to AST. Upstream bug report still to be filed (see local ORCHESTRATION loose ends).
- Version: see `source/cornish/version.py` (currently 1.1).

## Where things are

- `source/cornish/region/` — region classes (`region.py`, `box.py`, `circle.py`, `polygon.py`, `compound_region.py`)
- `source/cornish/channel/` — AST channel I/O, including FITS header handling (`fits_channel.py`)
- `source/cornish/mapping/` — coordinate mapping/frame code
- `source/cornish/plot/` — plotting v2 (`sky.py`, `serial.py`, `envelope.py`, `svg.py`, `palette.py`, `metrics.py`) plus the frozen v1 `matplotlib.py`
- `source/cornish/view/` — the plot daemon, Flask blueprint and browser renderer (`static/cornish-view.js`)
- `source/cornish/_registry.py` — the one place a pyast object becomes a cornish wrapper
- `source/tests/` — pytest suite (frames, polygons, fitschan, region algebra)
- `source/tests/test_documented_signatures.py` — every documented way of building each class, plus every no-argument member (SPEC-11 tier 1); add a case with any new class, factory or signature. `test_golden_values.py` holds the analytic and astropy goldens (tier 2)
- `.github/workflows/ci.yml` — CI: tests on Ubuntu and macOS, a `-W error::DeprecationWarning` job, a Sphinx build
- `docs/` — Sphinx docs source (published at readthedocs.io); `api_regions.rst`, `api_mapping_and_frames.rst`, `api_plotting.rst`
- `AST+Cornish Wish List.md` (repo root) — open work items / known gaps (NaN handling in `boundingCircle`, compound region support, exposing `getregionframeset`); treat this as the TODO list until it's folded into `AI/`

## Conventions a fresh session would otherwise violate

- **All coordinate unit/shape conversions go through `cornish/_pyast_bridge.py`** (`to_frame_units`/`from_frame_units` and the distance pair). Never write `deg2rad`/`rad2deg`/`.to(u.rad)` in package code — a test gate fails the suite if you do (angle-of-result lines are the only allowlisted exception).
- **Pass ALL arguments to pyast constructors POSITIONALLY** — pyast silently swallows unknown keyword arguments (verified victims: region `unc=` dropped, CmpRegion `oper=` always-OR, FrameSet `frame=` discarded). A test gate (`test_no_kwargs_into_pyast_constructors`) fails the suite on any kwarg into an `Ast.<Class>(...)` call. Uncertainty additionally is appended only when non-None (pyast rejects a positional `None`; D15) — the call sites carry comments saying so; do not "clean them up".
- **Values from fixed sets use the enums in `cornish/enums.py`** (OverlapType, RegionOperation, MeshType, …), not bare strings/ints; `cornish/constants.py` is a deprecated alias layer.
- **No bare `raise Exception`** — TypeError for wrong types, ValueError for bad values, `cornish.exc` subclasses for domain errors (SPEC-10 policy; AST-walk gate enforces the unraised-exception pattern too).
- Test channel/`FitsChan` objects (and parameters generally) with `is not None`, never truthiness — an empty `Ast.FitsChan`/astropy `Header` is falsy, and falsy-but-provided parameters must conflict or fail, never be silently ignored.
- **Wrapper setters route user values to AST through `ASTObject._setAttribute`** (quotes the value — astSet parses comma-separated settings lists — and chains `Ast.AstError` into `ValueError`). Never call `astObject.set()` with a user-provided value directly.
- **Integer-valued parameters route through `as_integer` (`source/cornish/_validation.py`)** (NumPy ints accepted, bools/floats rejected loudly). AST index parameters are 1-based; `Ast.BASE` (0) and `Ast.CURRENT` (-1) are AST sentinels, not Python-style indices.
- **Wrapping a pyast object in a cornish class happens in `cornish/_registry.py`, nowhere else**: wrapper classes register by decorator and dispatch is on `.Class`. A gate (`test_no_region_class_ladders`) fails the suite on any pyast `isa*()` call and on any function testing two or more distinct AST region/frame classes by isinstance; its banned set is derived from `starlink.Ast` at test time rather than enumerated.
- **Every AST-derived bound is verified before it is returned**: `getregiondisc`/`getregionbounds` ignore a region's negation, so `.bounds`/`boundingBox()`/`boundingCircle()` probe just outside the claimed bound and raise if the region has members there. Each probe is corroborated by neighbours — AST's spherical-polygon containment has isolated false-True points — so do not "simplify" either the probes or the corroboration away.
- **Nothing under `cornish/plot/` may import a server or transport library** — module level *or* function-local. A test gate (`test_plot_package_imports_no_transport`) fails the suite otherwise, with exactly two allowlisted function bodies (`SkyPlot.show`, `SkyPlot._live_post`). This is what keeps `render_svg` a pure call. See `AI/plotting.md`.
