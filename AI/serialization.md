# Region text: DS9 and AST native (SPEC-02)

Tests: `source/tests/test_serialization.py` (needs the `regions` package, the
independent DS9 reader; CI installs it). STC-S is in `region.py`.

## AST text

`toAstString()` is the object's dump; `fromAstString()` reads exactly one region
and raises on anything after it. It is the storage format; pickle uses the same
dump and also keeps the Python attributes. After `fromAstString`, `.wcs` and
`.uncertainty` are `None` (the AST object still has its uncertainty), and a
circle cannot be dilated or scaled.

The round trip keeps the region, not the text: AST can read a polygon back with
its vertices reversed and `Negated` (so `isNegated`) flipped. Membership is
unchanged.

## DS9 (`region/_ds9.py`)

A region is written as include lines and "-" exclude lines, or raises. The rule:
the text names the same region of sky.

- Each leaf's boundary is taken from its defining points, in the frame it was
  defined in, and carried to ICRS through every mapping above it; sides get
  vertices until within 0.1 arcsec of great circles. A circle stays a circle
  only if its image is one. A leaf's sense (shape or everything else) comes from
  AST's membership at a point inside the shape, which covers both negation and
  winding.
- The tree is reduced to "union of shapes, without a union of shapes". Excludes
  take from every include, so a difference inside a union raises.
- The result is compared with `pointinregion` before it is returned: 1 arcsec
  (less for small shapes) either side of up to 24 places on each boundary. A
  sharp tip or thin sliver that only AST sees differently can pass. Longitudes are passed in [0, 360): a region
  mapped by something not periodic in longitude answers differently at -1, and
  raises.

Sky systems that depend on an observer or a date (`AZEL`, `GAPPT`,
`HELIOECLIPTIC`, unknown) raise.

A compound built by repeating `|` or `-` is as deep as the chain is long, and
`toDS9` recurses and dumps each subtree. Build a long union with
`a.union(*others)`, and take many shapes away at once:
`field - stars[0].union(*stars[1:])`.

What AST does that this works round:

- the members of a mapped compound stay in the frame before the mapping;
  `decompose()` alone gives the wrong positions;
- a mapped circle can become an `Ellipse`, which has no wrapper yet
  (`ASTCircle.regionWithMapping` to another sky system raises
  `UnsupportedASTClass`), and so does a mapped compound holding one.
