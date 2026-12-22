# Method

What the bounds are, why they hold, and what they depend on. The proof of the rate of a cell is in `docs/PROOF.md`, the evidence in `docs/VALIDATION.md`, and the short account of the study behind the library in `docs/NOTE.md`.

## The bound on a distance

Let `p` be a position in the source projected system. The coarse operation gives `C(p)` and the grid operation `R(p)`, both in the target projected system. The **difference field** is `D(p) = C(p) − R(p)`.

For two points the two distances differ by at most `|D(p) − D(q)|`, by the triangle inequality. Along the straight segment from `p` to `q` this is at most the integral of the local rate: the largest rate at which `D` changes, in any direction. If the rate is at most `ρ_k` in grid cell `k`,

    | distance by the coarse operation − distance by the grid |  ≤  Σ_k ρ_k · (length of the segment in cell k)  +  charges at edges between grids  +  1e-7 m.

The table holds `ρ_k`, one byte per cell. The last term is an allowance for floating-point rounding of coordinates of a few million metres; it was measured, not derived.

## The rate of a cell

PROJ applies each of these grids forward and bilinearly, in the geographic coordinates of the source datum. A bilinear shift has a Jacobian that is affine inside a cell, and the largest singular value of an affine family of matrices is reached at a corner. So the four corner values of a cell bound the rate of a bilinear field exactly.

The difference field is not exactly bilinear in a cell, and a cell is not exactly a parallelogram in the source system: the coarse operation and the two projections add a small smooth remainder. The rate stored is

    ρ = ( ρ_corner (1 + δ_B) + a/σ ) / (1 − δ),      δ = δ_B + b/σ,

with `ρ_corner` the largest corner rate, `σ` the smallest singular value of the Jacobian of the position at a corner, the least over the four corners (metres per cell: close to the shorter side for a cell that is nearly a rectangle, smaller for a sheared one; an earlier version of this text said "the shortest side", which the formula does not allow), `δ_B` how far the cell is from a parallelogram, and `a`, `b` bounds on the gradient of the remainder of `D` and of the position. The form of this expression follows by argument, given `a` and `b` (`docs/PROOF.md`, section 3). For `a` and `b` there are two kinds of table:

- **Interval-checked margin.** `a` and `b` come from bounds on second derivatives, obtained by interval arithmetic over the formulas PROJ implements. This is done where the module has the two projections and the Helmert form of the coarse operation. `docs/PROOF.md` gives the argument, its assumptions and the attempts to break it. The argument has been read by AI models and by no person. A first reading, in a separate session, did not go through the projection formulas or the jet arithmetic line by line (`docs/PROOF.md` says what it checked). A second AI review, of the documents without the code, is answered finding by finding in `docs/proof/REVIEW.md`.
- **Estimated margin.** `a = 8 r_D` and `b = 8 r_p`, where `r` is the largest remainder measured at the five midpoints of the cell. In sampled cells the gradient of the remainder was at most 5.7 `r`. This is the margin of release 0.1; it remains for the tables the interval check does not reach, and for the opposite direction.

Rates are rounded up to steps of 6%. A cell has no rate if a corner Jacobian is singular, if `δ`, with every allowance in it, is above one half, if the rate is not finite, or if it is above 2,677 ppm. The argument needs `δ < 1`; with `δ > 1` the formula gives a finite negative number, so a finite rate alone is no test. The limit of one half is for the arithmetic (`docs/PROOF.md`, assumption A8); the largest `δ` of a cell with a rate in this release is 0.18. The rate of a cell at the border of its grid is multiplied by 1.001 (see "Edges between grids").

## The segment

The segment is straight in the source projected system. It is cut into pieces of at most one eighth of the shortest cell side. Each piece takes the largest rate of every cell that the box spanned by its two ends touches, the box widened by a thousandth of a cell, which covers the slight curve of a straight line in geographic coordinates. That is the whole rectangle, not only the cells of the two ends: a piece across a corner passes through a third cell. A box that reaches over more than two cells in a direction gets no bound. Where a file has several grids, a piece takes the rates of every grid that PROJ can apply somewhere on it.

## Direction and area

Both follow from segment bounds by plane geometry, with the positions the coarse operation gives. The library runs the coarse operation itself, from the pipeline in the table's header; it needs no grid for that.

- **Direction.** The coarse operation puts two points at `c_a` and `c_b`; the grid operation puts them at `c − D`. The grid's vector differs from the coarse vector by `D(b) − D(a)`, of length at most the segment bound `B`. The angle between the two vectors is at most `asin(B / |c_b − c_a|)`. If `B` is not smaller than that length the bound is π, which holds for any two vectors that are not zero. If the coarse vector is zero there is no bound. `docs/PROOF.md`, section 5, gives the conditions on the computed length.
- **Area.** For a polygon, let `e_i` be the move of vertex `i` relative to an anchor vertex (coarse minus grid) and `c_i` the vertex as the coarse operation gives it. The two signed areas, with the vertices in the same order, differ by exactly `½ Σ e_i × (c_{i+1} − c_{i−1}) − ½ Σ e_i × e_{i+1}`, and the two areas (the absolute values) by no more, so by at most `½ Σ b_i |c_{i+1} − c_{i−1}| + ½ Σ b_i b_{i+1}`, where `b_i` is the segment bound from the anchor to vertex `i`. The anchor is the vertex nearest the centroid of the vertices; the bound needs a segment bound from the anchor to every vertex. For a polygon that crosses itself the area meant is the absolute value of the shoelace sum, not the region covered. The area is that of the polygon through the transformed vertices, not of the curved image of its sides. **The bound concerns exact areas.** It bounds the difference of the two areas as numbers, and says nothing about how either is computed. A plain shoelace sum `½ |Σ (x_i y_{i+1} − x_{i+1} y_i)|` on projected coordinates loses digits: in UTM the products are near 2e12 m², and double precision resolves them to about 2e-4 m², so one area can be off by that much and the difference of two by about 1e-3 m². For a polygon of a few square metres that exceeds the bound. Subtract a local origin (the first vertex) from every coordinate before summing; the rounding error of the sum is then at most `n (n + 3) u d²`, with `n` the number of vertices, `u = 1.1e-16` and `d` the largest coordinate difference from that vertex: 7e-15 m² for a square of one metre, 2e-9 m² for a triangle a kilometre long, whatever its area. It goes with the square of the polygon's extent, not with its area (an earlier version of this text said "below 1e-12 m²", which does not hold for a long narrow polygon). The library computes `area_m2` that way, and the validation computed its areas from coordinates relative to the first vertex. `tests/test_figures.py` shows both: the plain sum off by more than the area bound, the sum from a local origin within the rounding bound just given, for squares of a metre and for a triangle of five square metres a kilometre long.

## Edges between grids

A grid file can hold several grids: tiles side by side, or sub-grids inside a parent. This section says what a path pays for touching an edge between two of them, and why that covers every point of the edge. The rule and the tests of this section were added after three pairs on such an edge were found 1 to 2 micrometres above their bound (see `docs/VALIDATION.md`).

**PROJ's rule, from its source** (PROJ 9.8.1, `src/grids.cpp`; its copyright lines and its licence are in `NOTICE`). Which grid:

```cpp
#define REL_TOLERANCE_HGRIDSHIFT 1e-5
// HorizontalShiftGridSet::gridAt, and the same loop over children in HorizontalShiftGrid::gridAt
for (const auto &grid : m_grids) {
    const double epsilon = (extent.resX + extent.resY) * REL_TOLERANCE_HGRIDSHIFT;
    if (isPointInExtent(longitude, lat, extent, epsilon)) {
        return grid->gridAt(longitude, lat);
// isPointInExtent
if (!(y + eps >= extent.south && y - eps <= extent.north)) return false;
if (!(x + eps >= extent.west && x - eps <= extent.east)) return false;
```

and what value, in `pj_hgrid_interpolate`:

```cpp
if (indx.lam < 0) {
    if (indx.lam == -1 && frct.lam > 1 - 10 * REL_TOLERANCE_HGRIDSHIFT) {
        ++indx.lam;
        frct.lam = 0.;
```

(the same at the other three sides). In words: the extent of each grid is widened on all sides by `eps = (resX + resY) × 1e-5`; PROJ takes the first grid, in its order, whose widened extent holds the point, then the first such child, and so on; and in the sliver between the extent and the widened extent it uses the grid's value at the nearest point of its edge. So PROJ switches grids on the **widened line** of a grid, a sliver beyond its edge, and inside the sliver a grid's shift is its edge value, not its bilinear field continued.

**What the applied field can differ by.** Write `Λ` for an upper bound on the stretch of the target projection (metres per radian). Along a path, the difference field follows the bilinear field of one grid, except for three things.

1. *The switch.* Where the path crosses the widened line of a grid, the grid PROJ applies changes from one (`i`) to another (`o`). Both shifts are applied to the same point, so the difference field changes by at most `Λ × |shift_i − shift_o|` there. This is the mismatch of the two grids on the edge plus the change of the outer grid's shift over the sliver, taken together.
2. *The sliver.* Between its edge and its widened line a grid's shift is held at the edge value. It differs from the grid's bilinear field continued by the change of that field across the sliver. Write `u = eps/dlon` and `v = eps/dlat` for the width of the sliver in cells, `G` for the largest change of the shift along an edge of the border cell, and `T` for the twist of that cell: how much the change along an edge differs from the change along the opposite edge. Beyond one side the difference is at most `u G` or `v G`. **Beyond a corner the field is continued in both directions at once, PROJ holds the value of the corner node, and there is a mixed term:** the difference is at most `G (u + v) + u v T`. Earlier versions of this text gave `G (u + v)` alone, which is too small there. The mixed term is covered by what the builder charges: `T ≤ 2G`, and by PROJ's definition of `eps` (`(dlon + dlat) × 1e-5`) `u v = 1e-5 (u + v)` exactly, so `u v T ≤ 2e-5 × G (u + v)`; the builder charges `1.001 × G (u + v)`. A stretch of path in a sliver begins and ends with such a difference: twice that, times `Λ`.
3. *The rate in the sliver.* The rate of every border cell is multiplied by 1.001, for the path that runs in the sliver beyond it. **This factor is an allowance. It is not derived.** An earlier version of this text said that the corner argument and the margin both scale by at most `(1 + 2 × 1e-4)³` when the cell is enlarged by 1e-4 of itself; that was asserted and never shown. The rate formula divides by `1 − δ`, and its constants would have to hold on the enlarged cell. What does hold: the block constants of the interval-checked margin are computed on a box 1.01e-4 of a cell larger than the block on every side, so they cover the sliver; and `δ` is at most one half.

The **charge** of a border cell, for a side, is 1 plus 2: the largest switch along the stretch of the widened line that belongs to the cell, plus twice the sliver term.

**Why the charge covers every point of the edge, not only the points computed.** Take a stretch of the widened line on which PROJ applies one grid just inside and one grid just outside. Along it, each of the two shifts is piecewise linear in the coordinate along the line: a bilinear field is linear along any line parallel to an axis within a cell, and a shift held at an edge value is the grid's field on its edge. The breaks lie at node lines of the two grids. The pair of grids can only change where the line meets the widened bound of some grid of the file. So between two consecutive breaks (nodes of any grid of the file, or widened bounds of any grid) the difference of the two shifts is linear, and the length of a linear vector function on an interval is largest at one of its ends. The builder computes the difference at both ends of every such interval, for the pair of grids PROJ applies on that interval. That is the largest value on the whole line.

- *Different spacings:* the breaks are the nodes of both grids, so a fine grid beside a coarse one is covered node by node of the finer.
- *Corners, and more than two grids:* the widened line is followed past the corners of the grid, a sliver further. A different grid beyond a different part of a side is a different interval with its own pair. A piece of path near a corner touches two sides and takes the charge of both.
- *Cells very long in one direction:* PROJ holds a value only up to 1e-4 of a cell beyond an edge. The sliver is narrower than that as long as the sides of a cell, in degrees, differ by a factor of less than nine. At exactly nine the two are equal, and PROJ's two tests, one with equality and one without, would have to be told apart. The builder refuses a grid from a factor of 8.99. The largest in this release is 4.

**How often a piece pays.** A piece is at most an eighth of a cell long. It "touches" a side if it comes within a thousandth of a cell of it, ten times the widest sliver, so that every switch and every sliver of that side lies in pieces that touch it. A side is the image of a meridian or a parallel, a curve that bends one way, so a straight piece crosses its widened line at most twice: the piece pays **twice the charge of every side it touches**. If it touches one side only and goes from clearly inside to clearly outside, it crosses once and pays once. A piece that runs along an edge pays in every piece; such bounds are loose, never short.

**What is derived, and what is not.** Derived, for the formulas: the size of the switch at every point of a widened line strictly between two breaks; and the difference in a sliver, with the mixed term at corners. Not derived:

- *The factor 1.001 on the rate of a border cell* (point 3 above).
- *The single points where the pair of grids changes.* The builder computes the switch at both ends of every stretch, for the pair of grids of that stretch. At the end point itself PROJ's rule, which includes equality on a widened bound, can select yet another grid, for that one point, in particular where corners of nested grids coincide. Nothing is derived for a path that crosses a widened line exactly there.
- *How often a piece crosses.* The count of two crossings assumes that a side bends one way over an eighth of a cell. That is true of meridians and parallels in the projections used here and not shown in general. A piece that only touches a widened line, or lies on it, is not treated apart either; it pays the charge like any piece that touches the side.
- `Λ`. For tables whose target projection is in the module behind `docs/PROOF.md` it is bounded by interval arithmetic: the largest stretch over the window. For the others it is the stretch measured at 4,000 points of the area, times 1.02. The table header says which (`edges.stretch_bound`).
- The opposite direction. Run backwards, the grid operation is not one-to-one where PROJ switches grids, and nothing above was derived for it. A file with several grids therefore gets no table for the opposite direction.

A result whose path pays any charge is "empirically validated", whatever the table's margin: the charge is derived only in part, as listed. The targeted tests put pairs at each of these places, down to a millimetre long (`docs/VALIDATION.md`): on the edges, in the slivers on both sides, around the corners, and in the square beyond a corner where the mixed term arises (`corner_slivers`).

## The opposite direction

For a file with a single grid there is also a table from the new system to the old one. Its field is the coarse operation run backwards minus the grid operation run backwards, as a function of the position in the new system. It is laid out on the same cells: the position of a lattice point is where the grid operation puts it, and the field there is where the coarse operation, run backwards from that position, lands relative to the lattice point itself. A query point in the new system is placed in a cell through the coarse operation run backwards, which can miss the true cell by a known slack; every lookup is widened by that slack, and no such table is built where the slack exceeds a quarter of a cell. These tables have the estimated margin, a floating-point allowance of 1e-6 m (PROJ inverts a grid by iteration), and are "empirically validated".

## The two kinds of result

Every result says which it is.

- **`"interval-checked"`:** the table has an interval-checked margin and the path pays no charge at an edge between grids. It means that `a` and `b` rest on bounds of second derivatives obtained by interval arithmetic over the formulas PROJ implements, under the assumptions of `docs/PROOF.md`. **It is not a proof of the number returned.** The rate of a cell and the bound of a query are computed from those bounds in double precision, with allowances and without an error analysis (assumption A8), and how far PROJ's inverse projection is from the exact one was measured, not bounded (assumption A5). The argument has been read by AI models and by no person, and its projection formulas and jet arithmetic not line by line (`docs/PROOF.md` says what was checked). It is a statement about the formulas PROJ implements, relative to the grid; not about PROJ's last digits, and not about the ground.
- **`"empirically validated"`:** everything else. The bound rests on the argument above with an estimated margin, or includes a charge at an edge.

Either way the table was validated against PROJ before it was written, by random pairs plus targeted tests at structural boundaries (`docs/VALIDATION.md`), and a table is written only if nothing is above its bound.

## What the bound depends on

- Forward bilinear interpolation of the grid by PROJ (`hgridshift`), and PROJ's rule for choosing among the grids of a file.
- The PROJ version: its projections, its Helmert code, its database. Tables here: PROJ 9.8.1, EPSG v12.029.
- The grid file, by hash. Where an operation has tables against two grid files, the result names the one it is relative to; the default is the first grid, in PROJ's ranking, among the grids the package has a table for, and the caller can name another; PROJ itself may take another operation, depending on the grids installed (`docs/TABLES.md`).
- The coarse operation's parameters as that database holds them. The table records the whole definition, and a query compares it with the definition the installed PROJ gives; where they differ there is no bound (`docs/TABLES.md`).
- The pair of projected systems. The rate is per metre in the source system, of a difference in metres in the target system.
- Two dimensions; heights are not transformed.
- The margin, interval-checked or estimated, and the measured floating-point allowance.
- The grid as reference, not the ground.

## The validated area

A cell belongs to it if a point of it (its centre, else a quarter point) lies where PROJ applies the cell's own grid, onshore in the country or state (Natural Earth 1:10m map units, or states and provinces, drawn at 0.002°), inside the EPSG boxes of the source system, of the grid operation and of the coarse operation. The validation draws its points from these cells, and a query gets a bound only if all of its points lie in them. Along coasts and borders the area follows whole grid cells, so it can reach up to a cell beyond the line (about 10 km in France, 350 m in Belgium).

## Which operations a region gets

Every operation PROJ lists between the two systems that uses no grid, has a stated accuracy and is not a "ballpark" operation is a candidate. One gets a table if it has the smallest stated accuracy among the candidates whose EPSG box holds a validated cell. Its table then covers all validated cells inside its own EPSG box.
