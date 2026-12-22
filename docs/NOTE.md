# How much relative accuracy does a coarse datum transformation lose? A technical note

Geospatial Machines, December 2026. This note sums up two rounds of measurement and the library that came out of them. The last section says where the numbers come from, and which of them a reader can check.

## 1. The question

A datum transformation can be done with a national grid of shifts, or coarsely, with a handful of parameters: typically a 7-parameter Helmert transformation. The coarse way can be metres off in position. But two nearby points are off by almost the same amount, so the distance between them, the direction from one to the other, and the area of a parcel are much less wrong than the positions are.

How much less? And can a number be put on it beforehand: an upper bound on what the coarse transformation adds to a distance, an area or a direction, compared with the grid?

The comparison is always between two computations: the coarse operation and the grid operation, both as PROJ 9.8.1 carries them out. It is not a comparison with the ground. A national grid has an error of its own, which none of the numbers here contain.

## 2. What was measured

**Round 1** took seven countries of Western Europe. For each, the coarse operation is the best one PROJ offers without a grid that has a stated accuracy, and the reference is the national grid. 10,000 random pairs of points per country at each of seven separations from 10 m to 20 km, onshore.

| Country | Coarse operation, stated accuracy | Position difference from the grid, median / largest | Local rate (ppm), median / largest |
|---|---|---|---|
| Belgium | BD72 to ETRS89 (2), 0.2 m | 0.10 / 0.34 m | 10.0 / 102 |
| Netherlands | Amersfoort to ETRS89 (8), 0.25 m | 0.06 / 0.23 m | 5.9 / 27 |
| Great Britain | OSGB36 to WGS 84 (6), 2 m | 1.69 / 4.99 m | 20.0 / 232 |
| France | NTF to ETRS89 (1), 2 m | 1.25 / 4.77 m | 13.3 / 64 |
| Germany (zone 3) | DHDN to ETRS89 (3), (4), (5), 1 m | 0.20 / 0.80 m | 5.9 / 38 |
| Switzerland | CH1903 to ETRS89 (1), 1.5 m | 0.70 / 1.78 m | 26.8 / 701 |
| Spain (6°W to 0°) | ED50 to ETRS89 (7), 1.5 m | 0.58 / 3.74 m | 15.9 / 232 |

The local rate is how fast the difference between the two transformations changes with position: 10 ppm is 10 mm per kilometre. Positions differ by decimetres to metres; distances over 100 m differ by 0.1 to 0.9 mm in the median and by at most 17 mm, and over 1 km by 1.4 to 9.4 mm in the median and at most 174 mm. Up to 1 km the median is 1.3 to 9.4 ppm of the distance.

**Can the stated accuracy alone give a bound on relative error?** Three such bounds were fitted on Belgium, frozen, and tested on the other six countries. The best of them was not exceeded by any of 420,000 test pairs, but at 1 km it is 3.2 times tighter than twice the stated accuracy at best, and in Great Britain it is looser. A bound from the stated accuracy alone was reliable in these countries and too loose to be of use beyond about 300 m.

**A bound from the grid itself** was not exceeded either (0 of 420,000; largest truth over bound 0.99), and up to 1 km it is 85 to 33,863 times tighter than twice the stated accuracy in the median. It needs one byte per grid cell.

## 3. The bound from the grid

Let `D` be the difference field: where the coarse operation puts a point minus where the grid operation puts it. For two points the two distances differ by at most the change of `D` between them. Where `D` is continuous along the segment, which it is inside one grid, that is at most the largest local rate of `D` along the segment times its length. Where the segment passes from one grid of a file to another, `D` can jump, and the jump has to be added (section 6).

PROJ applies these grids by bilinear interpolation. The Jacobian of a bilinear field is affine inside a cell, and the largest singular value of an affine family of matrices is reached at a corner, so the four corners of a cell bound the rate of a bilinear field exactly. The coarse operation and the two projections add a small smooth remainder, covered by a margin. A table holds the rate of every cell, rounded up. The segment is cut into short pieces; each piece takes the largest rate among the cells it can touch, times its length. The bound is the sum of these, plus a charge at every edge between grids, plus 0.1 micrometre for floating point.

Bounds for a direction and for the area of a polygon follow from segment bounds by plane geometry.

## 4. Round 2: five checks

- **More of the world.** PROJ holds 338 horizontal grid transformations that are not deprecated. The pipeline of round 1, unchanged, was run on 67 more pairs on 59 grids, 70,000 pairs each: New Zealand, the USA, Hawaii, Puerto Rico, Austria, Portugal, Australia and many regional grids. No pair was above the bound (largest truth over bound 0.995). 252 transformations were left out, most because PROJ has no operation without a grid with a stated accuracy for them (113) or because the grid is not on PROJ's server (93).
- **Does local information matter?** One number per operation (the largest rate anywhere) is 4.5 to 26 times looser than the table in the median up to 1 km. A table per block of about 10 km is 1.0 to 2.9 times looser, at about a hundredth of the size.
- **Table against grid.** The grid file is only 2.7 to 11.7 times the size of its table, and it gives the exact answer at the same speed. **Where the grid is at hand, use the grid.** The table helps in two narrow cases: data that were already transformed coarsely, whose distances someone must now trust or distrust; and software that cannot carry or fetch grids. As a yes-or-no test it works for short figures: at a tolerance of 1 cm the bound shows 99.7% of pairs of 100 m to be fine (all of them are), but only 41% at 1 km (78% are).
- **A bound on the margin by argument alone** was not achieved in round 2. It was taken up later, for the library (section 6).
- **Licences.** For 21 of 25 grids or families the licence clearly allows derived data; Brazil's is share-alike; the national German grid's licence does not mention derived data.

## 5. A correction of wording

The first reports of this work, which are not published, said that positions "exceed" the stated accuracy, and in one place that it is "not a maximum". That reading does not follow. A stated accuracy in the EPSG registry belongs to an operation within its scope. Where a coarse operation and a grid differ by more than that figure, positions *differ from the grid by more than the stated accuracy*; this does not make the stated accuracy wrong.

Australia shows it. GDA94 to GDA2020 (1), EPSG:8048, is stated at 0.01 m for "GDA94 coordinates that have been derived through GNSS CORS". EPSG:8447, the grid with a distortion model, is for coordinates "derived from survey control monuments". The two differ by up to 1.97 m in position. That is the size of the distortion model, a difference between two transformations with different scopes.

## 6. The library

`gridbound` ships the tables and answers three questions offline: a bound on the error of a distance, of a direction, of an area, if the coarse operation is used in place of the grid. Where it has no bound it returns none, with the reason; it never returns a number that the table does not support. Release 0.2 adds direction and area, grid files with several grids (tiles, and sub-grids inside a parent), the opposite direction for files with one grid, and a margin whose constants are bounded by interval arithmetic.

**What the work on 0.2 found first.** Three pairs of 10 m laid across an edge between two grids of one file exceeded their bound, by 1 to 2 micrometres (largest truth over bound 1.73). PROJ widens the extent of each grid by 1e-5 of a cell and holds the grid's edge value in that sliver; the table had charged the jump between the grids on the edge line only. Random pairs of 10 m and longer had not found this, and could not: the sliver is 1e-5 of a cell wide. Three things were added after those pairs were seen: a charge at edges between grids derived from PROJ's rule, with an argument for why it covers every point of the edge; targeted tests at every structural boundary of a table, with pairs down to 1 mm; and pair lengths of 1 cm and 1 m among the random pairs. The first release was checked and gives no bound in the places concerned.

**Validation** is therefore by random pairs plus targeted tests at structural boundaries. The rebuild makes 369 tables, of which 337 ship. Each was checked against PROJ on 90,000 random pairs for distance and direction and on 30,000 random polygons for area; two tables of a single cell in Alaska hold no pair of 20 km and were checked on 80,000. On the full tables that is 20,947,550 pairs and 6,988,385 polygons, with 1,456,689 pairs laid across edges between grids and 3,260,401 pairs of the targeted tests. None was above its bound.

A count of random pairs with none above is a statement about those pairs, and no more.

**An interval-checked margin.** For 137 of the 233 full tables, all of the forward direction, and for their block tables (222 of the 369 tables in all), the margin is no longer estimated. Interval arithmetic on Taylor expansions of the formulas bounds, block by block, the second derivatives that the margin has to cover, under eight stated assumptions (`docs/PROOF.md`). Three things are to be kept apart: the constants of a block, which are interval results; the rate of a cell and the bound of a query, which are computed from them in ordinary double precision with allowances and are not enclosed (assumption A8); and the check of the final numbers against PROJ, which is empirical. A result from such a table, on a path that pays no charge at an edge between grids, is labelled `interval-checked`; every other result is labelled `empirically validated`. The first label says how the constants of the margin were bounded. It is not a proof of the number returned: that number is computed in double precision without an error analysis (A8), and how far PROJ's inverse projection is from the exact one was measured at points, not bounded (A5). The argument has been read by AI models and by no person. A first reading, in a separate session, checked the lemmas, the proposition, the chain-rule expansion, direction and area by hand; compared `Margin.cell_ab`, `cell_rates` and the block indexing with the text; and tested `|D(q) − D(p)| ≤ B` directly on 133,992 pairs of 10 such tables in 8 countries with its own code on PROJ 9.5.1: none above, largest 0.9946 of the bound. It did not read the projection formulas or the jet arithmetic line by line. A second review, by an AI model that had the documents and not the code, made 22 findings (`docs/proof/REVIEW.md`). They led to conditions now stated, to one more assumption, to three more checks in the builder and one more targeted test, and to no change of any rate. This note claims no more for the argument than that it was carried out, read as described, and that the attempts to break it failed. It is about the formulas PROJ implements, with bilinear interpolation of the grid, relative to the grid. It is not about PROJ's last floating-point digits and not about the ground. A result whose path touches an edge between two grids stays "empirically validated", as do the tables for the opposite direction. The interval-checked margin costs little: the sum of the rates of a table rises by 1.2% in the median and by 13.7% at most. Attempts to break the argument, in the cells where it has least room, found nothing above its bounds (69,721 cells and 2.57 million short pairs on the 137 tables; the largest measured value is 0.99996 of its bound). A first version of that check reported eight tables as broken. It had measured across lines where PROJ changes from one grid of a file to another, where the argument claims nothing and the table charges a jump; the check was corrected, not the argument.

## 7. Limits

- The bound is relative to the grid as PROJ 9.8.1 applies it. Below a few millimetres it is a statement about software: no agency states the relative error of its grid.
- A table belongs to one coarse operation, one grid file (by hash), one pair of projected systems and one direction. When a table is used, the library compares the operation's definition with the one the installed PROJ gives, and returns no bound where they differ. Where an operation has tables against several grid files, the default is the first grid, in PROJ's ranking, among the grids the package has a table for, and the result names it; PROJ itself may take another operation, depending on the grids installed.
- Two dimensions. Plane distances, directions and areas in projected systems.
- Most of PROJ's grid transformations have no table: no coarse operation with a stated accuracy, a grid that is not distributed, an interpolation the argument does not cover (NADCON5 is biquadratic), or a licence that does not allow it.
- The study does not show that anyone needs the number. It shows that the number can be had, and what it costs.
- We looked for an existing tool that gives such a bound and found none. That is not proof that there is none.

## 8. Related work

- **Equinor's `geodetic-engine`** (Apache-2.0) is a Python library for transforming coordinates under explicit rules: a datum change has to name its operation, and the result records the operation and the PROJ pipeline that ran, with the accuracy stored for the operation. It computes no bound of its own. It settles which operation is applied; `gridbound` says what the choice of a coarse one can cost in relative terms. (Read: the repository's README and licence file, December 2026.)
- **Brown, McCubbine, Featherstone, Gowans, Woods and Baran (2018),** "AUSGeoid2020 combined gravimetric–geometric model: location-specific uncertainties and baseline-length-dependent error decorrelation", *Journal of Geodesy* 92(12), 1457–1465. The model gives the separation between the GDA2020 ellipsoid and the Australian Height Datum, with an uncertainty for each location. The authors give a method for the relative uncertainty, that of the height difference between two points, resting on the principle that correlated errors cancel over a baseline, and report the model to be more accurate than third-order levelling beyond 3 km. That is the same cancelling of shared errors as here, for height differences, and given as an uncertainty, not as a bound. (Described from the abstract only, which names no statistic; the full text was not read.)

## 9. Where the numbers come from

**Section 6: this repository, where a reader can check them.** The validation totals are in `docs/VALIDATION.md`, taken from the headers of the tables; the interval-checked tables, their cost and the attempts to break the argument in `docs/proof/RESULTS.md` and `docs/proof/results.json`. `python -m gridbound.rebuild` makes the tables and the validation again. One number there cannot be made again: the three pairs above their bound, and the ratio of 1.73, were seen on a table under construction that was corrected before any release.

**Sections 2, 4 and 5: two rounds of measurement made before the library,** in December 2026, with PROJ 9.8.1. Each section says what was measured and on how many pairs. The programs and result files of those rounds are not published, so a reader cannot check these numbers here. They tell how the library came about; no table uses them.
