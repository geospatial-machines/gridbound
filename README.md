# GridBound

**Research software, version 0.2.0. Bounds are relative to the grid, not to the ground. The proof document has been read by AI models. The code is licensed under Apache-2.0.**

Bounds on the distortion that a coarse datum transformation adds to distances, areas and directions.

A coarse coordinate transformation, such as a 7-parameter Helmert, can be far off in position and still nearly right in the distance between two nearby points. The package `gridbound` answers one kind of question, offline, from small tables:

> If I transform these points with this coarse operation instead of the national grid, by how much can a distance, a direction or an area between them differ from what the grid gives?

```python
from gridbound import distance_bound

r = distance_bound(
    source_crs=31370, target_crs=3812,            # Belgian Lambert 72 to Lambert 2008
    operation="BD72 to ETRS89 (2)",               # or its EPSG code, 15928
    point_a=(105000.0, 195000.0), point_b=(105100.0, 195000.0),
)
r.bound_m          # 0.001784: at most 1.8 mm on these 100 m
r.rate_ppm         # 17.84: the largest local rate along the segment
r.within(0.01)     # True: shown to be within 1 cm
r.kind             # "interval-checked": one of two kinds of result (see below what it means, and what it does not)
r.relative_to      # GridRef(name='be_ign_bd72lb72_etrs89lb08.tif', sha256='eb5cb182...')
r.grid_choice      # "the only grid with a table for this operation"
r.reason           # None; when there is no bound, bound_m is None and this says why
```

## Where the grid is at hand, use the grid

This is what the study behind the package found, and it comes first. If you have the national grid, apply it. It gives the exact answer, it corrects the coordinates, and it is as fast. The grids are not large either: the 24 grid files behind this release are 143 MB together, the 337 tables 21 MB.

The tables help in two narrow cases:

1. **Data that were already transformed coarsely.** You must now decide whether to trust their distances, directions or areas, and you cannot or will not transform them again.
2. **Software that cannot carry or fetch grids.**

As a yes-or-no test ("is the coarse operation good enough for my tolerance?") a bound works for short figures: up to a few hundred metres at 1 cm, a few kilometres at 10 cm. Beyond that it often cannot show what is in fact fine. `within()` returning `False` never means the difference is larger than the tolerance; it means the table cannot show that it is smaller.

## What the number means

- **A bound, relative to the grid.** The bound is on the difference between two computations by PROJ: the quantity with the coarse operation, and the same quantity with the grid operation. It is not a statement about the ground. A national grid has an error of its own, which is not in the bound.
- **Plane quantities.** Points are given in the source projected system. `length_m` and `area_m2` are the plane length and area there, and the bound is on the plane distance, direction or area in the target system.
- **The area bound concerns exact areas.** It bounds the difference between two areas as numbers. A plain shoelace sum on projected coordinates has a rounding error of its own. In UTM the products are near 2e12 m², which double precision resolves to about 2e-4 m²: one area can be off by that much (measured: 2.4e-4 m² for a square in Iowa), and the difference of two such sums by about 1e-3 m². For a small polygon that is more than the bound: in `tests/test_figures.py` the rounding of a plain sum alone exceeds the bound for 95 of 200 squares of one square metre. **Subtract a local origin first**, the first vertex for instance, from every coordinate; the rounding error of the sum is then at most `n (n + 3) u d²`, with `n` the number of vertices, `u = 1.1e-16` and `d` the largest coordinate difference from that vertex: 7e-15 m² for a square of one metre, 2e-9 m² for a triangle a kilometre long, whatever its area. It goes with the square of the polygon's extent, not with its area. `area_m2` is computed that way.
- **Two kinds, stated per result** in `r.kind`:
  - `"interval-checked"`: the table has an interval-checked margin, and the path pays no charge at an edge between two grids of one file. **What it means:** the constants behind the margin are bounded by interval arithmetic on the formulas PROJ implements, with the grid interpolated bilinearly, under eight stated assumptions (`docs/PROOF.md`). This covers forward tables whose projections and Helmert form that module has. **What it does not mean: it is not a proof of the number returned.** Only those constants are interval results. The rate of a cell and the bound of a query are computed from them in ordinary double precision, with allowances and without an error analysis, and how far PROJ's inverse projection is from the exact one was measured at points, not bounded. Nor is it about PROJ's last digits, about the ground, or about the opposite direction: it is a statement about the formulas, relative to the grid. The argument has been read by AI models. A first reading, in a separate session, checked the lemmas, the proposition, the chain-rule expansion, direction and area by hand; compared `Margin.cell_ab`, `cell_rates` and the block indexing with the text; and tested `|D(q) − D(p)| ≤ B` directly on 133,992 pairs of 10 such tables in 8 countries with its own code on PROJ 9.5.1: none above, largest 0.9946 of the bound. It did not read the projection formulas or the jet arithmetic line by line. A second review, by an AI model that had the documents and not the code, made 22 findings; `docs/proof/REVIEW.md` lists each and what was done.
  - `"empirically validated"`: the bound rests on an argument with one estimated margin (`docs/METHOD.md`) and on the validation below. All tables for the opposite direction are of this kind, and so is every result across an edge between grids.
- **Validation is by random pairs plus targeted tests at structural boundaries.** Every table was checked against PROJ on 90,000 random pairs of points (1 cm to 20 km) for distance and direction, on 30,000 random polygons for area, and on pairs placed exactly where the grid field or the table changes character: edges between grids and the slivers beside them, corners and the squares beyond them, cell edges, the rim of the grid, the edge of the validated area, the 180th meridian. Over the 369 tables the rebuild makes, 20.9 million pairs and 7.0 million polygons on the full tables, 1.5 million pairs across grid edges and 3.3 million targeted pairs: none above its bound (`docs/VALIDATION.md`). That is evidence, not a guarantee. Two one-cell tables in Alaska hold no pair of 20 km and were checked on 80,000 pairs.
- **Tied to one setting, and checked when used.** A table belongs to one coarse operation, one edition of one grid file (by its hash), one pair of projected systems, and the arithmetic of the PROJ version it was built with (9.8.1). A table records the operation's whole definition. The first time a table is used, that definition is compared with the one the installed PROJ gives for the same operation; if they differ, if PROJ no longer lists the operation, or if it does not know one of the two systems, there is no bound, and the reason says which. The check is on the definition. It cannot see a change in PROJ's arithmetic; the tests that compare with PROJ cover that, and they pass on PROJ 9.5.1 as on 9.8.1.

**The targeted tests exist because random pairs missed a case.** While this release was built, three pairs of 10 m across an edge between two grids of one file exceeded their bound, by 1 to 2 micrometres. Release 0.1.0 was checked and gives no bound in the places concerned: its tables stop a cell short of every grid edge. `CHANGELOG.md` gives the account.

## Three questions, one result

| Question | Function | Bound |
|---|---|---|
| distance between two points | `distance_bound(source_crs, target_crs, operation, point_a, point_b)` | `bound_m` |
| direction from the first point to the second | `direction_bound(...)`, same arguments | `bound_rad`, `bound_arcsec` |
| area of a polygon | `area_bound(source_crs, target_crs, operation, vertices)` | `bound_m2` |

Each has an array form (`distance_bounds`, `direction_bounds`, `area_bounds`) that takes many pairs or polygons and returns arrays, with nan where there is no bound. Every result has `kind`, `relative_to`, `grid_choice`, `table_version`, `reason` and `within(tolerance)`.

## Which grid a bound is relative to

Most operations have a table against one grid file. Some have tables against two or three: NAD27 in Canada has the national grid, a provincial grid in Saskatchewan and in Quebec, and south of the border the grid of the USA.

- **The default is the first grid, in PROJ's ranking, among the grids this package has a table for.** PROJ itself may take another operation, depending on the grids installed. The ranking is PROJ's (`pj_get_suggested_operation`, PROJ 9.8.1), applied at each point: of the grids whose area of use holds the point, the one with the smallest stated accuracy; of equal ones, the one with the smaller area. The area of use is the box EPSG gives the grid transformation.
- **There is no fall-back.** A question that names no grid is answered against the default grid of its points, or not at all. Where that grid's table has no bound, `bound_m` is `None` and the reason names a grid that has one, so that you can ask again with `grid=`. Where the points of one question have different default grids, there is no bound either.
- **The caller can name the grid:** `grid="ca_nrc_ntv2_0.tif"`, or its sha256. Then only that grid is asked. `grid_sha256=` asks in addition that the table was built on exactly that edition of the file.
- `r.relative_to` names the grid of a result and `r.grid_choice` says why it is that one. `grid_order(source_crs, target_crs, operation)` lists the grids of an operation in PROJ's ranking.

Two things follow, and both are worth knowing before you rely on a default.

- **The northern USA needs `grid=`.** The area of use of the Canadian transformation is a box that reaches down to 40°N, and there it ranks before the grid of the USA (stated 2 m against 5 m). Its table is validated in Canada only. So for the coarse operations that have a table against both grids, a question between 40°N and the border gets no bound by default, and the reason says to ask with `grid="us_noaa_conus.tif"`. That is 45% of the validated area of those US tables. South-east Alaska, east of 141°W, is in the same position (49% of the validated area of the Alaska tables concerned).
- **"Default" is a ranking among the grids with a table, not a statement of what PROJ does.** PROJ may know further operations for the same systems and rank one of them first, depending on the grids installed. In much of the conterminous USA, with the state HPGN grids installed, PROJ itself takes NADCON plus a state grid (stated 2.15 m) before NADCON alone (5 m), and there is no table for that. Where the first grid of an operation's ranking is the default, PROJ's own result was that grid's at every point tested (`tests/test_grids_and_operation.py`); for a later grid this does not hold everywhere. A bound is relative to the one grid named in `relative_to`, whatever PROJ would choose.

## No bound means no number

`bound_m` is `None` (nan in the array forms), and `reason` is one of:

| Reason | When |
|---|---|
| no table for this pair of systems | the two systems, in this direction, have no table |
| no table for this operation between these systems | the systems are known, the operation is not |
| only the block table of this operation is installed | Baden-Württemberg: ask with `table="block"`, or build the full table locally |
| no table of this variant for this operation | `table="block"` where there is no block table |
| no table for this operation against the grid named | when `grid=` is given |
| the default grid here, X, has no bound (the reason); Y has one: ask with grid="Y" | several grids have a table and the default one has no bound at these points; no other grid answers in its place |
| the points have different default grids | the points of one question lie in the areas of use of different grids |
| the table was built for another edition of the grid than the one named | when `grid_sha256=` is given |
| PROJ here defines the coarse operation differently from the one the table was built with | the check at run time |
| PROJ here does not list the coarse operation the table was built with | the same |
| PROJ here does not know one of the two coordinate systems of the table | the same; with PROJ 9.5.1 this is so for Puerto Rico's ESRI:103991 |
| the coarse operation could not be compared with PROJ's own here | the same |
| a point lies outside the validated area | the point is in the table but not in a cell where the table was validated: at sea, across a border |
| a point lies outside the table | |
| the points lie in different tables of this operation | for example in two UTM zones |
| the segment leaves the table / the segment crosses a cell without a rate | a cell above the ceiling of 2,677 ppm has no rate |
| the two points coincide / a polygon needs at least three vertices | |
| a coordinate is not finite | |

The validated area is the set of grid cells whose centre lies onshore in the country, state or province. All points must lie in it. A segment between them may cross other cells, as it did in the validation.

## What is in this release

`gridbound.available()` lists 203 operations between 104 pairs of systems, against 24 grid files; `docs/OPERATIONS.md` describes each. 143 are forward (old system to new) and 60 are the opposite direction, which exists for files with one grid.

| Region | From | To | Coarse operations | Opposite direction |
|---|---|---|---|---|
| Belgium | EPSG:31370 | EPSG:3812 | BD72 to ETRS89 (2) | yes |
| Netherlands | EPSG:28992 | EPSG:25831 | Amersfoort to ETRS89 (8) | no |
| Great Britain | EPSG:27700 | EPSG:32630 | OSGB36 to WGS 84 (6) | yes |
| France | EPSG:27572 | EPSG:25831 | NTF (Paris) to NTF (1) + NTF to ETRS89 (1) | yes |
| Switzerland | EPSG:21781 | EPSG:25832 | CH1903 to ETRS89 (1) | yes |
| Spain, UTM zone 30 | EPSG:23030 | EPSG:25830 | ED50 to ETRS89 (7), (8) | no |
| Austria | EPSG:31287 | EPSG:3416 | MGI to ETRS89 (1), (4) | no |
| Portugal | EPSG:27493, EPSG:20791 | EPSG:3763 | Datum 73 to ETRS89 (5); Lisbon (Lisbon) to Lisbon (1) + Lisbon to ETRS89 (3) | yes |
| Germany, Saxony | EPSG:3398, EPSG:3399 | EPSG:25833 | RD/83 to ETRS89 (1) | no |
| Germany, Baden-Württemberg (block table only, blocks of 0.25 km) | EPSG:31467 | EPSG:25832 | DHDN to ETRS89 (3) | yes |
| New Zealand | EPSG:27200 | EPSG:2193 | NZGD49 to NZGD2000 (2) | yes |
| Australia, GDA94 | EPSG:28349 to 28356 | EPSG:7849 to 7856 | GDA94 to GDA2020 (1), against the grid with distortion | no |
| Australia, AGD66 | EPSG:20249 to 20256 | EPSG:28349 to 28356 | AGD66 to GDA94 (4), (8), (9), (12), (19) | no |
| Australia, AGD84 | EPSG:20349 to 20356 | EPSG:28349 to 28356 | AGD84 to GDA94 (2) | no |
| USA, NAD27 conterminous | EPSG:26710 to 26719 | EPSG:32610 to 32619 | NAD27 to WGS 84 (4), (6), (12), (13), (80), (81), (82), (88) | yes |
| USA, Alaska | EPSG:26701 to 26709, 3370, 3371 | EPSG:32601 to 32609, 32659, 32660 | NAD27 to WGS 84 (7), (13), (14), (21), (22) | yes |
| Hawaii | ESRI:102114, ESRI:102115 | EPSG:32604, EPSG:32605 | Old Hawaiian to WGS 84 (3), (5), (7) | yes |
| Puerto Rico | ESRI:103991 | EPSG:32619, EPSG:32620 | Puerto Rico to WGS 84 (3) | yes |
| Canada, NAD27, national grid | EPSG:26707 to 26722 | EPSG:32607 to 32622 | NAD27 to WGS 84 (4), (6), (7), (10), (12), (13), (14) | no |
| Canada, Quebec, NAD27 | EPSG:26717 to 26721 | EPSG:32617 to 32621 | NAD27 to WGS 84 (12), (13) | yes |
| Canada, Saskatchewan, NAD27 and NAD83 | EPSG:26712 to 26714, 26912 to 26914 | EPSG:32612 to 32614 | NAD27 to WGS 84 (6), (13); NAD83 to WGS 84 (1) | no |
| Canada, Alberta, NAD83 | EPSG:26911, 26912 | EPSG:32611, 32612 | NAD83 to WGS 84 (1) | no |

**Baden-Württemberg ships as block tables only,** one in each direction. Its full table is 16 MB in each direction; the other 335 tables are 20 MB together. The full tables are built and validated by the rebuild and listed with their hashes; `docs/TABLES.md` says how to have them. Its blocks are of about 0.25 km, where the other block tables have 10 km, and each table is 641 kB. Against the full table its rate is looser by a factor of 1.7 in the median, 4.3 at 95% of the cells and 59 at most: 76.6 ppm in the median against 42.8 ppm, so about 8 mm on a line of 100 m against 4 mm.

**Not in this release, with the reason:**

- **Germany's national grid (BeTA2007).** Its licence does not say whether derived data may be passed on. `docs/LOCAL-BUILD.md` shows how to build the table from your own copy of the grid.
- **Brazil.** The grid's licence is share-alike (CC BY-SA 4.0), and a table would carry the same licence, which nothing in the package has (`docs/LICENSING.md`). The rebuild still builds and validates the tables, and keeps them apart.
- **Quebec, NAD83.** PROJ and this library's reading of the grid file disagree on which grid applies in one area, by up to 0.8 m; the five regions are left out.
- **Regions where PROJ lists no operation that uses the grid alone:** two Australian AGD66 zones, eight Brazilian zones.
- **Grids applied in geocentric coordinates or by a method other than a plain grid shift** (NADCON5, Puerto Rico's HARN), **heights, geodesic distances, other software than PROJ, correcting coordinates,** and the opposite direction for files with several grids.
- **Any statement of how often a bound holds.** There is the validation, and for some tables the interval check of `docs/PROOF.md`.

`docs/OPERATIONS.md` lists every region left out.

## Known limits

- **Two findings of the second review are open** (`docs/proof/REVIEW.md`). *Finding 6:* that a piece of a segment stays in the cells it is given rests on an assumption about the inverse projection, not on a certified region. *Finding 19:* there is no inventory of every operation the interval constants pass through, and of how each is enclosed.
- **Assumption A8 has no error analysis behind it.** The rate of a cell and the bound of a query are computed in double precision with allowances. That the allowances are larger than the rounding they stand for is assumed, with reasons, and not derived (`docs/PROOF.md`, section 6).
- **No bound north of 40°N in the USA without `grid=`,** for the coarse operations that have a table against the Canadian grid as well. The reason names the grid to ask with (see "Which grid a bound is relative to").
- **The four operations of Puerto Rico give no bound on PROJ 9.5.1,** the version pip installs for Python 3.10 and 3.11. That PROJ does not know the system ESRI:103991, and the reason says so.
- **A rebuild on another kind of processor does not give the shipped tables byte for byte.** They were built on Apple silicon. On Intel code a rate at the edge of a step can come out one step (6%) lower or higher (see "Install, test, rebuild").

## Position differences are information, not a verdict

For every operation `available()` also reports the stated accuracy, the largest position difference between the coarse operation and the grid, and the scope EPSG gives for both operations. This is information, not a bound.

A stated accuracy belongs to an operation within its scope. Where the two operations differ by more than that figure, positions *differ from the grid by more than the stated accuracy*. That does not make the stated accuracy wrong.

Australia shows why. EPSG limits GDA94 to GDA2020 (1), code 8048, stated at 0.01 m, to "GDA94 coordinates that have been derived through GNSS CORS", and names code 8447, the grid with distortion, for "GDA94 coordinates when localised distortion needs to be taken into account, e.g. if GDA94 coordinates were derived from survey control monuments". The two differ by up to 2.1 m in position. That is the size of the distortion model, a difference between two transformations with different scopes. The Australian tables answer: if code 8048 is applied to coordinates that belong to code 8447, how far can a distance, a direction or an area be off?

## Three worked examples

The scripts are in `examples/`, with their expected output; the test suite runs them.

**1. An area** (`examples/06_area.py`). A parcel of one hectare near Bern, surveyed in CH1903 / LV03, was converted to ETRS89 / UTM zone 32N with the 3-parameter operation, not with the grid CHENyx06.

```text
area in the source system     10,000 m2
bound on the area difference  0.58 m2  (58 parts per million of the area)
largest local rate on the way 23.9 ppm
kind                          interval-checked
relative to                   ch_swisstopo_CHENyx06_ETRS.tif
within 1 m2?                  True
within 0.1 m2?                False   (False: not shown to be within; it does not say the difference is larger)
```

**2. A direction and a length** (`examples/07_direction.py`). A boundary line of 250 m in London, in British National Grid, converted to WGS 84 / UTM zone 30N with the 7-parameter operation, not with OSTN15.

```text
length of the line            250 m
bound on the direction        5.9 seconds of arc (2.84e-05 rad)
  that is, across the line    7.1 mm at its far end
bound on the length           7.1 mm
kind                          interval-checked
relative to                   uk_os_OSTN15_NTv2_OSGBtoETRS.tif
direction within 10 seconds?  True
length within 5 mm?           False
```

**3. More than one grid** (`examples/08_which_grid.py`). First 200 m near Regina, NAD27 / UTM zone 13N to WGS 84 / UTM zone 13N with NAD27 to WGS 84 (13): the operation has a table against the grid of Saskatchewan and one against the Canadian national grid. Then 200 m south of Tacoma, zone 10N, with NAD27 to WGS 84 (6): the Canadian grid is the default there and its table has no bound, so there is none until the grid of the USA is named.

```text
Regina. Grids with a table, in PROJ's ranking: ca_nrc_SK27-98.tif, ca_nrc_ntv2_0.tif

grid asked for: (none: the default)
    bound 5.7 mm on 200 m, relative to ca_nrc_SK27-98.tif (interval-checked)
    why this grid: the default: the first grid, in PROJ's ranking, among the 2 that have a table and whose area of use holds the point (smallest stated accuracy first, here 1.5 m; of equal ones, the smaller area). PROJ itself may take another operation. Other grid: ca_nrc_ntv2_0.tif (2 m)

grid asked for: ca_nrc_ntv2_0.tif
    bound 4.5 mm on 200 m, relative to ca_nrc_ntv2_0.tif (interval-checked)
    why this grid: the grid named in the question

grid asked for: us_noaa_conus.tif
    no bound: no table for this operation against the grid named

South of Tacoma. Grids with a table, in PROJ's ranking: ca_nrc_ntv2_0.tif, us_noaa_conus.tif

grid asked for: (none: the default)
    no bound: the default grid here, ca_nrc_ntv2_0.tif, has no bound (a point lies outside the table); us_noaa_conus.tif has one: ask with grid="us_noaa_conus.tif"

grid asked for: us_noaa_conus.tif
    bound 6.4 mm on 200 m, relative to us_noaa_conus.tif (interval-checked)
    why this grid: the grid named in the question
```

Two grids, two bounds: a bound is relative to a grid, and the grids differ from each other.

## Command line

```bash
gridbound bound 31370 3812 "BD72 to ETRS89 (2)" 105000 195000 105100 195000 --tolerance 0.01
gridbound bound 27700 32630 1314 530000 180000 530250 180000 --direction
gridbound area 21781 25832 1646 600000 200000 600100 200000 600100 200100 600000 200100 --json
gridbound list
gridbound rebuild --help
```

`--table block`, `--grid`, `--grid-sha256` and `--tables FOLDER` are as in Python. The exit status is 0 when there is a bound and 1 when there is none; the reason is printed.

## MCP server

`gridbound-mcp` is a small server over stdio that offers the same functions as tools. It holds no language model and calls none; it reads the same tables. A client that reads the usual configuration file can start it with `uvx`, which fetches the package by itself:

```json
{
  "mcpServers": {
    "gridbound": {
      "command": "uvx",
      "args": ["--from", "gridbound[mcp]", "gridbound-mcp"]
    }
  }
}
```

With `pip install "gridbound[mcp]"` the command is `gridbound-mcp`, without arguments.

| Tool | What it returns |
|---|---|
| `list_operations` | the pairs of systems and the coarse operations that have a table, and the grid each is compared with |
| `distance_bound` | the bound for the distance between two points, in metres |
| `direction_bound` | the bound for the direction from the first point to the second, in radians |
| `area_bound` | the bound for the area of a polygon, in square metres |
| `grid_order` | the grids an operation has a table against, in PROJ's ranking |

**An example question to the client:** "A line runs from (105000, 195000) to (105100, 195000) in Belgian Lambert 72. I convert it to Lambert 2008 with BD72 to ETRS89 (2) instead of the national grid. By how much can its length differ from what the grid gives?" The client calls `distance_bound` and gets 1.784 mm, relative to `be_ign_bd72lb72_etrs89lb08.tif`.

**A result without a bound comes back with `bound: null` and its `reason`.** The instructions the server gives the client say that such a result is not to be replaced by a guess.

## More

- **The block table:** `table="block"` uses the largest rate per block of about 10 km (0.25 km for Baden-Württemberg) instead of one rate per grid cell. It is much smaller and looser, and near a cell without a rate it more often has no bound. It was validated on the same pairs as the full table. Where a grid cell is itself about 10 km there is no block table.
- **Your own tables:** `gridbound.use_tables(folder)`, or the environment variable `GRIDBOUND_TABLES`. `docs/LOCAL-BUILD.md` builds a table from a grid you hold.
- **Maps:** `docs/maps/` has 50 maps of the local rate, one for each forward operation and grid file (all its zones together), as PNG and as a compact data file a web page can draw.

## Related work

We found no existing tool that gives a bound of this kind. Two works are close in subject:

- **Equinor's `geodetic-engine`** (Apache-2.0) is a Python library for transforming coordinates under explicit rules: a datum change has to name its operation, and the result records the operation and the PROJ pipeline that ran, with the accuracy stored for the operation. It computes no bound of its own. It settles which operation is applied; `gridbound` says what the choice of a coarse one can cost in relative terms. (Read: the repository's README and licence file, December 2026.)
- **Brown, McCubbine, Featherstone, Gowans, Woods and Baran (2018),** "AUSGeoid2020 combined gravimetric–geometric model: location-specific uncertainties and baseline-length-dependent error decorrelation", *Journal of Geodesy* 92(12), 1457–1465. The authors give a method for the relative uncertainty of the height difference between two points, resting on the principle that correlated errors cancel over a baseline. That is the same cancelling of shared errors as here, for height differences, and given as an uncertainty, not as a bound. (Described from the abstract only; the full text was not read.)

## Install, test, rebuild

```bash
pip install gridbound                # needs numpy and pyproj; Python 3.10 to 3.13 (see below for 3.10 and 3.11)
pip install "gridbound[mcp]"         # with the MCP server
```

From a folder that holds the source:

```bash
pip install .                        # or ".[mcp]"
pip install ".[test,mcp]"            # what the tests need
python tools/fetch_grids.py ../data  # the grids they compare with, into ../data, where they look: 165 MB
pytest                               # without the grids, the tests that compare with PROJ are skipped
python -m gridbound.rebuild          # rebuilds every table from the grids and reruns the validation
```

**Python 3.10 and 3.11 get PROJ 9.5.1.** pip installs pyproj 3.7 for them, which carries PROJ 9.5.1; Python 3.12 and 3.13 get pyproj 3.8 with PROJ 9.8.1, the version the tables were built with. On PROJ 9.5.1 the tests pass and 199 of the 203 operations answer as on 9.8.1. The four of Puerto Rico give no bound there, because that PROJ does not know the system ESRI:103991; the reason says so.

**Where the tests have run,** with the grid files:

| Machine | PROJ 9.5.1 | PROJ 9.8.1 |
|---|---|---|
| macOS, Apple silicon | Python 3.10 and 3.11: 119 passed, 1 skipped on each | Python 3.12 and 3.13: 119 passed, 1 skipped on each |
| Linux, x86-64 | Python 3.11: 126 passed, 1 skipped | Python 3.12 and 3.13: 126 passed, 1 skipped on each |
| macOS, Intel code | Python 3.10: 119 passed, 1 skipped | Python 3.13: 119 passed, 1 skipped |

The run on Linux was made before the last changes to this version. They touched texts and metadata, and took out seven tests; no table and no calculation changed. The skipped test asks for a block table that does not exist.

The rebuild starts from an empty folder. It fetches the 27 grids from PROJ's server and two files of shapes from Natural Earth, checks their hashes, builds all 369 tables, validates each one, and compares them with the hashes in the manifest, byte for byte but for the version of gridbound that each header names. (The manifest has the hashes of 339 tables: the 337 that ship and the two full tables of Baden-Württemberg. The 30 of Brazil are not part of the package and have none.) It took about two and a half hours on a laptop with four worker processes, and needs about 4 GB of memory. It stops at once if anything is above a bound. **A table can differ with another PROJ version, and with another kind of processor;** the rebuild says which, and whether the rates or only the header. The tables were built on Apple silicon. On Intel code, with the same versions, the four tables of the Netherlands and France had other last digits in the evidence of their headers, and one cell of 50,980 had its rate one step of 6% lower; nothing was above its bound. The cell's rate lies at the edge of a step, and the last digits of PROJ's positions decide on which side it falls.

## Status and support

This is research software. There is no promise of support. To report an error, open an issue at https://github.com/geospatial-machines/gridbound/issues with the question (systems, operation, points), the answer with its `table_version`, and the versions of gridbound and PROJ. An error that is found gets an erratum and a new version.

## How to cite

> Viktor Vindevogel (2026). *gridbound*, version 0.2.0. Geospatial Machines. https://github.com/geospatial-machines/gridbound

A bound that is quoted needs its table and its grid with it: `table_version` and `relative_to`. The grids have credits of their own, in `NOTICE`.

## The documents

`docs/METHOD.md` gives the argument, `docs/PROOF.md` the argument behind the interval-checked margin and its assumptions, `docs/VALIDATION.md` every result, `docs/TABLES.md` the file format, `docs/NOTE.md` a technical note of six pages, `docs/LICENSING.md` and `NOTICE` the licences and credits of the grids. The code is under the Apache License 2.0 (`LICENSE`); a table is data and keeps the notice its source grid requires.
