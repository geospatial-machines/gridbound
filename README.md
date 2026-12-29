# GridBound

**Research software, version 0.5.0. Bounds are relative to the grid, not to the ground. The [proof document](https://github.com/geospatial-machines/gridbound/blob/main/docs/PROOF.md) has been read by AI models. The code is licensed under Apache-2.0.**

A coarse coordinate transformation, such as a 7-parameter Helmert, can be far off in position and still nearly right in the distance between two nearby points. If you transform points with such an operation instead of the national grid, by how much can a distance, a direction or an area between them differ from what the grid gives? `gridbound` answers with an upper bound, offline, from small tables, where the grid is not at hand.

**Is the grid at hand, and is it used?** `check` says which operation pyproj uses between two systems at your points, whether a grid is missing or not used, and [what to do](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#which-operation-do-i-get-check). Where PROJ can reach the grid, it also gives [the difference in metres](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#how-many-metres). It reads no table and downloads nothing.

```python
from gridbound import check
print(check(31370, 3812, (152287, 176569)))  # grid_missing: the file, its address, the command
```

**Is a height converted?** The height of a GPS counts from an ellipsoid, a national one from sea level: in Belgium 42 to 46 m apart. Without the geoid file pyproj hands it on as it came, and [`check` says so](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#heights):

```python
print(check(4979, "EPSG:31370+5710", (4.35, 50.85, 100)))  # not_converted
```

**Measured in an ITRF, as with PPP?** Such coordinates move with the ground, and pyproj needs their date: [`check` asks for it](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#the-date-of-the-measurement).

**The bound,** for 100 m in Belgium:

```python
from gridbound import distance_bound

r = distance_bound(
    source_crs=31370,  # Lambert 72
    target_crs=3812,   # Lambert 2008
    operation="BD72 to ETRS89 (2)",
    point_a=(105000.0, 195000.0),
    point_b=(105100.0, 195000.0),
)
r.bound_m       # 0.001784, in metres
r.rate_ppm      # 17.84
r.within(0.01)  # True
r.kind          # "interval-checked"
r.relative_to   # grid name and hash
r.grid_choice   # why this grid
r.reason        # None
```

That is at most 1.8 mm on these 100 m. `rate_ppm` is the largest local rate along the segment. The operation's EPSG code, 15928, does as well.

![Map of Belgium: every grid cell coloured by its largest local rate, from light blue for a small rate to dark blue for a large one](https://github.com/geospatial-machines/gridbound/raw/main/docs/maps/15928-be-ign-bd72lb72-etrs89lb08.png)

Darker means a larger bound, in parts per million (millimetres per kilometre).

*Grid: NGI/IGN Belgium. (c)2014-2016 Grid created by Nicolas SIMON. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The map shows rates computed from the grid, not the grid ([`NOTICE`](https://github.com/geospatial-machines/gridbound/blob/main/NOTICE)). [`docs/maps`](https://github.com/geospatial-machines/gridbound/tree/main/docs/maps) has 50 such maps.*

## Where the grid is at hand, use the grid

If you have the national grid, apply it. It gives the exact answer, it corrects the coordinates, and it is as fast. The 24 files behind this release are 143 MB, the 337 tables 21 MB.

The tables help in two narrow cases:

1. **Data that were already transformed coarsely.** You must decide whether to trust their distances, directions or areas, and cannot or will not transform them again.
2. **Software that cannot carry or fetch grids.**

As a yes-or-no test of a tolerance, a bound works for short figures: up to a few hundred metres at 1 cm, a few kilometres at 10 cm. Beyond that it often cannot show what is in fact fine.

## What the number means

- **Relative to the grid, not to the ground.** The bound is on the difference between two computations by PROJ, one with the coarse operation and one with the grid. The grid's own error is not in it.
- **Plane quantities.** Points, `length_m` and `area_m2` are in the source projected system; the bound is on the plane distance, direction or area in the target system.
- **Two kinds, stated per result** in `r.kind` ([more on both, and on who has read the argument](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#the-two-kinds-of-result)):
  - `"interval-checked"`: the constants behind the margin are bounded by interval arithmetic on the formulas PROJ implements, under eight stated assumptions; **it is not a proof of the number returned**.
  - `"empirically validated"`: the bound rests on an argument with one estimated margin, and on the validation.
- **The validation is evidence, not a guarantee.** Every table was checked against PROJ on random pairs and polygons, and in targeted tests, because random pairs had missed a case. No pair and no polygon was above its bound ([`docs/VALIDATION.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/VALIDATION.md)).
- **`within()` returning `False` means not shown.** It never means that the difference is larger than the tolerance.
- **No bound means no number.** `bound_m` is then `None`, and `reason` says why ([all reasons](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#the-reasons-for-no-bound)).
- **One table, one setting:** one coarse operation, one edition of one grid file, one pair of systems. If the installed PROJ defines the operation differently, there is no bound; a change in PROJ's arithmetic goes unseen ([`docs/TABLES.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/TABLES.md#how-a-table-is-tied-to-its-setting)).

## Three questions, one result

- **The distance between two points:** `distance_bound` gives `bound_m`.
- **The direction from the first point to the second:** `direction_bound` gives `bound_rad` and `bound_arcsec`.
- **The area of a polygon:** `area_bound` takes `vertices` in place of the two points and gives `bound_m2`.

`distance_bounds`, `direction_bounds` and `area_bounds` take many at once and return arrays, with nan where there is no bound. Every result has `kind`, `relative_to`, `grid_choice`, `table_version`, `reason` and `within(tolerance)`.

The area bound concerns exact areas. For a small polygon the rounding of a plain shoelace sum can exceed it: subtract a local origin first ([the rounding of areas](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#the-rounding-of-areas)).

Some operations have tables against two or three grids: `relative_to` names the one a bound is relative to, and `grid=` asks for another ([how the default is chosen](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#how-the-default-grid-is-chosen)).

## What is in this release

`gridbound.available()` lists 203 operations between 104 pairs of systems, against 24 grid files. 143 are forward (old system to new) and 60 are the opposite direction, which exists for files with one grid.

- **Europe:** Austria, Belgium, France, Germany (Saxony; Baden-Württemberg as block tables only), Great Britain, the Netherlands, Portugal, Spain (UTM zone 30), Switzerland
- **North America:** Canada, the USA with Alaska, Hawaii and Puerto Rico
- **Oceania:** Australia, New Zealand

[The table of regions](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#the-regions) has their systems and operations, and what is left out, with the reason.

## Known limits

- **Two findings of the second reading by an AI model are open.** That a piece of a segment stays in the cells it is given rests on an assumption about the inverse projection, not on a certified region (finding 6), and there is no inventory of every operation the interval constants pass through, and of how each is enclosed (finding 19; [`docs/proof/REVIEW.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/proof/REVIEW.md)).
- **Assumption A8 has no error analysis behind it.** That the allowances for double precision are larger than the rounding they stand for is assumed, with reasons, and not derived ([`docs/PROOF.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/PROOF.md#6-assumptions), section 6).
- **No bound north of 40°N in the USA without `grid=`,** for the coarse operations that have a table against the Canadian grid as well. The reason names the grid to ask with ([why](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#how-the-default-grid-is-chosen)).
- **The four operations of Puerto Rico give no bound on PROJ 9.5.1,** the version pip installs for Python 3.10 and 3.11. It does not know the system ESRI:103991, and the reason says so ([versions of PROJ](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#install-from-source-test-rebuild)).
- **A rebuild on another kind of processor does not give the shipped tables byte for byte.** They were built on Apple silicon; on Intel code a rate at the edge of a step can come out one step (6%) lower or higher ([`docs/TABLES.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/TABLES.md#header)).

## Install

```bash
pip install gridbound

# with the MCP server
pip install "gridbound[mcp]"
```

It needs numpy and pyproj, and Python 3.10 to 3.15. [From source](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#install-from-source-test-rebuild) you can also run the tests and the rebuild.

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

`gridbound-mcp` is a small server over stdio with `check`, the list of operations and the bounds as [tools](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#the-tools-of-the-mcp-server). It holds no language model and calls none. A client with the usual configuration file can start it with `uvx`, which fetches the package:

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

**An example question:** "A line runs from (105000, 195000) to (105100, 195000) in Belgian Lambert 72. By how much can its length differ with BD72 to ETRS89 (2) instead of the grid?" The client calls `distance_bound` and gets 1.784 mm.

A result without a bound comes back with `bound: null` and its `reason`, and the server tells the client not to replace it by a guess.

## Where the tests have run

**Version 0.5.0,** with the grids:

- **macOS, Apple silicon:** Python 3.10 to 3.13 and 3.15; 426 passed, 1 skipped
- **Linux, x86-64 (GitHub):** Python 3.10 to 3.15; 426 passed, 1 skipped
- **Windows, x86-64 (GitHub):** Python 3.13; 423 passed, 4 skipped

With 3.10 and 3.11 (PROJ 9.5.1, not 9.8.1) 425 passed. One skipped test needs a block table that does not exist; three check a tool for macOS and Linux.

## Related work

We found no existing tool that gives a bound of this kind. Two works are close in subject ([`docs/NOTE.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/NOTE.md#8-related-work), section 8):

- **Equinor's `geodetic-engine`** settles which operation is applied and computes no bound of its own. (Read: its README and licence file.)
- **Brown and others (2018)** give a method for the relative uncertainty of the height difference between two points: an uncertainty, not a bound. (Read: the abstract only.)

## Status and support

This is research software. There is no promise of support. To report an error, open an issue at https://github.com/geospatial-machines/gridbound/issues with the question (systems, operation, points), the answer with its `table_version`, and the versions of gridbound and PROJ. An error that is found gets an erratum and a new version.

## How to cite

> Viktor Vindevogel (2026). *gridbound*, version 0.5.0. Geospatial Machines. https://github.com/geospatial-machines/gridbound

A quoted bound needs its table and its grid: `table_version` and `relative_to`. The grids have credits of their own, in [`NOTICE`](https://github.com/geospatial-machines/gridbound/blob/main/NOTICE).

## The documents

- [`docs/USE.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md): using gridbound in detail
- [`docs/METHOD.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/METHOD.md): the argument
- [`docs/PROOF.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/PROOF.md): the argument behind the interval-checked margin, and its assumptions
- [`docs/VALIDATION.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/VALIDATION.md): every result of the validation
- [`docs/OPERATIONS.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/OPERATIONS.md): every operation
- [`docs/TABLES.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/TABLES.md): the file format
- [`docs/LOCAL-BUILD.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/LOCAL-BUILD.md): a table from a grid you hold
- [`docs/NOTE.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/NOTE.md): a technical note of six pages
- [`docs/LICENSING.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/LICENSING.md), [`NOTICE`](https://github.com/geospatial-machines/gridbound/blob/main/NOTICE): the licences and credits of the grids
- [`CHANGELOG.md`](https://github.com/geospatial-machines/gridbound/blob/main/CHANGELOG.md): what changed

The code is under the Apache License 2.0 ([`LICENSE`](https://github.com/geospatial-machines/gridbound/blob/main/LICENSE)); a table is data and keeps the notice its source grid requires.
