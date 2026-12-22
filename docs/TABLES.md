# The table file

One file per coarse operation, grid file, pair of systems, direction and variant. Extension `.gbt`. This is format 2; a file of format 1 (release 0.1.0) is refused.

```
4 bytes   "GBT1"
4 bytes   length n of the header, unsigned, little-endian
n bytes   the header, JSON, UTF-8, keys sorted
rest      the payload, deflated (zlib)
```

A table covers one grid **file**. A file can hold several grids: tiles side by side, or sub-grids inside a parent. The header lists them all, in the file's order, with the hierarchy PROJ builds from them.

**Payload,** for each grid of the file in turn:

1. the rate codes, one byte per cell of the grid's window, rows from south to north (in the block variant, one byte per block);
2. the validated-area flags, one bit per cell of the window, in the same order, packed eight to a byte;
3. the charges along the four sides of the grid (south, north, west, east), each an array of 32-bit floats, one per cell of the window along that side, in metres. A side that the window does not reach has an empty array. An infinite charge means no grid lies beyond that part of the side.

**A code** `k` means "at most 0.001 · 1.06^k ppm". Rates are rounded up. Code 255 means the cell has no rate.

## Header

| Field | Meaning |
|---|---|
| `format`, `variant`, `table_version`, `key`, `name` | `variant` is `full` or `block`. The version is `KEY-operation code-first 8 hex digits of the grid hash-2`, with `-inv` for the opposite direction and `-block` for the block variant |
| `kind` | `interval-checked` or `empirically validated`: the best kind a result from this table can have. `interval-checked` means that the constants behind the margin are bounded by interval arithmetic on PROJ's formulas, under the assumptions of docs/PROOF.md. It is not a proof of the number returned: the rate of a cell and the bound are computed from those constants in double precision, with allowances, and PROJ's inverse projection was measured against the exact one, not bounded. A result from such a table is still "empirically validated" if its path pays a charge at an edge between grids. A table with any other value is refused |
| `inverse`, `locate_slack_m`, `slack_deg` | Only in a table for the opposite direction: points are given in the new system and placed through the coarse operation run backwards, which can miss by at most the slack |
| `source_crs`, `target_crs` and their names | Lengths are in the first, differences in the second |
| `operation` | The coarse operation: name, EPSG code, stated accuracy, scope, area, box, PROJ pipeline. The library runs this pipeline for direction and area bounds |
| `reference` | The grid operation: the same fields, and `grid` with file name and sha256 |
| `to_geo` | The PROJ pipeline from the source system to the grid's longitude and latitude. Queries use exactly this step |
| `grids` | Per grid of the file: name, position in the file, parent and children, origin, spacing, size, the window of cells the table holds, and in the block variant the cells per block |
| `top` | The top-level grids, in PROJ's order |
| `lon_wrap` | Only for a grid across the 180th meridian: longitudes are counted from this value |
| `quantisation`, `eps_fp_m`, `segment` | How to decode, the floating-point allowance, the piece length and the tolerance for cells |
| `margin` | The form of the margin, and either the estimated constant or, for an interval-checked margin, the blocks, the node check, the allowed bulge of a piece, and where the interval check was not possible the reason (`no_proof`) |
| `edges` | PROJ's rule at edges between grids, how the charge is formed, and the bound on the stretch of the target projection with how it was obtained |
| `information` | Not a bound: validated cells, largest and median position difference, largest and median rate, the box of the validated cells, the number of grids, the largest charge at an edge |
| `land_mask` | Source and hash of the shapes and the rule of the validated area |
| `validated` | The evidence: random pairs (by separation), directions, polygons, the pointwise check, pairs across grid edges, and under `boundaries` every targeted test with its pairs, pairs above (always 0 in a written table) and bounds given where none may be (always 0) |
| `built_with` | Versions of gridbound, PROJ, pyproj, the EPSG database, numpy |
| `licence`, `attribution` | Of the grid |
| `payload_sha256` | Hash of the payload before deflating |

`tables/manifest.json` lists every shipped file with the hash of the file and of its payload, and the version of gridbound that built it. The rebuild compares both hashes. Under `local_build` the manifest lists, in the same way, the tables that the rebuild builds and validates but the package does not ship (next section).

**The version in a header.** `built_with` names the version of gridbound that built the table, so a later version never writes the same file. When the rebuild compares, it sets that one entry to the version the manifest gives and then asks for every byte to be the same. The tables of this release were built by 0.2.0rc1. In 0.2.0rc2 the value of `kind` was renamed in their headers (`CHANGELOG.md`) and nothing else in the files was changed, so `built_with` still names 0.2.0rc1.

**The kind of processor.** The bytes also depend on it, and the header does not record it: the tables were built on Apple silicon. Rebuilt on Intel code with the same versions, the four tables of the Netherlands and France had other last digits in the evidence of their headers, and one of them had one rate of 50,980 one step (6%) lower. Before rounding, the two processors' rates in that table differ by less than 6e-6 ppm, which over a cell is less than ten nanometres: the last digits of PROJ's positions, for which every rate already carries an allowance of 2e-7 m at each corner (`docs/PROOF.md`, assumption A2). A rate at the edge of a step can then fall on either side of it. Nothing was above its bound on either processor. The rebuild reports such a table as different.

## Tables that are validated but not shipped: Baden-Württemberg

The grid of Baden-Württemberg (`de_lgl_bw_BWTA2017.tif`) has 15.2 million validated cells. Its full table is 16 MB, and the full table for the opposite direction another 16 MB; the two together would be larger than the rest of the package. So **the package ships only the block table of Baden-Württemberg, in each direction** (DHDN / Gauss-Krüger zone 3 to ETRS89 / UTM zone 32N, and back). Its blocks are of about 0.25 km, 5 by 5 cells of the grid, where every other block table has blocks of about 10 km (`block_km` in the header and in `specs.json`). Each table is 641 kB (641,077 and 641,060 bytes), against 15.9 MB for a full table.

**How much looser it is.** A block table is never tighter than the full table: a block takes the largest rate among its cells. Over the 15.2 million validated cells, the rate of the shipped block table is 1.69 times the cell's own rate in the median, 4.3 times at 95% of the cells and 59 times at most. The median rate is 76.6 ppm against 42.8 ppm: on a line of 100 m, a bound of about 8 mm against 4 mm. The block size was chosen from these figures, measured on block tables made from the full table (the opposite direction agrees to the second digit):

| Block | File | Looseness against the full table: median, 95%, largest | Median bound on 100 m |
|---|---|---|---|
| 10 km (as the other block tables) | 41 kB | 16.4, 39, 269 | 70 mm |
| 5 km | 43 kB | 13.0, 31, 213 | 59 mm |
| 2 km | 51 kB | 7.7, 21, 213 | 37 mm |
| 1 km | 75 kB | 4.8, 14, 126 | 25 mm |
| 0.5 km | 179 kB | 2.9, 8, 89 | 15 mm |
| **0.25 km (ships)** | **641 kB** | **1.7, 4.3, 59** | **8 mm** |
| full table (local build) | 15.9 MB | 1 | 4.3 mm |

The file hardly shrinks above 1 km because every variant carries the same flags of the validated cells, one bit a cell.

- A question with the default `table="full"` gets no bound for this operation, and the reason says so: only the block table is installed. Ask with `table="block"`, or build the full table.
- **The full tables, in both directions, come from the local build.** The rebuild makes and validates them like every other table, on the same pairs, polygons and targeted tests, and `docs/VALIDATION.md` lists them, marked "not shipped: local build". Their hashes are in the manifest under `local_build`.
- To have them:

  ```bash
  python -m gridbound.rebuild --only BW --work /tmp/gridbound-bw
  ```

  This fetches the grid, builds and validates the tables of the region, and compares every one with the hashes in the manifest. It needs the `build` extra, about 4 GB of memory and a quarter of an hour. The tables that are not shipped are then in `/tmp/gridbound-bw/tables-local`; point the library at that folder with `gridbound.use_tables(...)` or `GRIDBOUND_TABLES`.
- The block table ships in both directions, so that both ways of asking have an answer without the local build. Blocks of 10 km, as in the other block tables, would make it 16 times looser than the full table in the median; blocks of 0.25 km make it 1.7 times looser, at a twenty-fifth of the full table's size.
- The rule is two entries in `specs.json`: `ship` (which variants and which directions of a region are part of the package) and `block_km` (the size of its blocks). No other region has either.

The licence of the grid allows derived data and asks for a source note; `docs/LICENSING.md` records what was read. The note is in the header of the table.

## How a table is tied to its setting

- A query names the two systems and the operation; a table answers only if all three match its header. The opposite direction is a table of its own, asked for by naming the systems the other way round.
- The grid edition is in `reference.grid.sha256` and is returned as `relative_to`. A caller who knows which edition they have can pass `grid_sha256=` and gets no bound if it differs.
- **The coarse operation is checked at run time, by its definition.** The header holds the operation as PROJ gave it when the table was built: the whole pipeline between the two projected systems, every step and every parameter (`operation.pipeline`). The first time a table is used, the library asks the PROJ installed with it for the operation with the same code between the same systems and compares the two definitions, step by step, numbers as numbers. If PROJ no longer lists the operation, defines it differently, or does not know one of the two systems, the table gives **no bound**, and the reason says which. The version number of PROJ plays no part in this: it is recorded (`built_with`) and not compared.
- What the check does not cover: the arithmetic behind a definition. Two versions of PROJ could carry the same definition and compute a projection to a different last digit. That is recorded, in `built_with`, and tested (`tests/test_against_proj.py` draws fresh pairs against whatever PROJ is installed); it is not enforced at run time.
- A query needs PROJ only for that check, never for a grid. The bound refers to the grid as the recorded PROJ version applies it.
- **Which grid.** A table is against one grid file. Where an operation has tables against more than one (NAD27 in Saskatchewan: the provincial grid and the national grid), a question that names no grid is answered against the default grid of its points, or not at all. The default is the first grid, in PROJ's ranking, among the grids this package has a table for; PROJ itself may take another operation, depending on the grids installed. At a point, it is the first of those grids whose area of use holds the point: the area is the box EPSG gives the grid transformation (`reference.bbox` in the header), and the ranking is smallest stated accuracy first, then smaller area (`pj_get_suggested_operation` in `src/trans.cpp` of PROJ 9.8.1). There is no fall-back: where the default grid's table has no bound there is none, and the reason names a grid that has one; where the points of a question have different default grids there is none either. The caller can name the grid, `grid="ca_nrc_ntv2_0.tif"` or its sha256, and then only that grid answers. Every result says which grid it is relative to (`relative_to`) and why that one (`grid_choice`); `grid_order()` and `available()` list the grids of an operation in the ranking.
- **What the default is not.** It is a ranking among the grids that have a table. Asked on four pairs of systems over the whole area of the first grid of the ranking, PROJ's own result was that grid's wherever the grid has a value (`tests/test_grids_and_operation.py`). For a later grid of the ranking this does not hold everywhere: PROJ can rank a transformation that has no table above it. In the conterminous USA, with the state HPGN grids installed, PROJ takes NADCON plus the state grid (stated 2.15 m) where the table is against NADCON alone (5 m); at 3,000 random points of UTM zone 13 between 25°N and 40°N, PROJ's result was a two-grid transformation's at 2,264 and the single NADCON grid's at 736, all of those south of 31.3°N. A bound is relative to the grid in `relative_to`, whatever PROJ would choose.
- **What no fall-back costs.** The area of use of the Canadian national transformation reaches down to 40°N. Where an operation has a table against both the Canadian grid and the grid of the USA, the Canadian grid is the default north of 40°N and its table is validated in Canada only: 44.6% of the validated area of those US tables gets no bound unless the grid is named. For the Alaska tables of operations that also have a Canadian table it is 49.4% (east of 141°W), and for the Canadian national tables 42.4% (where a provincial grid is the default).
