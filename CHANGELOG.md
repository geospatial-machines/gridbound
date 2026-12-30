# Changes

The versions before 0.2.0 were not published. They are listed because the documents and the headers of the tables refer to them.

## 0.6.0

Version of 30 December 2026.

**`check` asks for the date of the measurement.** Coordinates in an ITRF, as PPP and Galileo HAS give them, move with the ground, a few centimetres a year. PROJ applies the yearly rates only when it gets a date: `transform(x, y, tt=2026.99)`. Without one pyproj takes the reference date of the operation, or another operation altogether, and gives no warning. `check` did not say so either. In Brussels, from ITRF2020 to Lambert 2008:

```python
r = check(9990, 3812, (4.35, 50.85))
r.groups[0].advice  # "ask_with_epoch"
r = check(9990, 3812, (4.35, 50.85), epoch=2026.99)
r.groups[0].message  # how to give pyproj the same date, and that it makes 0.284 m
```

- **A new argument, `epoch`:** one date for all points of a call, a year with decimals from 1900 to 2100. On the command line that is `--epoch 2026.99`; in the MCP server `epoch`, and the client is told to ask its user for the date and not to guess it. The result has a field `epoch`.
- **A new advice, `ask_with_epoch`,** with the status `undetermined`: where the result of the operation in use depends on the date and none was given. Where only the way around a ballpark operation or the alternative depends on it, that route has no number, and one sentence says to ask again with the date.
- **With a date** every route is run with it. The message says how to give pyproj the same date, what pyproj does without it and how many metres that makes; or that the date plays no part.

[`docs/USE.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#the-date-of-the-measurement) has a section on it, with the way to do it in pyproj and GeoPandas.

**What earlier versions said without the date,** for a tolerance of 0.2 m:

- **0.4.1 and 0.5.0,** from EPSG:9990 to EPSG:3812 in Brussels: "the operation in use is stated at 0.1 m, which is within it". With the date of a measurement of 2027 pyproj gives another place, 0.285 m away.
- **0.3.0 to 0.5.0,** from EPSG:9000 to EPSG:3006 in Sweden: the position "beyond" the tolerance, and "within" it once the file that `check` names was fetched. pyproj still gave the same coordinates, 0.894 m from those it gives with a date of 2027.
- **0.3.0 to 0.5.0,** between two systems that do not move. PROJ goes from one to the other through an ITRF for some of them, and without a date it takes each step at its own reference date. From EPSG:6318 to EPSG:8246, NAD83(2011) to NAD83(CSRS)v4, at 68° W, 46.5° N, the position was "beyond" the tolerance, 0.237 m from the way that `check` names. With a date in both steps of that way it is 0.030 m for 2010, the date that NAD83(2011) comes with, and 0.058 m for 2027.

**Two more repairs:**

- **A route without a grid is itself only as good as it is stated.** From 0.3.0 to 0.5.0 the position from EPSG:9990 to EPSG:4674 in Brasília was "within" 0.2 m, because two routes lie 0 mm apart, while the one compared with is stated at 3.01 m. That accuracy is now added to the allowance before the verdict on the position, and the message says so. This can turn "within" or "beyond" into "not shown" between any two systems, where the number was computed without a grid.
- **New Zealand:** `check` named `pyproj sync --file nz_linz_nzgd2000-20180701.json`. That file refers to 32 others, and PROJ does not use it without them. The command is now `pyproj sync --file nz_linz_nzgd2000`, which fetches them all.

Between two systems that do not move, and where the date plays no part, every other answer without a date is word for word that of 0.5.0, with `epoch` as one more field.

**For the tests** `tools/fetch_grids.py` fetches one file more, 0.7 MB.

No table changed and no bound.

## 0.5.0

Version of 29 December 2026.

**`check` looks at heights.** It answers for compound systems, such as EPSG:31370+5710, and for systems with three axes, such as EPSG:4979: does pyproj convert the height here, and if not, which file is missing, or with which systems should you have asked? In Brussels, from a GPS to Lambert 72 with Ostend height:

```python
r = check(4979, "EPSG:31370+5710", (4.35, 50.85, 100))
r.groups[0].height  # "not_converted" without the Belgian geoid file, "converted" with it
r.height_change_m   # (-42.848334,) with it
```

- **A point can have three numbers,** x, y and height, the same for all points of a call. On the command line that is `--heights`; in the MCP server a point is `[x, y]` or `[x, y, height]`.
- **Two new fields:** `height` on a group, `height_change_m` on the result.
- **Two new advices:** `ask_with_heights`, where one of the two systems has no heights, and `leave_the_height`, where PROJ has nothing that converts it at the place.
- **What was refused before:** a compound system is answered now. A height system alone is still refused, and the reason says to give it together with a horizontal system. Geocentric systems are still refused.
- A system with three axes had an answer before, about the position only. It now also says so.

[`docs/USE.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#heights) has a section on it.

**For two systems without heights and points with two numbers** three things differ from 0.4.1. Every other status, advice, number and field is the same.

- **The sentence:** a message that says to fetch a file also says "Run check again once it is there: a file can be without a value in part of its area."
- **The plural,** for more than one file: "fetch them", "are at hand", "one of the files has no value here".
- **NADCON 5,** the first repair below.

**Repaired:**

- **A zero in a file of NADCON 5 is a value.** From NAD83(HARN) to NAD83(FBN) nothing moved in two thirds of the conterminous USA, and NOAA's file says zero there. From 0.3.0 to 0.4.1 `check` took that for a gap in the file, as in the Austrian one, wherever an operation goes through it: from NAD27, NAD83 or NAD83(HARN) to NAD83(FBN), NAD83(NSRS2007) or NAD83(2011), from NAD83(FBN) to WGS 84, from these to an ITRF, and back. It showed only with NOAA's files installed, or with PROJ's network on. The coordinates pyproj gave were right. What `check` could say of them:
  - the file has no value at the point, with `no_grid_value` and the advice `check_points`, where nothing was amiss;
  - `no_grid_known` between NAD83(HARN) and NAD83(NSRS2007), with the route through NAD83(FBN) at hand; that is now `grid_alternative`, with the metres;
  - beside a ballpark operation, a coarser way around it than there is, or none.
- **Where PROJ lists no operation at all for a place,** `check` ended in an `IndexError` of pyproj. There is an answer now.
- **The MCP server says why it refuses a question,** as with points of two and of three numbers in one call, or a point with a height in `distance_bound`. With version 2.1 or later of the MCP package a client was told only that the tool had not run.

**In the MCP server** a long answer can now also leave out the address of a grid file: of one that is installed, or where the message has it.

**For the tests** `tools/fetch_grids.py` fetches four geoid files more, 4 MB together.

No table changed and no bound.

## 0.4.1

Version of 28 December 2026.

**New in `check`, only with a `tolerance`: the stated accuracy is set against it.** Where a group has no number in metres, its message said "position and distance not shown, because there is no number in metres here". It said so even where all is in order, since with the grid installed and in use there is nothing left to compare it with. The message now says what is stated. In Brussels, for 0.05 m, without the Belgian grid:

> For the tolerance of 0.05 m: the operation in use is stated at 0.2 m, which is more. The one with the missing grid is stated at 0.01 m, which is within it. A stated accuracy is an estimate, not a bound.

- It also says where a change of projection alone is exact by definition, where the operation has no stated accuracy, and where the stated accuracy does not hold at the points.
- Where `check` names a way around a ballpark operation, one more sentence says whether the stated accuracy of that way is within the tolerance.
- On the command line the last line about the tolerance says the same in short. Where the groups do not all say the same, it points to them.

Without a tolerance every answer is word for word that of 0.4.0. With one, no verdict changed, no status, no advice, no number and no field. [`docs/USE.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#how-many-metres) says what "not shown" means. In the MCP server the description of `check_transformation` has one sentence more, and an answer that would be too long now loses its scopes and names of areas before its last numbers.

**One repair in `check`.** PROJ has no way back to longitude and latitude for a few projections, Wagner VII for one. Such a system asked against itself raised pyproj's `ProjError`. The answer is now `undetermined`, with that as the reason. No system of EPSG is one; 4 of ESRI are with PROJ 9.8.1, and 24 with 9.5.1.

**One repair in the MCP server.** A grid file fetched while the server runs now counts from the next question on, and one taken away no longer does. Before, `check_transformation` could go on answering `grid_missing` with the file in place: PROJ remembers in a running process that a file was not there. The server now has it look anew before each question. In Python nothing changed: there it takes a new start, as the message says.

**The MCP server reads a system or an operation without a pair of quotes around it.** Where a client sends `"EPSG:31370"` with the quotes inside the text, each of the five tools now answers as for `EPSG:31370`; nothing else is guessed.

No table changed and no bound.

## 0.4.0

Version of 24 December 2026.

**For users of the MCP server, two things change:**

- **`list_operations` answers in another form.** Without a system it gives the pairs of systems, as `{source: {target: number of operations}}`. With `source_crs`, `target_crs` or both it gives their operations, with what a question for a bound needs, and with `detail` every field. Before, one answer held every field of all 203 operations, 147,622 characters. The pairs now take about 3,200, and the operations of a pair, a source or a target at most 4,000.
- **The tool `grid_order` is gone.** `list_operations` for a pair gives the same grids in the same order, as `grid_rank`. In Python `grid_order` stays.

**Also new in the MCP server:**

- **Every tool takes a system or an operation as a number** as well as text. Before, only `check_transformation` did.
- **An answer without a bound says what there is `instead`,** where the operation asked for has no table (the names and codes that have one) or the pair has none (the targets that source has, and `check_transformation`). The reasons are the same as before.
- **The instructions to the client start with `check_transformation`,** which works for any pair of horizontal systems.
- **The server tells the client its own version.** Before, the field was empty, or held the version of the MCP package.

**On the command line** `gridbound list SOURCE TARGET`, or `gridbound list SOURCE`, gives only those operations. Without arguments it is as it was.

**In `check`, the message says when a point lies outside the area of use of the source system.** It does so where PROJ uses a ballpark operation and there is no other way, or gives no coordinates at all. It then also says where the point lies and what to look at: the order of x and y, the units, and the code of the system. Before, a place in the USA with longitude and latitude swapped got no such hint, neither from NAD27 to NAD83 nor from WGS 84 to Web Mercator. A swap that stays inside the area is not noticed.

**Where `check` has no answer because of the points, its advice is now `check_points`.** Before, it was `none` wherever the status is `undetermined`. Three cases changed:

- PROJ gives no coordinates, and a point lies outside the area of use of the source system.
- The longitude and latitude of a point cannot be worked out, as with UTM in millimetres. The message now also says what to look at.
- A coordinate is not finite.

Where the systems or PROJ are the reason, it stays `none`. No other advice changed, and no status.

**The tests now run on Windows too,** with Python 3.13, and pass. No earlier version was tested there. Two things had to be mended for it: `gridbound rebuild` needed a module that Python does not have on Windows; and `gridbound check`, with its output going into a pipe or a file, ended where a name of EPSG has a letter that the code page lacks, such as "Côte d'Ivoire" in a Japanese one; the letter is now written as "?". Text files are read and written as UTF-8 on every system.

No table changed, no bound, and no other result in Python.

## 0.3.1

Version of 24 December 2026.

**One repair, in `check`.** With 0.3.0 `check` could end the whole Python process, and the MCP server with it. It happened where a latitude lies beyond 90 degrees, as with longitude and latitude swapped or metres given for degrees, and PROJ uses a ballpark operation there. An example is `check(4267, 4269, (40, -100))`, a place in the USA with its two coordinates swapped. `check` asked PROJ with a box whose north lay below its south. The box now ends at the pole, and `check` gives its answer.

0.3.0 is the only version with this: `check` was new in it. No table changed, no bound, and no other answer.

## 0.3.0

Version of 23 December 2026.

**New: `check`. No table changed, and no bound.** `distance_bound`, `direction_bound` and `area_bound` answer as in 0.2.0, and every table file is byte for byte the one of 0.2.0.

- **`check`** says which operation pyproj uses between two systems at given points, whether a grid is missing or not used, and what to do. It describes the choice `Transformer.from_crs` makes with its default settings, and does not judge the accuracy on the ground. It works for any two horizontal systems pyproj knows and reads no table. A way it suggests to another operation has been run at the points first.
- **The difference in metres,** where PROJ can reach the grid, installed or over its network: how far apart the operation in use and the one with the grid put each point, and by how much the distance from a point to the next differs. PROJ computes both. Without the grid there is no number relative to it, and the reason names the file. One number needs no grid: a ballpark operation is compared with the way `check` found. With `tolerance`, in metres, each of the two gets a verdict: "within", "beyond" or "not shown". A verdict says how far two routes lie apart, and nothing about the ground.
- **A grid file can have no value at a point** although its area of use holds it. The Austrian file is empty outside Austria, and PROJ takes that for a shift of zero. `check` says so, and does not advise the grid there.
- **WGS 84 and ETRS89 are two systems.** Where a national grid leads to ETRS89 and the points go to WGS 84, or to a projected system based on it, `check` names both operations, and EPSG's figure for how closely the two systems coincide. The metres then compare two routes, with the two systems taken as equal; they are not the distance to a true WGS 84 position. The verdicts allow for how much the two systems can differ: 1.3 m in a position, 0.1 mm per km in a distance.
- **On the command line** `gridbound check SOURCE TARGET X Y [X Y ...] [--tolerance METRES] [--json]`, and in the MCP server the tool `check_transformation`, which takes a system as text or as a number. The other commands and tools are as they were.
- **Tests:** no test depends any more on what is in the user's own folder for PROJ's grids. `tools/fetch_grids.py` fetches one more grid. No test fetches a file: where one is missing, the test does not run.
- **`docs/LICENSING.md`:** the licence of the two Portuguese grids is confirmed in the agency's own words, by an archived copy of its page.

## 0.2.0

Published on 23 December 2026. Prepared on 22 December 2026 as the first version for publication. **Against 0.2.0rc2, words and metadata changed, and one exit status of the rebuild. No table changed, and no result:** every table file is byte for byte the one of 0.2.0rc2.

- **Attribution.** The licence texts of all sources were read, and `NOTICE` now holds what each asks for: the address of the licence, the source file with its date, a note of change, and the words a licence or an agency prescribes. New in it: the copyright notice and licence text of OSTN15, the statement of the Open Government Licence - Canada, IGN Spain's own form, the notice of PROJ, and the ownership of the EPSG Dataset. `docs/LICENSING.md` says for each licence what was read, where the note stands, and what is unclear.
- **The tables depend on the kind of processor.** Found while the tests for a clean machine were prepared: rebuilt on Intel code, one of the four tables of the Netherlands and France had one rate of 50,980 one step lower, and the others differed in the last digits of their headers. Nothing was above its bound. The README and `docs/TABLES.md` say so; before, they said byte for byte without that condition. The test of the rebuild compares bytes on Apple silicon. Elsewhere it compares rates, and allows one step in one cell of a thousand: a limit that was set after the difference had been seen.
- **The title of `docs/PROOF.md`** names the statement the document is about, and no longer gives a result a name that its own second paragraph withholds. The document says who has read it: AI models, and no person.
- **References to internal notes** are gone from the documents, the code and `specs.json`; the reasons themselves stand there.
- **The README is short,** and has the known limits in one place, a section on status and support, one on citing, and the set-up of the MCP server with `uvx`. The detail is in a new document, `docs/USE.md`, and in the documents that had it already.
- **Tests:** the MCP server is started as a client starts it, and each of its five tools is compared with the Python function; `NOTICE` is checked against the list of grids. `tools/fetch_grids.py` fetches the grids the tests need. Two workflows for GitHub, one for the tests and one for publishing.
- **The rebuild** no longer ends with status 1 where nothing differs. It counted the 30 tables of Brazil as a difference, because the package holds no hashes of tables it does not ship. It now says so and leaves them out of the comparison.
- **Where the tests have run:** on Linux x86-64 as well, on GitHub's machines, with Python 3.10 and 3.11 (PROJ 9.5.1) and 3.12 to 3.15 (PROJ 9.8.1): 119 passed and 1 skipped on each. The README has the list.
- **The source archive** takes its folders at the top of the source only. Before, a virtual environment inside the folder put its own `tests` and `src` folders into the archive.
- **Package metadata:** licence, author, links, keywords, classifiers.

## 0.2.0rc2 (release candidate, 22 December 2026)

- **The value `"proven"` of `kind` is now `"interval-checked"`:** in results, in `available()`, in the headers of the tables, on the command line and in the MCP server. The other value, `"empirically validated"`, stays. The new name says what was done: the constants behind the margin are bounded by interval arithmetic. It is not a proof of the number returned, which is computed from them in double precision with allowances and rests on a measured, not derived, distance between PROJ's inverse projection and the exact one (`docs/PROOF.md`, assumptions A8 and A5).
- **The table files.** The value was changed in the headers of the 222 tables that had it, of 369. No other entry of a header changed, and the packed rates are the same bytes. The hashes of those files in the manifest are new; `built_with` still names 0.2.0rc1, the version that built the tables.
- **A table with any other value of `kind` is refused,** with its path and the value. The old value is not read as the new one: a table built locally with 0.2.0rc1 has to be built again.
- **The rebuild** compares every byte of a table but the version of gridbound that its header names. The manifest gives that version for each table.

## 0.2.0rc1 (release candidate, 22 December 2026)

**Found on the way, and stated first.** While the tables for files with several grids were being built, three pairs of 10 m laid across an edge between two grids exceeded their bound by 1 to 2 micrometres (largest truth over bound 1.73), on the AGD66 table of AMG zone 52. PROJ widens the extent of each grid by 1e-5 of a cell and holds the grid's edge value in that sliver; the table had charged the jump on the edge line only. The charge at edges is now derived from PROJ's rule, every table gets targeted tests at each structural boundary, and the pair lengths of 1 cm and 1 m were added. All of this came after the failing pairs were seen. Release 0.1.0 was checked: it gives no bound in the places concerned (its tables stop a cell short of every grid edge).

New:

- **Direction and area.** `direction_bound` for a pair of points, `area_bound` for the vertices of a polygon, with the array forms. Same result object, same `None` with a reason, same `within()`.
- **Files with several grids:** tiles side by side and sub-grids inside a parent, as PROJ chooses among them. One table per file and pair of systems. New regions: Canada (national NAD27 grid, Quebec NAD27, Saskatchewan, Alberta), Australia's AGD66 and AGD84, Saxony. A path that touches an edge between grids pays a charge; `Result.jump_m` gives it.
- **More single grids:** Alaska (across the 180th meridian), Baden-Württemberg.
- **The opposite direction** (new system to old), for files with one grid.
- **An interval-checked margin** where the module behind `docs/PROOF.md` has the projections and the Helmert form of the operation. `Result.kind` says for each result whether it rests on such a margin. The argument has had one reading besides its author's, by an AI model in a separate session, not by a person; it did not go through the projection formulas or the jet arithmetic line by line (`docs/PROOF.md` says what it checked).
- **Command line** (`gridbound bound | area | list | rebuild`) and a small **MCP server** over stdio (`gridbound-mcp`, optional extra `mcp`), both mirroring the Python functions.
- **Validation by random pairs plus targeted tests at structural boundaries** (`docs/VALIDATION.md`). 90,000 random pairs per table, where 0.1.0 had 70,000.
- **The coarse operation is checked at run time.** A table records the operation's whole definition as PROJ gave it at the build. A query compares it with the definition the installed PROJ gives, and returns no bound, with the reason, where they differ, where PROJ no longer lists the operation, or where it does not know one of the two systems. The version number is not compared.
- **The caller can name the grid** (`grid=`, by file name or sha256; `--grid` on the command line) where an operation has tables against more than one. Without a name, a question is answered against the default grid of its points or not at all: the first, in PROJ's ranking (smaller stated accuracy, then smaller area), of the grids this package has a table for and whose area of use holds the point. PROJ itself may take another operation, depending on the grids installed. There is no fall-back to another grid; the reason names a grid that has a bound. `Result.grid_choice` says why a result is against its grid; `grid_order()` lists the grids of an operation in the ranking. North of 40°N in the USA this means naming `us_noaa_conus.tif` (`docs/USE.md`).
- **The area bound concerns exact areas.** The README and `docs/METHOD.md` say that a plain shoelace sum on projected coordinates has a rounding error that can exceed the bound for small polygons, and to subtract a local origin first; a test shows both.
- Distortion maps per operation (`docs/maps/`), a technical note (`docs/NOTE.md`), licence files.

After a second review of the proof documents (by an AI model that had the documents and not the code; `docs/proof/REVIEW.md` answers each of its 22 findings):

- `docs/PROOF.md` states its result with the exact inverse of the source projection and passes to PROJ's inverse separately; `tools/inverse_check.py` measures PROJ's inverse against the exact one for every table with an interval-checked margin (`docs/proof/INVERSE.md`).
- A new assumption, A8: only the constants of a block are interval results; the arithmetic of a cell and of a query is double precision with allowances.
- The builder refuses a cell whose `δ` is above one half (it removes no cell of this release), refuses a block of the interval check that leaves the branch of a formula (none is refused), and refuses a grid whose cells are 8.99 times longer than wide or more (the largest is 4).
- A new targeted test, `corner_slivers`, in the square beyond a corner of a grid, where the sliver difference has a mixed term that `docs/METHOD.md` had left out; the charge already covered it.
- The documents now say what the code does where they said less or something else: the norm of a tensor of interval derivatives, the corners of a cell shared between grids, the cells a piece takes (the whole rectangle of its ends), `σ` (a smallest singular value, not a side), and when a cell gets a rate.
- The claim that a shoelace sum from a local origin is good to 1e-12 m² is withdrawn; it is false for a long narrow polygon. The bound given now goes with the extent of the polygon.
- No rate of any table changed.

Changed:

- Table format 2. Tables of 0.1.0 are not read.
- An Australian GDA94 to GDA2020 zone is one table over all tiles of the grid file; in 0.1.0 each tile was a table.
- `available()` lists an operation once per grid file.
- The validated area reaches the rim of a grid; in 0.1.0 it stopped one cell short.
- Build backend hatchling; the package installs from a read-only folder.
- Brazil stays out of the package (share-alike licence); its tables are still built and validated by the rebuild, and kept apart.
- Baden-Württemberg: the package ships the block table only, in both directions, with blocks of about 0.25 km (641 kB each; 1.7 times looser than the full table in the median). The full tables come from the local build and are listed with their hashes (`docs/TABLES.md`).

Left out, with the reason: see "Regions left out" in `docs/OPERATIONS.md` and `docs/LICENSING.md`.

## 0.1.0 (21 December 2026)

Distance bounds for 48 operations between 32 pairs of systems, 80 tables, estimated margin, "empirically validated" on 70,000 random pairs per table of 10 m and longer.
