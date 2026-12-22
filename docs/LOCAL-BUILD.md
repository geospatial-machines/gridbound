# Building a table yourself

For a grid this release does not ship a table for, or for another edition of a grid.

**Germany** is the case in point. The German grid BeTA2007 is free to redistribute, but its licence does not say whether data derived from it may be passed on, so no German table ships. With your own copy of the grid you can build one.

## What you need

```bash
pip install "gridbound[build]"   # adds tifffile, imagecodecs, pyshp, pillow and mpmath; ".[build]" from a folder with the source
```

and the grid file as PROJ distributes it, for example from `https://cdn.proj.org/de_adv_BETA2007.tif`.

## Build

```bash
python -m gridbound.build \
    --key DE \
    --source-crs EPSG:31467 --target-crs EPSG:25832 \
    --grid /path/to/de_adv_BETA2007.tif \
    --country DEU \
    --out my-tables
```

This scans the grid and writes the tables of each coarse operation (three operations here: DHDN to ETRS89 (3), (4) and (5), each in its own part of the country): the full table, its block variant, and where the grid file holds a single grid the two tables for the opposite direction. Each is validated against PROJ as the shipped tables are (`docs/VALIDATION.md`): 90,000 random pairs, directions, 30,000 polygons, the pointwise check and the targeted tests at structural boundaries. It takes a minute or two. Nothing is written for a table whose validation finds anything above the bound; the command then ends with exit code 2 and says so.

Where the module behind `docs/PROOF.md` has the projections and the Helmert form of the operation, the table gets the interval-checked margin and `kind = "interval-checked"`; otherwise the estimated margin and `kind = "empirically validated"`, with the reason in its header.

- `--country` takes Natural Earth's three-letter code (`ADM0_A3`). The country's shape is fetched once from Natural Earth; with `--natural-earth` you can give your own copy of `ne_10m_admin_0_map_units.zip`.
- `--operation` builds one named coarse operation instead of the default choice.
- `--state` takes ISO 3166-2 codes of states or provinces (`DE-BW`, `CA-SK`) in place of a country; the shapes are Natural Earth's states and provinces.
- A file that holds several grids, side by side or nested, is one table: the builder reads PROJ's hierarchy from the file and checks its reading against PROJ, grid by grid.
- The two systems must be projected systems in metres, and PROJ must list an operation between them that uses this grid alone, forward and bilinearly. Otherwise the command says which rule failed and builds nothing.
- PROJ must be able to find the grid: the command adds the grid's folder to PROJ's search path for its own run.

## Use

```python
import gridbound

gridbound.use_tables("my-tables")       # or set the environment variable GRIDBOUND_TABLES
r = gridbound.distance_bound(31467, 25832, "DHDN to ETRS89 (3)", (3500000.0, 5400000.0), (3500500.0, 5400000.0))
r.bound_m, r.table_version
```

A table you build is yours to use. Whether you may pass it on depends on the licence of the grid, which is for you to check.

For Baden-Württemberg the package ships only the block table (blocks of about 0.25 km), in both directions; the full tables are built by `python -m gridbound.rebuild --only BW`, which also compares them with the hashes the package records (`docs/TABLES.md`).

## What a local table is tied to

Your grid file, by its hash; your PROJ version and its EPSG database; and the pair of systems you named. Build it again when any of these changes. If a later PROJ defines the coarse operation differently, the library notices: the table then gives no bound and says why.
