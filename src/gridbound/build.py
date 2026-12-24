"""Build and validate a table from your own copy of a grid.

    python -m gridbound.build --key DE --source-crs EPSG:31467 --target-crs EPSG:25832 \\
        --grid /path/to/de_adv_BETA2007.tif --country DEU --out my-tables

Then `gridbound.use_tables("my-tables")`, or set GRIDBOUND_TABLES. See docs/LOCAL-BUILD.md.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

from ._build import BuildError
from ._fetch import fetch
from ._make import BoundExceeded, make_region

HERE = Path(__file__).resolve().parent


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m gridbound.build", description=__doc__.split("\n\n")[0])
    ap.add_argument("--key", required=True, help="a short name for the region, used in the table name")
    ap.add_argument("--source-crs", required=True, help="the old projected system, e.g. EPSG:31467")
    ap.add_argument("--target-crs", required=True, help="the new projected system, e.g. EPSG:25832")
    ap.add_argument("--grid", required=True, help="path of the grid file (GeoTIFF, as PROJ distributes it)")
    ap.add_argument("--country", nargs="+", help="Natural Earth ADM0_A3 code(s) of the country, e.g. DEU")
    ap.add_argument("--state", nargs="+", help="instead of --country: ISO 3166-2 code(s) of states or provinces, e.g. DE-BW")
    ap.add_argument("--operation", nargs="*", help="coarse operation(s) by name or code (default: the best one of each area)")
    ap.add_argument("--natural-earth", help="path of Natural Earth's shapes: ne_10m_admin_0_map_units.zip for --country, "
                                             "ne_10m_admin_1_states_provinces.zip for --state (default: fetched)")
    ap.add_argument("--out", required=True, help="folder for the table(s)")
    ap.add_argument("--pairs", type=int, default=10_000)
    ap.add_argument("--polygons", type=int, default=10_000)
    ap.add_argument("--no-block", action="store_true")
    ap.add_argument("--licence", default="", help="licence of the grid, recorded in the table")
    ap.add_argument("--attribution", default="")
    args = ap.parse_args(argv)

    os.environ["PROJ_NETWORK"] = "OFF"
    import pyproj
    grid = Path(args.grid).resolve()
    pyproj.datadir.append_data_dir(str(grid.parent))
    pyproj.network.set_network_enabled(False)
    if bool(args.country) == bool(args.state):
        ap.error("give either --country or --state")
    kind = "admin1" if args.state else "admin0"
    if args.natural_earth:
        ne_zip = Path(args.natural_earth)
    else:
        ne = json.loads((HERE / "specs.json").read_text(encoding="utf-8"))["natural_earth"][kind]
        ne_zip = fetch(ne["url"], ne["sha256"], Path(args.out) / "_naturalearth")
    mask = dict(source=kind, field="iso_3166_2", values=list(args.state)) if args.state else dict(source=kind, field="ADM0_A3", values=list(args.country))
    spec = dict(key=args.key, name=args.key, source_crs=args.source_crs, target_crs=args.target_crs, mask=mask,
                licence=args.licence, attribution=args.attribution)
    try:
        recs = make_region(spec, grid, ne_zip, args.out, pairs=args.pairs, polygons=args.polygons, block=not args.no_block, operations=args.operation)
    except BuildError as e:
        print(f"not built: {e}")
        return 1
    except BoundExceeded as e:
        print(f"STOP. Above the bound: {e}\nNo table was written. Please report this.")
        return 2
    print(f"{len(recs)} table(s) in {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
