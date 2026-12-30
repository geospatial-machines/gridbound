"""The command line: gridbound check | bound | area | list | rebuild.

    gridbound check 31370 3812 152287 176569
    gridbound check 28355 7855 320422 5813290 321422 5813290 --tolerance 0.02
    gridbound check 4979 EPSG:31370+5710 4.35 50.85 100 --heights
    gridbound check 9990 3812 4.35 50.85 --epoch 2026.99
    gridbound bound 31370 3812 "BD72 to ETRS89 (2)" 105000 195000 105100 195000
    gridbound bound 31370 3812 15928 105000 195000 105100 195000 --direction
    gridbound area  31370 3812 15928 105000 195000 105100 195000 105100 195100 105000 195100
    gridbound list 31370 3812
    gridbound rebuild --work /tmp/gridbound-rebuild

Coordinates are in the source system, easting first. Where there is no bound, no number is printed: the
reason is, and the exit status is 1. `check` ends with 0 where it has a diagnosis, and with 1 where the answer is
undetermined. With --heights its coordinates are x, y and height for every point; --epoch is the date they hold for.
"""
from __future__ import annotations

import argparse
import json
import sys


def _result_dict(r) -> dict:
    """A result as plain data: the same fields as the Python object, `bound` null with a `reason` where there is none."""
    return dict(bound=r.bound, unit=r.unit, reason=r.reason, kind=r.kind, rate_ppm=r.rate_ppm, length_m=r.length_m, area_m2=r.area_m2,
                edge_charge_m=r.jump_m, relative_to=None if r.relative_to is None else dict(grid=r.relative_to.name, sha256=r.relative_to.sha256),
                grid_choice=r.grid_choice,
                table_version=r.table_version, bound_is="relative to the grid as PROJ applies it, not to the ground")


def _print_result(r, what: str, as_json: bool, tolerance) -> int:
    if as_json:
        d = _result_dict(r)
        if tolerance is not None:
            d["tolerance"], d["within_tolerance"] = tolerance, r.within(tolerance)
        print(json.dumps(d, indent=1))
        return 0 if r.bound is not None else 1
    if r.bound is None:
        print(f"no bound: {r.reason}")
        return 1
    unit = {"m": "m", "m2": "m2", "rad": "rad"}[r.unit]
    print(f"bound on the {what} error   {r.bound:.6g} {unit}" + (f"  ({r.bound_arcsec:.4g} arc-seconds)" if r.unit == "rad" else ""))
    if r.length_m is not None:
        print(f"length in the source system  {r.length_m:.6g} m")
    if r.area_m2 is not None:
        print(f"area in the source system    {r.area_m2:.6g} m2")
    print(f"largest local rate           {r.rate_ppm:.4g} ppm")
    print(f"kind                         {r.kind}")
    if r.jump_m:
        print(f"of which at grid edges       {r.jump_m:.3g} m")
    print(f"relative to the grid         {r.relative_to.name} (sha256 {r.relative_to.sha256[:16]}...), not to the ground")
    print(f"why this grid                {r.grid_choice}")
    print(f"table                        {r.table_version}")
    if tolerance is not None:
        print(f"within {tolerance:g} {unit}?            {'yes' if r.within(tolerance) else 'not shown'}")
    return 0


def _crs(s: str):
    return int(s) if s.isdigit() else s


def _op(s: str):
    return int(s) if s.isdigit() else s


def _any_letter() -> None:
    """A name of EPSG can hold a letter that the code page of a pipe or a file does not have, on Windows above all ("Côte d'Ivoire"
    in a Japanese one). It is then written as "?", and the command does not end by it."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure") and not (stream.encoding or "").lower().startswith("utf"):
            stream.reconfigure(errors="replace")


def main(argv=None) -> int:
    _any_letter()
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv and argv[0] == "rebuild":                       # everything after it goes to the rebuild
        from .rebuild import main as rebuild_main
        return rebuild_main(argv[1:])
    from . import __version__
    ap = argparse.ArgumentParser(prog="gridbound", description="Bounds on the distortion that a coarse datum transformation adds to "
                                 "distances, areas and directions. Where the grid is at hand, use the grid.")
    ap.add_argument("--version", action="version", version=f"gridbound {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)
    p = sub.add_parser("check", help="which operation pyproj uses between two systems at these points, whether a grid is missing or not used, what to do, and how many metres it makes",
                       description="Describes what pyproj.Transformer.from_crs(source, target, always_xy=True) does with its default settings, in this "
                       "environment, at these points. Where PROJ can reach the grid, both operations are run, and the difference is given in metres: in position, and "
                       "in the distance from each point to the next. Reads no table, downloads nothing. Exit status 0 with a diagnosis, 1 where the answer is undetermined.")
    p.add_argument("source_crs", help="the system the points are in, for example 31370 or EPSG:31370; with heights 4979 or EPSG:31370+5710")
    p.add_argument("target_crs", help="the system they are transformed to")
    p.add_argument("coordinates", nargs="+", type=float, metavar="X Y", help="x and y of each point in the source system: easting or longitude first; with --heights x, y and height")
    p.add_argument("--heights", action="store_true", help="every point has a height, in the unit of the source system: the coordinates are x y height x y height ...")
    p.add_argument("--tolerance", type=float, help="in metres: also say whether the differences are within this, beyond it, or neither shown")
    p.add_argument("--epoch", type=float, help="the date the coordinates hold for, as a rule that of the measurement: one for all points, a year with decimals, as in 2026.99. "
                   "It counts where a system moves with the ground, such as an ITRF, and between some that do not")
    p.add_argument("--json", action="store_true", help="print the result as JSON")
    for name, text in (("bound", "the bound for the distance (or direction) between two points"), ("area", "the bound for the area of a polygon")):
        p = sub.add_parser(name, help=text)
        p.add_argument("source_crs", help="source projected system, for example 31370 or EPSG:31370")
        p.add_argument("target_crs", help="target projected system")
        p.add_argument("operation", help="the coarse operation: its name or its EPSG code")
        p.add_argument("coordinates", nargs="+", type=float,
                       help="x1 y1 x2 y2" if name == "bound" else "x1 y1 x2 y2 x3 y3 ...: the corners in order, at least three")
        p.add_argument("--table", choices=("full", "block"), default="full", help="which variant of the table (default: full)")
        p.add_argument("--grid", help="the reference grid, by file name or sha256, where the operation has tables against more than one "
                       "(default: the first grid, in PROJ's ranking, among those with a table; `gridbound list` shows the order)")
        p.add_argument("--grid-sha256", help="only a table built on the grid file with this hash")
        p.add_argument("--tolerance", type=float, help="also say whether the bound is within this (metres, square metres or radians)")
        p.add_argument("--json", action="store_true", help="print the result as JSON")
        p.add_argument("--tables", action="append", default=[], help="also look for tables in this folder (may be repeated)")
        if name == "bound":
            p.add_argument("--direction", action="store_true", help="bound the direction from the first point to the second, in radians")
    p = sub.add_parser("list", help="the operations that have a table, all of them or those between two systems")
    p.add_argument("source_crs", nargs="?", help="only the operations from this system, for example 31370 or EPSG:31370")
    p.add_argument("target_crs", nargs="?", help="and to this one")
    p.add_argument("--json", action="store_true")
    p.add_argument("--tables", action="append", default=[])
    sub.add_parser("rebuild", help="rebuild every table from the original grid files (python -m gridbound.rebuild --help)")
    a = ap.parse_args(argv)

    if a.command == "check":
        n = 3 if a.heights else 2
        if len(a.coordinates) % n:
            ap.error("with --heights check takes x y height for every point" if a.heights else "check takes the points as x y pairs; with heights, add --heights")
        from ._check import UNDETERMINED, check
        try:
            r = check(_crs(a.source_crs), _crs(a.target_crs), list(zip(*(a.coordinates[k::n] for k in range(n)))), a.tolerance, a.epoch)
        except ValueError as e:                             # a tolerance or a date that is none
            ap.error(str(e))
        print(json.dumps(r.as_dict(), indent=1) if a.json else r)
        return 1 if r.status == UNDETERMINED else 0

    import gridbound as gb
    from ._table import KIND_INTERVAL
    for folder in a.tables:
        gb.use_tables(folder)
    if a.command == "list":
        from . import _listing as listing
        ops = gb.available() if a.source_crs is None else listing.chosen(a.source_crs, a.target_crs)
        if not ops and a.source_crs is not None:
            d = listing.nothing_found(a.source_crs, a.target_crs)
            targets = d["instead"].get("targets_with_a_table")
            print(json.dumps(d, indent=1) if a.json else d["reason"] + (f"; from there to {', '.join(targets)} there is one" if isinstance(targets, list) else "")
                  + f"\ngridbound check {listing.ANY_PAIR}")
            return 1
        if a.json:
            print(json.dumps([listing.every_field(o) for o in ops], indent=1))
            return 0
        for o in ops:
            rank = "" if o.grids_for_operation == 1 else (f", grid {o.grid_rank} of {o.grids_for_operation}" + (" (the default)" if o.grid_rank == 1 else ""))
            print(f"{o.source_crs:>12} to {o.target_crs:<12} {o.operation}  [{o.operation_code}]  against {o.reference}  "
                  f"({o.grid.name}{rank}); margin {'interval-checked' if o.kind == KIND_INTERVAL else 'estimated'}; rate median {o.median_rate_ppm:.3g} ppm, largest {o.largest_rate_ppm:.4g} ppm"
                  + ("" if o.same_operation_in_proj else "; NO BOUND HERE: PROJ here does not define this operation as the table has it"))
        print(f"{len(ops)} operation{'s' if len(ops) != 1 else ''}")
        differ = sum(not o.same_operation_in_proj for o in ops)
        if differ:
            print(f"{differ} of them give no bound with the PROJ installed here: its definition of the coarse operation is not the table's")
        return 0
    c = a.coordinates
    if a.command == "bound":
        if len(c) != 4:
            ap.error("bound takes four coordinates: x1 y1 x2 y2")
        fn = gb.direction_bound if a.direction else gb.distance_bound
        r = fn(_crs(a.source_crs), _crs(a.target_crs), _op(a.operation), (c[0], c[1]), (c[2], c[3]), table=a.table, grid=a.grid, grid_sha256=a.grid_sha256)
        return _print_result(r, "direction" if a.direction else "distance", a.json, a.tolerance)
    if len(c) % 2 or len(c) < 6:
        ap.error("area takes the corners as x y pairs, at least three corners")
    r = gb.area_bound(_crs(a.source_crs), _crs(a.target_crs), _op(a.operation), [(c[i], c[i + 1]) for i in range(0, len(c), 2)],
                      table=a.table, grid=a.grid, grid_sha256=a.grid_sha256)
    return _print_result(r, "area", a.json, a.tolerance)


if __name__ == "__main__":
    sys.exit(main())
