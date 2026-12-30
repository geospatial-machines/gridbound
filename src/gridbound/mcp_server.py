"""A small MCP server over stdio that mirrors the public functions of gridbound.

    pip install "gridbound[mcp]"
    gridbound-mcp                # or: python -m gridbound.mcp_server

It holds no language model and calls none: every tool is one call of the library, on the tables installed
with it or, for check_transformation, on pyproj. Where there is no bound, the answer has `bound: null` and a
`reason`, as in Python; no number is returned that the table does not support.
"""
from __future__ import annotations

import functools
import inspect
import json

from . import _listing as listing
from ._query import REASONS
from .cli import _result_dict

LONGEST_ANSWER = 4000      # characters per group of points in an answer of check_transformation

INSTRUCTIONS = (
    "Start with check_transformation: for any two systems it says which operation pyproj uses at your points, whether a grid is missing or "
    "not used, whether a height is converted, and what to do. Where PROJ can reach the grid it also gives, in metres, how far the operation "
    "in use and the one with the grid lie apart: a comparison of two routes, not an accuracy on the ground. Where the grid is at hand, use the "
    "grid: it gives the exact answer. If the grid cannot be used, call list_operations with the pair of systems, then distance_bound, direction_bound or "
    "area_bound: an upper bound on what the coarse (gridless) operation adds to a distance, a direction or an area, compared with the national "
    "grid transformation as PROJ applies it. The bound is relative to the grid, not to the ground. A result with bound null has a reason and "
    "must not be replaced by a guess. A number that is null has a reason and must not be replaced by a guess either. Coordinates are in the "
    "source system, easting or longitude first."
)


def list_operations(source_crs: str | int | None = None, target_crs: str | int | None = None, detail: bool = False) -> dict:
    """The coarse operations that have a table. Without a system: the pairs, as {source: {target: number of
    operations}}. With a source_crs, a target_crs or both: {source: {target: [operations]}}, with what a question for a
    bound needs. `operation` or `operation_code` names it there. `grid_rank` is PROJ's ranking among the grids with a
    table: the default at a point is the first whose area of use holds it; PROJ itself may take another operation.
    `validated_box` is west, south, east, north in degrees; `median_rate_ppm` is mm per km. `variants` stands only where
    there is no full table: ask with that `table`. `same_operation_in_proj` stands only where it is false: no bound here,
    and `no_bound_here` says why. `detail` gives every field, also the grid operation compared with, hash, kind and licence."""
    if source_crs is None and target_crs is None:
        return dict(pairs={s: {t: len(ops) for t, ops in to.items()} for s, to in listing.by_pair(listing.chosen(), bool).items()},
                    next=("detail needs a system. " if detail else "") + "Call list_operations again with source_crs, target_crs or both for the "
                    "operations. check_transformation needs no table and works for any other pair too.")
    source_crs, target_crs = (None if c is None else _crs(c) for c in (source_crs, target_crs))
    ops = listing.chosen(source_crs, target_crs)
    if not ops:
        return listing.nothing_found(source_crs, target_crs)
    return dict(operations=listing.by_pair(ops, listing.every_field if detail else listing.for_a_question))


def distance_bound(source_crs: str | int, target_crs: str | int, operation: str | int, point_a: list[float], point_b: list[float],
                   table: str = "full", grid: str | None = None, grid_sha256: str | None = None) -> dict:
    """An upper bound, in metres, on the error of the distance between two points if the coarse `operation` is
    used between the two systems in place of the national grid. Points are [easting, northing] in the source
    system. `operation` is a name or an EPSG code from list_operations. `bound` is null, with a `reason`, where the
    table supports none; where the pair or the operation has no table, `instead` names what has one. `grid` names the
    reference grid (file name or sha256) where there are several; without it the default is used, and `relative_to`
    and `grid_choice` say which that was and why."""
    import gridbound as gb
    return _answer(source_crs, target_crs, gb.distance_bound(_crs(source_crs), _crs(target_crs), _crs(operation), tuple(point_a), tuple(point_b),
                                          table=table, grid=grid, grid_sha256=grid_sha256))


def direction_bound(source_crs: str | int, target_crs: str | int, operation: str | int, point_a: list[float], point_b: list[float],
                    table: str = "full", grid: str | None = None, grid_sha256: str | None = None) -> dict:
    """An upper bound, in radians, on the error of the direction from point_a to point_b: the angle between the
    line as the coarse operation gives it and as the grid operation gives it."""
    import gridbound as gb
    return _answer(source_crs, target_crs, gb.direction_bound(_crs(source_crs), _crs(target_crs), _crs(operation), tuple(point_a), tuple(point_b),
                                           table=table, grid=grid, grid_sha256=grid_sha256))


def area_bound(source_crs: str | int, target_crs: str | int, operation: str | int, vertices: list[list[float]],
               table: str = "full", grid: str | None = None, grid_sha256: str | None = None) -> dict:
    """An upper bound, in square metres, on the error of the area of a polygon. `vertices` are its corners in
    order, each [easting, northing] in the source system; the polygon is closed from the last to the first."""
    import gridbound as gb
    return _answer(source_crs, target_crs, gb.area_bound(_crs(source_crs), _crs(target_crs), _crs(operation), [tuple(v) for v in vertices],
                                      table=table, grid=grid, grid_sha256=grid_sha256))


def check_transformation(source_crs: str | int, target_crs: str | int, points: list[list[float]], tolerance: float | None = None, epoch: float | None = None) -> dict:
    """Which operation pyproj uses from one system to the other at these points, whether a grid is missing or not used,
    what to do, and how many metres lie between that operation and the one with the grid. It describes
    `pyproj.Transformer.from_crs(source, target, always_xy=True)` with its default settings, in this server's
    environment; QGIS, GDAL or other options may choose otherwise. It works for any two systems but geocentric ones.

    A system is text or a number: "EPSG:31370" or 31370; with heights "EPSG:31370+5710", or 4979 for a GPS. `points` are
    [x, y] or [x, y, height] in the source system, easting or longitude first. A group has one operation and one
    diagnosis: `status`, the flags `ballpark`, `outside_area` and `no_grid_value` (the grid file in use has no value
    there), the `operation` in use, the `alternative` the status points at, an `advice` code, and a `message` that says
    it in words. `way` is Python for another operation, run at these points. A stated accuracy is EPSG's figure, not
    measured at the points.

    `epoch`: the date the coordinates hold for, mostly that of the measurement, a year with decimals: 2026.99. In an
    ITRF (PPP, Galileo HAS; ITRF2020 is EPSG:9990) they move with the ground. If the advice is "ask_with_epoch", ask
    your user for the date; do not guess it.

    In metres: `position_difference_m`, per point, how far apart the two routes put it; `distance_difference_m`, from
    each point to the next, the distance by the operation in use minus that by the other route. null: no number, and
    `position_reason` or `distance_reason` says why. A `tolerance` in metres gives each a verdict: "within", "beyond" or
    "not shown". Without a number it is "not shown", and `message` sets the stated accuracy against it.

    `height`: "converted", by `height_change_m` per point, up positive; "not_converted"; "no_heights": the message says
    what to ask with; "same_heights"; "ellipsoid_heights".

    In a long answer lists are cut to their first entries (`points_given` and `points_in_group` say how many there are),
    scopes, areas, `uses_grid` and a `url` cut or left out; "as alternative" or "as at 0" refers to what stands there; a list of
    reasons is empty where no number is null."""
    from pyproj import datadir

    from ._check import check
    datadir.set_data_dir(datadir.get_data_dir())           # PROJ remembers that a grid file was not there; this makes it look anew, for one fetched since the last question
    r = check(_crs(source_crs), _crs(target_crs), points, tolerance, epoch)
    # the texts give way first, then the lists; with a tolerance the message is longer, and then the scopes and areas go altogether before the last two numbers do, and `uses_grid`, which `grids` says too
    for most, longest in ((m, n) for m in (50, 20, 10, 5, 2, 1, 0) for n in (300, 150, 75, 40, 25, 0) if n or (tolerance is not None and m <= 2)):
        d = r.as_dict(most_points=most, longest=longest or 25)
        if longest <= 25:
            _said_once(d, leave_out=() if longest else ("scope", "area", "uses_grid"))
        if len(json.dumps(d, indent=2)) < LONGEST_ANSWER * max(len(r.groups), 1):
            break
    return d


def _said_once(d: dict, leave_out=()) -> None:
    """Takes out of an answer of check what stands in it elsewhere, what is null in an operation or a grid file, and the fields
    of an operation named in `leave_out`; with those also the address of a grid file that is here, or that the message has, a height
    of null, and what `relative_to` repeats of the operation it refers to."""
    for k in ("position_reason", "distance_reason"):
        first = {}
        d[k] = [why if why is None or first.setdefault(why, i) == i else f"as at {first[why]}" for i, why in enumerate(d[k])] if any(d[k]) else []
    for g in d["groups"]:
        alt, gives, other = g["alternative"], g["way_gives"], g["relative_to"]
        if leave_out and g.get("height") is None:
            g.pop("height", None)
        for name, op in (("alternative", alt), ("way_gives", gives)):
            if other and op and op["name"] == other["operation"]:
                other["operation"] = f"as {name}"
                for field in [f for f in ("accuracy_m", "grids") if leave_out and other[f] == op[f]]:
                    del other[field]
        if gives and gives == alt:
            g["way_gives"] = "as alternative"
        for entry, fields in [(op, ("source_crs", "target_crs", *leave_out)) for op in (g["operation"], alt, gives) if op] + [(f, ("sha256", "url")) for f in (other or {}).get("grids", ())]:
            for field in fields:
                if entry[field] is None or field in leave_out:
                    del entry[field]
        for f in (f for op in (g["operation"], alt, gives) if op and leave_out for f in op["grids"]):
            if f["installed"] or (f["url"] and f["url"] in g["message"]):
                del f["url"]


def _answer(source_crs, target_crs, r) -> dict:
    """The result as plain data, and `instead` where the pair or the operation asked for has no table: what does."""
    d = _result_dict(r)
    if r.reason == REASONS["no_pair"]:
        d["instead"] = listing.instead_of_a_pair(_crs(source_crs))
    elif r.reason == REASONS["no_operation"]:
        d["instead"] = listing.instead_of_an_operation(_crs(source_crs), _crs(target_crs))
    return d


def _crs(s):
    """A system or an operation as the library takes it. A client may send it with its quotes inside the text: one pair around it, "..." or
    '...', is taken off. Nothing else is guessed, and no WKT or PROJJSON begins with one."""
    s = str(s).strip()
    if len(s) > 2 and s[0] == s[-1] and s[0] in "\"'":
        s = s[1:-1].strip()
    return int(s) if s.isdigit() else s


TOOLS = (check_transformation, list_operations, distance_bound, direction_bound, area_bound)


def build_server():
    """The server with its five tools. Works with version 1 of the MCP package (FastMCP) and version 2 (MCPServer)."""
    from . import __version__
    try:
        try:
            from mcp.server.mcpserver import MCPServer as Server
            from mcp.server.mcpserver.exceptions import ToolError
        except ImportError:
            from mcp.server.fastmcp import FastMCP as Server
            from mcp.server.fastmcp.exceptions import ToolError
    except ImportError as e:                               # the extra is not installed
        raise SystemExit('gridbound-mcp needs the MCP package: pip install "gridbound[mcp]"') from e
    try:
        server = Server("gridbound", version=__version__, instructions=INSTRUCTIONS)
    except TypeError:                                      # version 1 has no such argument, and tells a client its own version
        server = Server("gridbound", instructions=INSTRUCTIONS)
        if hasattr(server, "_mcp_server"):
            server._mcp_server.version = __version__

    def with_its_reason(fn):
        """fn, whose ValueError reaches the client in the same words: from 2.1 on the MCP package passes on those of its own ToolError, and not of other exceptions."""
        @functools.wraps(fn)
        def tool(*args, **kwargs):
            try:
                return fn(*args, **kwargs)
            except ValueError as e:
                raise ToolError(str(e)) from e
        return tool

    for fn in TOOLS:
        server.tool(description=inspect.getdoc(fn))(with_its_reason(fn))       # without the indentation of the code: up to Python 3.12 a docstring keeps it, and a client was sent it
    return server


def main() -> int:
    build_server().run("stdio")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
