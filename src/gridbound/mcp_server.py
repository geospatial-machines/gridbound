"""A small MCP server over stdio that mirrors the public functions of gridbound.

    pip install "gridbound[mcp]"
    gridbound-mcp                # or: python -m gridbound.mcp_server

It holds no language model and calls none: every tool is one call of the library, on the tables installed
with it or, for check_transformation, on pyproj. Where there is no bound, the answer has `bound: null` and a
`reason`, as in Python; no number is returned that the table does not support.
"""
from __future__ import annotations

import json

from .cli import _result_dict

LONGEST_ANSWER = 4000      # characters per group of points in an answer of check_transformation

INSTRUCTIONS = (
    "gridbound gives upper bounds on what a coarse (gridless) datum transformation adds to a distance, a direction or an area, "
    "compared with the national grid transformation as PROJ applies it. The bound is relative to the grid, not to the ground. "
    "Where the grid is at hand, use the grid: it gives the exact answer. A result with bound null has a reason and must not be "
    "replaced by a guess. Coordinates are in the source projected system, easting first. Call list_operations first to see which "
    "pairs of systems and which operations have a table. For any two systems, check_transformation says which operation pyproj uses "
    "at given points, whether a grid is missing or not used, and what to do; it describes a choice and gives no metres."
)


def list_operations() -> list[dict]:
    """The operations that have a table: pair of projected systems, coarse operation (name and EPSG code), the grid
    operation it is compared with, the grid file and its hash, the kind of bound, and the validated area as a
    longitude and latitude box. Where an operation has tables against several grids, `grid_rank` 1 is the
    default. `same_operation_in_proj` false means that PROJ, as installed with this server, defines the coarse
    operation differently from the table: no bound is then given for it."""
    import gridbound as gb
    return [dict(source_crs=o.source_crs, target_crs=o.target_crs, operation=o.operation, operation_code=o.operation_code,
                 stated_accuracy_m=o.stated_accuracy_m, reference=o.reference, reference_code=o.reference_code, grid=o.grid.name,
                 grid_sha256=o.grid.sha256, grid_rank=o.grid_rank, grids_for_operation=o.grids_for_operation,
                 same_operation_in_proj=o.same_operation_in_proj, kind=o.kind, variants=list(o.variants), validated_box=list(o.validated_box),
                 largest_position_difference_m=o.largest_position_difference_m, median_rate_ppm=o.median_rate_ppm,
                 largest_rate_ppm=o.largest_rate_ppm, licence=o.licence, attribution=o.attribution) for o in gb.available()]


def distance_bound(source_crs: str, target_crs: str, operation: str, point_a: list[float], point_b: list[float],
                   table: str = "full", grid: str | None = None, grid_sha256: str | None = None) -> dict:
    """An upper bound, in metres, on the error of the distance between two points if the coarse `operation` is
    used between the two systems in place of the national grid. Points are [easting, northing] in the source
    system. `operation` is the operation's name or EPSG code. `bound` is null, with a `reason`, where the table
    supports no bound. `grid` names the reference grid (file name or sha256) where the operation has tables
    against more than one; without it the default grid is used, and `relative_to` and `grid_choice` in the
    answer say which grid that was and why."""
    import gridbound as gb
    return _result_dict(gb.distance_bound(_crs(source_crs), _crs(target_crs), _crs(operation), tuple(point_a), tuple(point_b),
                                          table=table, grid=grid, grid_sha256=grid_sha256))


def direction_bound(source_crs: str, target_crs: str, operation: str, point_a: list[float], point_b: list[float],
                    table: str = "full", grid: str | None = None, grid_sha256: str | None = None) -> dict:
    """An upper bound, in radians, on the error of the direction from point_a to point_b: the angle between the
    line as the coarse operation gives it and as the grid operation gives it."""
    import gridbound as gb
    return _result_dict(gb.direction_bound(_crs(source_crs), _crs(target_crs), _crs(operation), tuple(point_a), tuple(point_b),
                                           table=table, grid=grid, grid_sha256=grid_sha256))


def area_bound(source_crs: str, target_crs: str, operation: str, vertices: list[list[float]],
               table: str = "full", grid: str | None = None, grid_sha256: str | None = None) -> dict:
    """An upper bound, in square metres, on the error of the area of a polygon. `vertices` are its corners in
    order, each [easting, northing] in the source system; the polygon is closed from the last to the first."""
    import gridbound as gb
    return _result_dict(gb.area_bound(_crs(source_crs), _crs(target_crs), _crs(operation), [tuple(v) for v in vertices],
                                      table=table, grid=grid, grid_sha256=grid_sha256))


def grid_order(source_crs: str, target_crs: str, operation: str, table: str = "full") -> list[dict]:
    """The grid files a coarse operation has a table against, in PROJ's ranking: the transformation with the
    smaller stated accuracy first, then the smaller area. The default at a point is the first of them whose area
    of use holds the point; PROJ itself may take another operation, depending on the grids installed. An empty
    list where the operation has no table between the two systems."""
    import gridbound as gb
    return [dict(grid=g.name, grid_sha256=g.sha256) for g in gb.grid_order(_crs(source_crs), _crs(target_crs), _crs(operation), table=table)]


def check_transformation(source_crs: str | int, target_crs: str | int, points: list[list[float]]) -> dict:
    """Which operation pyproj uses from one system to the other at these points, whether a grid is missing or not
    used, and what to do about it. It describes what `pyproj.Transformer.from_crs(source, target, always_xy=True)`
    does with its default settings, in the environment of this server; QGIS, GDAL, or other options may choose
    otherwise. It works for any two horizontal systems and reads no table.

    A system is given as text or as a number: "EPSG:31370", "31370" or 31370. `points` are [x, y] in the source
    system, easting or longitude first. The points of a group have the same operation and the same diagnosis:
    `status`, the flags `ballpark` and `outside_area`, the `operation` in use, the `alternative` the status points
    at with its grid files, an `advice` code, and a `message` that says it in words. `way` is Python that gives
    another operation; it was run at these points. A stated accuracy is EPSG's figure for an operation, not something
    measured at the points."""
    from ._check import check
    r = check(_crs(source_crs), _crs(target_crs), points)
    for longest in (300, 150, 75, 40):                      # the longest texts give way first
        d = r.as_dict(most_points=50, longest=longest)
        if len(json.dumps(d, indent=2)) < LONGEST_ANSWER * max(len(r.groups), 1):
            break
    return d


def _crs(s):
    s = str(s).strip()
    return int(s) if s.isdigit() else s


TOOLS = (list_operations, distance_bound, direction_bound, area_bound, grid_order, check_transformation)


def build_server():
    """The server with its six tools. Works with version 1 of the MCP package (FastMCP) and version 2 (MCPServer)."""
    try:
        try:
            from mcp.server.mcpserver import MCPServer as Server
        except ImportError:
            from mcp.server.fastmcp import FastMCP as Server
    except ImportError as e:                               # the extra is not installed
        raise SystemExit('gridbound-mcp needs the MCP package: pip install "gridbound[mcp]"') from e
    server = Server("gridbound", instructions=INSTRUCTIONS)
    for fn in TOOLS:
        server.tool()(fn)
    return server


def main() -> int:
    build_server().run("stdio")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
