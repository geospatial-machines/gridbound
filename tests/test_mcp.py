"""The MCP server. The first tests call its tool functions in this process. The last two start it as a
process of its own and speak to it over stdio with the MCP package's own client: once as a module, and once as the
installed command `gridbound-mcp`, with every tool called and every answer compared with the Python function."""
import asyncio
import json
import os
import sys
from pathlib import Path

import pytest

import gridbound as gb
from gridbound import mcp_server as ms

A, B = [105000.0, 195000.0], [105100.0, 195000.0]


def test_the_tools_mirror_the_library():
    r = gb.distance_bound(31370, 3812, "BD72 to ETRS89 (2)", tuple(A), tuple(B))
    d = ms.distance_bound("EPSG:31370", "EPSG:3812", "BD72 to ETRS89 (2)", A, B)
    assert d["bound"] == r.bound and d["unit"] == "m" and d["kind"] == r.kind and d["relative_to"]["sha256"] == r.relative_to.sha256
    assert ms.direction_bound("31370", "3812", "15928", A, B)["unit"] == "rad"
    sq = [A, B, [105100.0, 195100.0], [105000.0, 195100.0]]
    assert ms.area_bound("31370", "3812", "15928", sq)["bound"] == gb.area_bound(31370, 3812, 15928, [tuple(v) for v in sq]).bound
    assert len(ms.list_operations()) == len(gb.available())
    order = ms.grid_order("26713", "32613", "1182")
    assert [g["grid"] for g in order] == [g.name for g in gb.grid_order(26713, 32613, 1182)] and len(order) == 2
    assert ms.grid_order("31370", "4326", "x") == []


def test_no_bound_is_null_with_a_reason():
    d = ms.distance_bound("31370", "3812", "15928", A, [5000.0, 195000.0])
    assert d["bound"] is None and d["reason"] and d["rate_ppm"] is None and d["kind"] is None
    d = ms.area_bound("31370", "3812", "15928", [A, B])
    assert d["bound"] is None and "three" in d["reason"]
    d = ms.distance_bound("31370", "4326", "x", A, B)
    assert d["bound"] is None and "no table for this pair of systems" in d["reason"]


def test_check_transformation_gives_the_same_fields(only_grids):
    """The fields are those of the Python result, with a tolerance and without; a short answer is that result."""
    from test_check import at
    only_grids()
    p, q = list(at(31370, 4.4, 50.9)), [320422.0, 5813290.0]
    d = ms.check_transformation(31370, "EPSG:3812", [p])
    r = gb.check(31370, 3812, p)
    assert d == r.as_dict(most_points=50, longest=300) and d == ms.check_transformation("31370", 3812, [p])
    assert set(d) == {f for f in r.__dataclass_fields__} and set(d["groups"][0]) == set(r.groups[0].__dataclass_fields__) | {"points_in_group"}
    d, r = ms.check_transformation(20255, 7855, [q], tolerance=5), gb.check(20255, 7855, q, tolerance=5)
    assert (d["position_verdict"], d["distance_verdict"], d["tolerance_m"]) == ("beyond", "not shown", 5.0)
    assert d["position_difference_m"] == list(r.position_difference_m) and d["groups"][0]["kind"] == "computed without a grid" and d["groups"][0]["message"] == r.groups[0].message
    assert ms.check_transformation(31370, 99999, [p])["status"] == "undetermined"
    only_grids("at_bev_AT_GIS_GRID_2021_09_28.tif")
    g = ms.check_transformation(4312, 4258, [[12.13, 47.856]])["groups"][0]
    assert (g["status"], g["no_grid_value"], g["advice"]) == ("grid_used", True, "check_points") and "The file has no value at this point" in g["message"]


def test_an_answer_stays_short(only_grids):
    """Under 4,000 characters for one group, whatever the operations are called and however many points there are. The last four are among
    the longest of a search through every grid operation in PROJ's database."""
    import numpy as np
    from test_check import ROWS, at, have_grid
    asked = [(f"row {k}", files, a, b, at(a, lon, lat), (1, 10, 1200)) for k, (lon, lat, a, b, _, _, more) in ROWS.items() if k in (3, 4, 8, 10, 17, 19, 20) for files in ([], more)]
    asked += [("4 steps, the scopes of each", [], 6322, 4152, (-158.34, 21.14), (10, 1200)), ("every state of the USA by name", [], 4267, 4269, (-100.0, 40.0), (10, 1200)),
              ("British Columbia", ["ca_nrc_ntv2_0.tif"], 8246, 4267, (-127.7137, 52.414), (10, 1200)), ("Newfoundland", ["ca_nrc_ntv2_0.tif"], 8252, 4269, (-57.2998, 49.0819), (10,))]
    for name, files, a, b, (x, y), numbers in asked:
        if not all(map(have_grid, files)):
            continue
        only_grids(*files)
        step = 1e-7 if abs(x) <= 180 else 0.01
        for n in numbers:
            d = ms.check_transformation(a, b, np.column_stack([x + step * np.arange(n), np.full(n, y)]).tolist(), tolerance=0.05)
            assert len(d["groups"]) == 1 and len(json.dumps(d, indent=2)) < 4000, (name, n)
            assert d["groups"][0]["message"] and d["groups"][0]["points_in_group"] == min(n, 1000) and d["points_given"] == n
            assert len(d["position_difference_m"]) >= {1: 1, 10: 2, 1200: 0}[n], (name, n)


def test_what_a_long_answer_refers_to(only_grids):
    """Nothing is lost where a long answer says "as alternative" or "as at 0": what it refers to stands in it."""
    from test_check import at
    only_grids("au_icsm_A66_National_13_09_01.tif")
    points = [list(at(20255, 144.96 + i / 1000, -37.81)) for i in range(12)]
    d, r = ms.check_transformation(20255, 7855, points, tolerance=0.05), gb.check(20255, 7855, points, tolerance=0.05)
    g, h = d["groups"][0], r.groups[0]
    assert len(d["position_difference_m"]) >= 10 and None not in d["position_difference_m"] and not any(d["position_reason"] + d["distance_reason"])
    assert g["message"] == h.message and g["relative_to"]["grids"][0]["sha256"] == h.relative_to.grids[0].sha256 and h.relative_to.operation == h.way_gives.name
    if h.alternative is not None:                                # PROJ 9.5.1 lists none here, and its answer is short enough as it is
        assert g["way_gives"] == "as alternative" and h.way_gives == h.alternative and g["relative_to"]["operation"] == "as alternative" and d["position_reason"] == []
    points = [list(at(31370, 4.4 + i / 1000, 50.9)) for i in range(30)]
    d, r = ms.check_transformation(31370, 3812, points), gb.check(31370, 3812, points)
    n = len(d["position_reason"])
    assert n >= 10 and d["position_reason"] == [r.position_reason[0]] + ["as at 0"] * (n - 1) and set(r.position_reason) == {r.position_reason[0]}


def test_there_is_no_language_model_in_it():
    import inspect
    src = inspect.getsource(ms)
    assert all(word not in src.lower() for word in ("anthropic", "openai", "sampling", "create_message", "completion"))


def payload(result):
    """What a tool returned: from the structured part of the answer, or from its text."""
    sc = getattr(result, "structuredContent", None) or getattr(result, "structured_content", None)
    if isinstance(sc, dict):
        return sc.get("result", sc)
    return json.loads(result.content[0].text)


def test_over_stdio():
    pytest.importorskip("mcp")
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    async def go():
        params = StdioServerParameters(command=sys.executable, args=["-m", "gridbound.mcp_server"])
        async with stdio_client(params) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                tools = await session.list_tools()
                names = {t.name for t in tools.tools}
                ok = await session.call_tool("distance_bound", dict(source_crs="31370", target_crs="3812", operation="15928", point_a=A, point_b=B))
                none = await session.call_tool("distance_bound", dict(source_crs="31370", target_crs="3812", operation="15928",
                                                                      point_a=A, point_b=[5000.0, 195000.0]))
                return names, payload(ok), payload(none)

    names, ok, none = asyncio.run(asyncio.wait_for(go(), 60))
    assert names == {"list_operations", "distance_bound", "direction_bound", "area_bound", "grid_order", "check_transformation"}
    assert ok["bound"] == gb.distance_bound(31370, 3812, 15928, tuple(A), tuple(B)).bound
    assert none["bound"] is None and none["reason"]


def as_data(r):
    """A result of the library as a client should get it, put together here from the object's own fields."""
    return dict(bound=r.bound, unit=r.unit, reason=r.reason, kind=r.kind, rate_ppm=r.rate_ppm, length_m=r.length_m, area_m2=r.area_m2,
                edge_charge_m=r.jump_m, relative_to=None if r.relative_to is None else dict(grid=r.relative_to.name, sha256=r.relative_to.sha256),
                grid_choice=r.grid_choice, table_version=r.table_version, bound_is="relative to the grid as PROJ applies it, not to the ground")


def test_the_installed_command_as_a_client_uses_it(only_grids):
    """gridbound-mcp in a process of its own: the list of tools, each of the six called once, and one question that
    has no bound. Every answer is compared, entry by entry, with what the Python function returns. The server sees no grid
    file, so neither does this process."""
    pytest.importorskip("mcp")
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client
    command = Path(sys.executable).with_name("gridbound-mcp" + (".exe" if os.name == "nt" else ""))
    if not command.exists():
        pytest.skip("gridbound-mcp is not installed beside this Python")

    london = ([530000.0, 180000.0], [530250.0, 180000.0])
    parcel = [[600000.0, 200000.0], [600100.0, 200000.0], [600100.0, 200100.0], [600000.0, 200100.0]]
    tacoma = ([538000.0, 5205000.0], [538200.0, 5205000.0])                    # as in examples/08: the default grid has no bound here, another has
    asked = {
        "distance_bound": dict(source_crs="31370", target_crs="3812", operation="BD72 to ETRS89 (2)", point_a=A, point_b=B),
        "direction_bound": dict(source_crs="EPSG:27700", target_crs="EPSG:32630", operation="1314", point_a=london[0], point_b=london[1]),
        "area_bound": dict(source_crs="21781", target_crs="25832", operation="1646", vertices=parcel),
        "grid_order": dict(source_crs="26713", target_crs="32613", operation="1182"),
        "list_operations": {},
        "check_transformation": dict(source_crs=31370, target_crs="EPSG:4326", points=[[152287.0, 176569.0]]),          # a number and a text
    }
    only_grids()
    without = dict(source_crs="26710", target_crs="32610", operation="1175", point_a=tacoma[0], point_b=tacoma[1])

    async def go():
        user_folder = {"PROJ_USER_WRITABLE_DIRECTORY": os.environ["PROJ_USER_WRITABLE_DIRECTORY"]}
        async with stdio_client(StdioServerParameters(command=str(command), args=[], env=user_folder)) as (read, write):
            async with ClientSession(read, write) as session:
                hello = await session.initialize()
                names = sorted(t.name for t in (await session.list_tools()).tools)
                raw = {name: await session.call_tool(name, args) for name, args in asked.items()}
                got = {name: payload(answer) for name, answer in raw.items()}
                return hello, names, got, payload(await session.call_tool("distance_bound", without)), raw["check_transformation"].content[0].text

    hello, names, got, none, text = asyncio.run(asyncio.wait_for(go(), 120))
    assert names == sorted(asked) and len(names) == 6
    assert len(text) < 4000 and json.loads(text) == got["check_transformation"]                     # what a client is sent, as text
    assert "must not be replaced by a guess" in hello.instructions
    want = {
        "distance_bound": as_data(gb.distance_bound(31370, 3812, "BD72 to ETRS89 (2)", tuple(A), tuple(B))),
        "direction_bound": as_data(gb.direction_bound(27700, 32630, 1314, *(tuple(p) for p in london))),
        "area_bound": as_data(gb.area_bound(21781, 25832, 1646, [tuple(v) for v in parcel])),
        "grid_order": [dict(grid=g.name, grid_sha256=g.sha256) for g in gb.grid_order(26713, 32613, 1182)],
        "list_operations": [dict(source_crs=o.source_crs, target_crs=o.target_crs, operation=o.operation, operation_code=o.operation_code, stated_accuracy_m=o.stated_accuracy_m,
                                 reference=o.reference, reference_code=o.reference_code, grid=o.grid.name, grid_sha256=o.grid.sha256, grid_rank=o.grid_rank,
                                 grids_for_operation=o.grids_for_operation, same_operation_in_proj=o.same_operation_in_proj, kind=o.kind, variants=list(o.variants),
                                 validated_box=list(o.validated_box), largest_position_difference_m=o.largest_position_difference_m, median_rate_ppm=o.median_rate_ppm,
                                 largest_rate_ppm=o.largest_rate_ppm, licence=o.licence, attribution=o.attribution) for o in gb.available()],
        "check_transformation": json.loads(json.dumps(gb.check(31370, 4326, (152287.0, 176569.0)).as_dict(most_points=50, longest=300))),
    }
    for name in names:
        assert got[name] == want[name], name
    assert all(got[n]["bound"] > 0 for n in ("distance_bound", "direction_bound", "area_bound")) and len(got["grid_order"]) == 2 and len(got["list_operations"]) == 203
    r = gb.distance_bound(26710, 32610, 1175, *(tuple(p) for p in tacoma))
    assert none == as_data(r) and none["bound"] is None and 'ask with grid="us_noaa_conus.tif"' in none["reason"]
