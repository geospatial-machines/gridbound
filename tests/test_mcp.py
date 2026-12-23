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


def test_check_transformation_gives_the_same_fields_and_stays_short(only_grids):
    """The fields are those of the Python result. For one group the answer stays under 4,000 characters, whatever the
    operations are called and however many points there are: scopes and names of areas are cut first."""
    import numpy as np
    from test_check import ROWS, at
    only_grids()
    p = list(at(31370, 4.4, 50.9))
    d = ms.check_transformation(31370, "EPSG:3812", [p])
    r = gb.check(31370, 3812, p)
    assert d == r.as_dict(most_points=50, longest=300) and d == ms.check_transformation("31370", 3812, [p])
    assert set(d) == {f for f in r.__dataclass_fields__} and set(d["groups"][0]) == set(r.groups[0].__dataclass_fields__) | {"points_in_group"}
    asked = {f"row {k}": (a, b, [at(a, lon, lat)]) for k, (lon, lat, a, b, *_) in ROWS.items()}
    asked["4 steps, the scopes of each"] = (6322, 4152, [(-158.34, 21.14)])
    asked["every state of the USA by name"] = (4267, 4269, [(-100.0, 40.0)])
    asked["1,200 points"] = (31370, 3812, np.column_stack([np.linspace(100000, 200000, 1200), np.full(1200, 170000.0)]).tolist())
    for name, question in asked.items():
        d = ms.check_transformation(*question)
        assert len(d["groups"]) == 1 and d["groups"][0]["message"], name
        assert len(json.dumps(d, indent=2)) < 4000, name
    assert d["groups"][0]["points_in_group"] == 1000 and len(d["groups"][0]["points"]) == 50 and "1,000 of the 1,200" in d["note"]
    assert ms.check_transformation(31370, 99999, [p])["status"] == "undetermined"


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
