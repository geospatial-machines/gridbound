"""The MCP server. The first tests call its tool functions in this process. The others start it as a process of its own and
speak to it over stdio with the MCP package's own client: once as a module, else as the installed command `gridbound-mcp`.
There every tool is called and every answer compared with the Python function; the answers are counted, in characters, as
the client receives them; and four conversations are held in which each question uses only what an earlier answer said."""
import asyncio
import json
import os
import shutil
import sys
import sysconfig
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


def listed():
    """Every pair of systems with a table, and the operations between them as Python gives them."""
    pairs = {}
    for o in gb.available():
        pairs.setdefault((o.source_crs, o.target_crs), []).append(o)
    return pairs


def test_the_list_without_a_system_gives_the_pairs():
    d = ms.list_operations()
    assert {(s, t): n for s, to in d["pairs"].items() for t, n in to.items()} == {pair: len(ops) for pair, ops in listed().items()}
    assert "source_crs" in d["next"] and "check_transformation" in d["next"] and set(d) == {"pairs", "next"}
    assert ms.list_operations(detail=True)["pairs"] == d["pairs"] and "detail needs a system" in ms.list_operations(detail=True)["next"]


def test_the_list_for_systems_gives_what_a_question_needs():
    """For every pair, every source and every target: the operations, all of them and no other, each with its fields, and short."""
    pairs, seven = listed(), {"operation", "operation_code", "stated_accuracy_m", "grid", "grid_rank", "validated_box", "median_rate_ppm"}
    asked = [(s, t) for s, t in pairs] + [(s, None) for s in {s for s, _ in pairs}] + [(None, t) for t in {t for _, t in pairs}]
    assert len(pairs) == 104 and len(asked) > 250
    for source, target in asked:
        d = ms.list_operations(source, target)
        assert set(d) == {"operations"} and len(json.dumps(d, indent=2)) <= 4000, (source, target)
        got = {(s, t): ops for s, to in d["operations"].items() for t, ops in to.items()}
        assert set(got) == {(s, t) for s, t in pairs if source in (None, s) and target in (None, t)}
        for pair, ops in got.items():
            want = {(o.operation, o.operation_code, o.stated_accuracy_m, o.grid.name, o.grid_rank, tuple(o.validated_box), o.median_rate_ppm): o for o in pairs[pair]}
            assert len(ops) == len(want)
            for e in ops:
                o = want[tuple(tuple(e[k]) if k == "validated_box" else e[k] for k in ("operation", "operation_code", "stated_accuracy_m", "grid", "grid_rank", "validated_box", "median_rate_ppm"))]
                assert set(e) - seven == ({"variants"} if "full" not in o.variants else set()) | (set() if o.same_operation_in_proj else {"same_operation_in_proj", "no_bound_here"})
                assert e.get("variants", ["block"]) == ["block"] and e.get("same_operation_in_proj", False) is False
    only_block = [e for d in (ms.list_operations(31467), ms.list_operations(None, 31467)) for to in d["operations"].values() for ops in to.values() for e in ops]
    assert len(only_block) == 2 and all(e["variants"] == ["block"] for e in only_block)


def test_an_operation_that_proj_defines_differently_says_what_that_means(monkeypatch):
    from gridbound import _query
    path = next(e["path"] for e in _query._get_index() if e["source"] == "EPSG:31370" and e["target"] == "EPSG:3812" and e["variant"] == "full")
    monkeypatch.setitem(_query._op_state, path, "operation_differs")
    [e] = ms.list_operations(31370, 3812)["operations"]["EPSG:31370"]["EPSG:3812"]
    assert e["same_operation_in_proj"] is False and e["no_bound_here"] == ms.distance_bound(31370, 3812, 15928, A, B)["reason"] == _query.REASONS["operation_differs"]


def test_detail_gives_every_field():
    pairs = listed()
    d = ms.list_operations("26710", "32610", detail=True)["operations"]["EPSG:26710"]["EPSG:32610"]
    assert len(d) == len(pairs["EPSG:26710", "EPSG:32610"]) == 4
    for e in d:
        [o] = [o for o in pairs["EPSG:26710", "EPSG:32610"] if (o.operation_code, o.grid.sha256) == (e["operation_code"], e["grid_sha256"])]
        assert e == dict(source_crs=o.source_crs, target_crs=o.target_crs, operation=o.operation, operation_code=o.operation_code, stated_accuracy_m=o.stated_accuracy_m,
                         reference=o.reference, reference_code=o.reference_code, grid=o.grid.name, grid_sha256=o.grid.sha256, grid_rank=o.grid_rank,
                         grids_for_operation=o.grids_for_operation, same_operation_in_proj=o.same_operation_in_proj, kind=o.kind, variants=list(o.variants),
                         validated_box=list(o.validated_box), largest_position_difference_m=o.largest_position_difference_m, median_rate_ppm=o.median_rate_ppm,
                         largest_rate_ppm=o.largest_rate_ppm, licence=o.licence, attribution=o.attribution)


def test_systems_compare_as_in_the_bound_functions():
    one = ms.list_operations(31370, 3812)
    assert all(ms.list_operations(s, t) == one for s in (31370, "31370", "EPSG:31370", "epsg:31370", " 31370 ") for t in (3812, "3812", "EPSG:3812"))
    assert ms.list_operations("esri:102114") == ms.list_operations("ESRI:102114") and "operations" in ms.list_operations("esri:102114")


def test_a_pair_of_quotes_around_the_text_is_taken_off(only_grids):
    """A client may send a system or an operation with its quotes inside the text. Each of the five tools then answers as without them,
    whichever of the texts has them, also where there is no bound and where a system is WKT or PROJJSON."""
    from pyproj import CRS
    from test_check import at
    only_grids()
    line, sq, p = dict(point_a=A, point_b=B), dict(vertices=[A, B, [105100.0, 195100.0], [105000.0, 195100.0]]), dict(points=[list(at(31370, 4.4, 50.9))], tolerance=0.05)
    pair, bd72, wgs84 = dict(source_crs="EPSG:31370", target_crs="3812"), CRS(31370), dict(source_crs="EPSG:31370", target_crs="EPSG:4326")
    asked = [(bound, dict(pair, operation=op), more, lambda d: d["bound"] > 0) for bound, more in ((ms.distance_bound, line), (ms.direction_bound, line), (ms.area_bound, sq))
             for op in ("15928", "EPSG:15928", "BD72 to ETRS89 (2)")]
    asked += [(ms.distance_bound, dict(pair, operation="BD72 to ETRS89"), line, lambda d: d["instead"]["operations"][0]["operation_code"] == "EPSG:15928"),
              (ms.distance_bound, dict(wgs84, operation="15929"), line, lambda d: d["instead"]["targets_with_a_table"] == ["EPSG:3812"]),
              (ms.list_operations, pair, {}, lambda d: d["operations"]["EPSG:31370"]["EPSG:3812"]), (ms.list_operations, pair, dict(detail=True), lambda d: d["operations"]["EPSG:31370"]["EPSG:3812"]),
              (ms.list_operations, dict(source_crs="31370"), {}, lambda d: d["operations"]), (ms.list_operations, wgs84, {}, lambda d: d["instead"]["targets_with_a_table"] == ["EPSG:3812"])]
    asked += [(ms.check_transformation, systems, p, lambda d: d["status"] == "grid_missing") for systems in
              (pair, dict(source_crs=bd72.to_wkt(), target_crs="3812"), dict(source_crs=bd72.to_wkt(pretty=True), target_crs="EPSG:3812"), dict(source_crs=bd72.to_json(), target_crs=CRS(3812).to_json()))]
    for tool, texts, more, has in asked:
        plain = tool(**texts, **more)
        assert has(plain), (tool.__name__, texts)
        for quote in "\"'":
            for some in (set(texts), *({k} for k in texts)):
                assert tool(**{k: f"{quote}{v}{quote}" if k in some else v for k, v in texts.items()}, **more) == plain, (tool.__name__, quote, some)


def test_nothing_but_one_pair_of_quotes_is_taken_off(only_grids):
    only_grids()
    for text in ('"EPSG:31370', "EPSG:31370'", "\"EPSG:31370'", '""EPSG:31370""', "\u201cEPSG:31370\u201d", "`EPSG:31370`", "[EPSG:31370]", '"', '""'):
        d = ms.check_transformation(text, 3812, [A])
        assert d["status"] == "undetermined" and d["reason"].startswith("pyproj does not know the system"), text
        assert "operations" not in ms.list_operations(text) and ms.distance_bound(text, 3812, 15928, A, B)["reason"] == "no table for this pair of systems", text


def test_nothing_found_says_what_there_is_instead():
    d = ms.list_operations(31370, 4326)
    assert d["reason"] == "no table for this pair of systems" and d["instead"]["targets_with_a_table"] == ["EPSG:3812"]
    for d in (d, ms.list_operations(4326, 31370), ms.list_operations(4326), ms.list_operations(None, 4326), ms.list_operations("nonsense")):
        assert "operations" not in d and d["reason"] and "any two systems, with heights or without" in d["instead"]["check_transformation"] and [] not in d["instead"].values()


def test_the_list_gives_the_grids_in_the_order_of_grid_order():
    """What the tool grid_order gave stands in the list: for every operation with a full table the same grids in the same order.
    And the name and the code in the list are both taken by the functions."""
    n = 0
    for (s, t), ops in listed().items():
        here = ms.list_operations(s, t)["operations"][s][t]
        for name, code in {(o.operation, o.operation_code) for o in ops}:
            grids = [e["grid"] for e in here if e["operation_code"] == code and "variants" not in e]
            assert grids == [g.name for g in gb.grid_order(s, t, code)] == [g.name for g in gb.grid_order(s, t, name)], (s, t, code)
            n += bool(grids)
    assert n == 164                                             # the other two have a block table only


def test_instead_stands_only_where_the_pair_or_the_operation_has_no_table():
    names = lambda d: [o["operation"] for o in d["instead"]["operations"]]
    sq = [A, B, [105100.0, 195100.0], [105000.0, 195100.0]]
    for bound, points in ((ms.distance_bound, (A, B)), (ms.direction_bound, (A, B)), (ms.area_bound, (sq,))):
        d = bound(31370, 3812, "BD72 to ETRS89", *points)
        assert d["bound"] is None and d["reason"] == "no table for this operation between these systems" and d["instead"] == {"operations": [{"operation": "BD72 to ETRS89 (2)", "operation_code": "EPSG:15928"}]}
        d = bound(31370, 4326, 15929, *points)
        assert d["bound"] is None and d["reason"] == "no table for this pair of systems" and set(d["instead"]) == {"targets_with_a_table", "check_transformation"}
        assert "instead" not in bound(31370, 3812, 15928, *points)
    d = ms.distance_bound(26710, 32610, "x", A, B)                         # three operations, one of them with two grids
    assert names(d) == ["NAD27 to WGS 84 (6)", "NAD27 to WGS 84 (10)", "NAD27 to WGS 84 (13)"]
    for d in (ms.distance_bound(31370, 3812, 15928, A, [5000.0, 195000.0]), ms.distance_bound(31467, 25832, 1778, [3500000.0, 5400000.0], [3500100.0, 5400000.0]),
              ms.distance_bound(31370, 3812, 15928, A, B, grid="another.tif")):
        assert d["bound"] is None and d["reason"] and "instead" not in d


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
              ("British Columbia", ["ca_nrc_ntv2_0.tif"], 8246, 4267, (-127.7137, 52.414), (10, 1200)), ("Newfoundland", ["ca_nrc_ntv2_0.tif"], 8252, 4269, (-57.2998, 49.0819), (10,)),
              ("the USA, swapped", [], 4267, 4269, (40.0, -100.0), (1, 10, 1200)), ("no coordinates, swapped", [], 4326, 3857, (40.0, -100.0), (1, 10, 1200)), ("Paris to NAD83, swapped", [], 4807, 4269, (54.0, 0.5), (1, 10, 1200))]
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


def test_an_address_gives_way_where_nobody_misses_it(only_grids):
    """The last thing a long answer leaves out is the address of a file: of one that is installed, or where the message has it. From Ostend height to the Dutch one four files are missing."""
    from test_check import at
    only_grids()
    x, y = at(31370, 5.3, 51.4)
    points = [[x + 0.01 * i, y, 100.0] for i in range(1200)]
    d = ms.check_transformation("EPSG:31370+5710", "EPSG:28992+5709", points, tolerance=0.05)
    [g] = d["groups"]
    files = [f for op in (g["operation"], g["alternative"]) for f in op["grids"]]
    assert len(files) == 4 and len(json.dumps(d, indent=2)) < 4000 and all("url" not in f and not f["installed"] and f"https://cdn.proj.org/{f['name']}" in g["message"] for f in files)
    d = ms.check_transformation("EPSG:31370+5710", "EPSG:28992+5709", points[:1])               # one point: there is room for them
    assert all(f["url"] == f"https://cdn.proj.org/{f['name']}" for f in d["groups"][0]["alternative"]["grids"])
    answer = dict(position_reason=[], distance_reason=[], groups=[dict(message="A message.", way_gives=None, relative_to=None, operation=None, alternative=dict(
        name="A", source_crs=None, target_crs=None, scope="", area="", grids=[dict(name=n, installed=here, url=url) for n, here, url in (("a", True, "u/a"), ("b", False, "u/b"), ("c", False, None))]))])
    ms._said_once(answer, leave_out=("scope", "area"))
    assert [f.get("url", "gone") for f in answer["groups"][0]["alternative"]["grids"]] == ["gone", "u/b", None]                    # b: the message does not have it; c: PROJ gives none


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


def the_command():
    """The installed command gridbound-mcp: in the folder for scripts, which on Windows is not that of python.exe."""
    command = Path(sysconfig.get_path("scripts")) / ("gridbound-mcp" + (".exe" if os.name == "nt" else ""))
    if not command.exists():
        pytest.skip("gridbound-mcp is not installed for this Python")
    return command


def talk(go, limit=120, folder=None):
    """What go(ask, hello, tools, said) returns, held with the installed command gridbound-mcp in a process of its own. ask(tool, **arguments)
    gives an answer as data, or the text of a refusal; `said` collects the texts of the answers as the client received them. The server sees no
    grid files, or those in `folder`."""
    pytest.importorskip("mcp")
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client
    command = the_command()

    async def session():
        user_folder = {"PROJ_USER_WRITABLE_DIRECTORY": str(folder or os.environ["PROJ_USER_WRITABLE_DIRECTORY"]), "PROJ_NETWORK": "OFF"}
        async with stdio_client(StdioServerParameters(command=str(command), args=[], env=user_folder)) as (read, write):
            async with ClientSession(read, write) as client:
                hello, said = await client.initialize(), []

                async def ask(tool, **arguments):
                    answer = await client.call_tool(tool, arguments)
                    said.append("".join(part.text for part in answer.content))
                    refused = getattr(answer, "isError", None) or getattr(answer, "is_error", None)
                    return said[-1] if refused else json.loads(said[-1])

                return await go(ask, hello, (await client.list_tools()).tools, said)

    return asyncio.run(asyncio.wait_for(session(), limit))


def test_what_a_client_is_sent_first():
    """The server's own version, the tools, and how long their definitions are with the instructions."""
    async def go(ask, hello, tools, said):
        return hello, tools
    hello, tools = talk(go)
    server = getattr(hello, "serverInfo", None) or hello.server_info
    assert (server.name, server.version) == ("gridbound", gb.__version__)
    assert [t.name for t in tools] == ["check_transformation", "list_operations", "distance_bound", "direction_bound", "area_bound"]
    assert hello.instructions.startswith("Start with check_transformation") and "relative to the grid, not to the ground" in hello.instructions and hello.instructions.count("must not be replaced by a guess") == 2

    def plain(x):                                              # version 1 of the MCP package gives every field a title of its own
        return {k: plain(v) for k, v in x.items() if k != "title"} if isinstance(x, dict) else [plain(v) for v in x] if isinstance(x, list) else x
    definitions = json.dumps([plain(t.model_dump(mode="json", by_alias=True, exclude_none=True)) for t in tools])
    assert len(definitions) + len(hello.instructions) <= 8000 and not any("\n " in t.description for t in tools)             # and the same on every Python: no indentation


def test_the_answers_are_short_as_the_client_receives_them():
    """The pairs in at most 6,000 characters; the longest answers for a pair, a source and a target in at most 4,000."""
    pairs = listed()
    size = lambda source, target: len(json.dumps(ms.list_operations(source, target)))
    longest = [max(pairs, key=lambda p: size(*p)), (max({s for s, _ in pairs}, key=lambda s: size(s, None)), None), (None, max({t for _, t in pairs}, key=lambda t: size(None, t)))]

    async def go(ask, hello, tools, said):
        assert len((await ask("list_operations"))["pairs"]) == len({s for s, _ in pairs})
        for source, target in longest:
            assert await ask("list_operations", source_crs=source, target_crs=target) == ms.list_operations(source, target)
        return [len(text) for text in said]
    whole, *others = talk(go)
    assert whole <= 6000 and max(others) <= 4000


def test_every_tool_takes_numbers():
    async def go(ask, hello, tools, said):
        sq = [A, B, [105100.0, 195100.0], [105000.0, 195100.0]]
        for tool, points in (("distance_bound", dict(point_a=A, point_b=B)), ("direction_bound", dict(point_a=A, point_b=B)), ("area_bound", dict(vertices=sq))):
            number = await ask(tool, source_crs=31370, target_crs=3812, operation=15928, **points)
            assert number["bound"] > 0 and number == await ask(tool, source_crs="31370", target_crs="EPSG:3812", operation="15928", **points)
        assert await ask("list_operations", source_crs=31370, target_crs=3812) == await ask("list_operations", source_crs="EPSG:31370", target_crs="3812")
        assert (await ask("check_transformation", source_crs=31370, target_crs=3812, points=[A]))["groups"][0]["status"] == "grid_missing"
    talk(go)


def test_every_tool_takes_text_with_its_quotes():
    """As the client sends it: "\\"EPSG:31370\\"" where "EPSG:31370" was meant."""
    async def go(ask, hello, tools, said):
        sq = [A, B, [105100.0, 195100.0], [105000.0, 195100.0]]
        pair, quoted = dict(source_crs="EPSG:31370", target_crs="EPSG:3812"), dict(source_crs='"EPSG:31370"', target_crs='"EPSG:3812"')
        for tool, points in (("distance_bound", dict(point_a=A, point_b=B)), ("direction_bound", dict(point_a=A, point_b=B)), ("area_bound", dict(vertices=sq))):
            plain = await ask(tool, **pair, operation="EPSG:15928", **points)
            assert plain["bound"] > 0 and plain == await ask(tool, **quoted, operation='"EPSG:15928"', **points)
        plain = await ask("list_operations", **pair)
        assert plain["operations"] and plain == await ask("list_operations", **quoted)
        plain = await ask("check_transformation", **pair, points=[A], tolerance=0.05)
        assert plain["groups"][0]["status"] == "grid_missing" and plain == await ask("check_transformation", **quoted, points=[A], tolerance=0.05)
    talk(go)


def test_a_refused_question_comes_with_its_reason():
    """Points with two and with three numbers in one call, and a tolerance of 0: check refuses both, and the client reads the sentence
    that Python gives."""
    asked, why = [dict(points=[A, [*A, 100.0]]), dict(points=[A], tolerance=0)], []
    for more in asked:
        with pytest.raises(ValueError) as refusal:
            gb.check(31370, 3812, **more)
        why.append(str(refusal.value))
    assert "for every point" in why[0] and "tolerance" in why[1]

    async def go(ask, hello, tools, said):
        return [await ask("check_transformation", source_crs=31370, target_crs=3812, **more) for more in asked]
    assert talk(go) == [f"Error executing tool check_transformation: {sentence}" for sentence in why]


def test_conversation_with_numbers_only():
    async def go(ask, hello, tools, said):
        return await ask("distance_bound", source_crs=31370, target_crs=3812, operation=15928, point_a=[105000, 195000], point_b=[105100, 195000])
    d = talk(go)
    assert round(d["bound"], 6) == 0.001784 and d["bound"] == gb.distance_bound(31370, 3812, 15928, tuple(A), tuple(B)).bound


def test_conversation_with_half_a_name():
    async def go(ask, hello, tools, said):
        first = await ask("distance_bound", source_crs=31370, target_crs=3812, operation="BD72 to ETRS89", point_a=A, point_b=B)
        assert first["bound"] is None and first["reason"] == "no table for this operation between these systems"
        [there_is] = first["instead"]["operations"]
        return await ask("distance_bound", source_crs=31370, target_crs=3812, operation=there_is["operation"], point_a=A, point_b=B)
    assert talk(go)["bound"] == gb.distance_bound(31370, 3812, 15928, tuple(A), tuple(B)).bound


def test_conversation_that_ends_at_check():
    async def go(ask, hello, tools, said):
        first = await ask("distance_bound", source_crs=31370, target_crs=4326, operation="BD72 to WGS 84 (3)", point_a=A, point_b=B)
        assert first["bound"] is None and first["reason"] == "no table for this pair of systems"
        [tool] = [name for name in first["instead"] if name in {t.name for t in tools}]
        assert tool == "check_transformation" and "same source_crs and target_crs" in first["instead"][tool]
        return await ask(tool, source_crs=31370, target_crs=4326, points=[A, B])
    d = talk(go)
    assert [g["status"] for g in d["groups"]] == ["grid_to_related_system"] and d["groups"][0]["advice"] == "use_related_system"


def test_a_grid_file_counts_from_the_next_question_on(grid_dir, tmp_path):
    """A client asks, fetches the grid the answer names, and asks again: the server is still the same process, and PROJ in it
    remembers that the file was not there. So the server has it look anew before each question, for a file that has come and for one that
    has gone. The questions follow each other at once: with version 2 of the MCP package a new thread takes over after some ten seconds
    without one, and there PROJ looks anew by itself."""
    file, asked = "be_ign_bd72lb72_etrs89lb08.tif", dict(source_crs=31370, target_crs=3812, points=[[152287, 176569]], tolerance=0.05)
    if not (grid_dir / file).exists():
        pytest.skip(f"grid file not present: {file}")

    async def go(ask, hello, tools, said):
        status = lambda d: [g["status"] for g in d["groups"]]
        first = await ask("check_transformation", **asked)
        assert status(first) == ["grid_missing"] and [f["name"] for f in first["groups"][0]["alternative"]["grids"]] == [file]
        shutil.copyfile(grid_dir / file, tmp_path / file)
        second = await ask("check_transformation", **asked)
        assert status(second) == ["grid_used"] and "is stated at 0.01 m, which is within it" in second["groups"][0]["message"]
        if os.name != "nt":                                      # Windows does not take away a file that is open
            (tmp_path / file).unlink()
            assert await ask("check_transformation", **asked) == first
            shutil.copyfile(grid_dir / file, tmp_path / file)
            assert await ask("check_transformation", **asked) == second
    talk(go, folder=tmp_path)


def test_conversation_from_the_list_to_a_bound():
    async def go(ask, hello, tools, said):
        [source] = [s for s in (await ask("list_operations"))["pairs"] if s == "EPSG:31370"]
        [(target, [entry])] = (await ask("list_operations", source_crs=source))["operations"][source].items()
        d = await ask("distance_bound", source_crs=source, target_crs=target, operation=entry["operation"], point_a=A, point_b=B)
        return d, len("".join(said)), len(said)
    d, characters, calls = talk(go)
    assert d["bound"] == gb.distance_bound(31370, 3812, 15928, tuple(A), tuple(B)).bound and calls == 3 and characters <= 10000
    heaviest = max(listed(), key=lambda p: len(json.dumps(ms.list_operations(*p))))                       # and with the pair that has the most operations, however the answer is written
    assert sum(len(json.dumps(x, indent=2)) for x in (ms.list_operations(), ms.list_operations(*heaviest), d)) <= 10000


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
    assert names == {"list_operations", "distance_bound", "direction_bound", "area_bound", "check_transformation"}
    assert ok["bound"] == gb.distance_bound(31370, 3812, 15928, tuple(A), tuple(B)).bound
    assert none["bound"] is None and none["reason"]


def as_data(r):
    """A result of the library as a client should get it, put together here from the object's own fields."""
    return dict(bound=r.bound, unit=r.unit, reason=r.reason, kind=r.kind, rate_ppm=r.rate_ppm, length_m=r.length_m, area_m2=r.area_m2,
                edge_charge_m=r.jump_m, relative_to=None if r.relative_to is None else dict(grid=r.relative_to.name, sha256=r.relative_to.sha256),
                grid_choice=r.grid_choice, table_version=r.table_version, bound_is="relative to the grid as PROJ applies it, not to the ground")


def test_the_installed_command_as_a_client_uses_it(only_grids):
    """gridbound-mcp in a process of its own: the list of tools, each of the five called once, and one question that
    has no bound. Every answer is compared, entry by entry, with what the Python function returns. The server sees no grid
    file, so neither does this process."""
    pytest.importorskip("mcp")
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client
    command = the_command()

    london = ([530000.0, 180000.0], [530250.0, 180000.0])
    parcel = [[600000.0, 200000.0], [600100.0, 200000.0], [600100.0, 200100.0], [600000.0, 200100.0]]
    tacoma = ([538000.0, 5205000.0], [538200.0, 5205000.0])                    # as in examples/08: the default grid has no bound here, another has
    asked = {
        "distance_bound": dict(source_crs="31370", target_crs="3812", operation="BD72 to ETRS89 (2)", point_a=A, point_b=B),
        "direction_bound": dict(source_crs="EPSG:27700", target_crs="EPSG:32630", operation="1314", point_a=london[0], point_b=london[1]),
        "area_bound": dict(source_crs="21781", target_crs="25832", operation="1646", vertices=parcel),
        "list_operations": dict(source_crs="26713", target_crs="32613"),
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
    assert names == sorted(asked) and len(names) == 5
    assert len(text) < 4000 and json.loads(text) == got["check_transformation"]                     # what a client is sent, as text
    assert "must not be replaced by a guess" in hello.instructions
    want = {
        "distance_bound": as_data(gb.distance_bound(31370, 3812, "BD72 to ETRS89 (2)", tuple(A), tuple(B))),
        "direction_bound": as_data(gb.direction_bound(27700, 32630, 1314, *(tuple(p) for p in london))),
        "area_bound": as_data(gb.area_bound(21781, 25832, 1646, [tuple(v) for v in parcel])),
        "list_operations": {"operations": {"EPSG:26713": {"EPSG:32613": [dict(operation=o.operation, operation_code=o.operation_code, stated_accuracy_m=o.stated_accuracy_m, grid=o.grid.name,
                            grid_rank=o.grid_rank, validated_box=list(o.validated_box), median_rate_ppm=o.median_rate_ppm)
                            for o in sorted(listed()["EPSG:26713", "EPSG:32613"], key=lambda o: (o.operation_code, o.grid_rank))]}}},
        "check_transformation": json.loads(json.dumps(gb.check(31370, 4326, (152287.0, 176569.0)).as_dict(most_points=50, longest=300))),
    }
    for name in names:
        assert got[name] == want[name], name
    assert all(got[n]["bound"] > 0 for n in ("distance_bound", "direction_bound", "area_bound"))
    r = gb.distance_bound(26710, 32610, 1175, *(tuple(p) for p in tacoma))
    assert none == as_data(r) and none["bound"] is None and 'ask with grid="us_noaa_conus.tif"' in none["reason"]
