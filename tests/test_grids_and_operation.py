"""Which grid a question is answered against, and whether PROJ's coarse operation is still the table's.

The first part needs no grid file. The last test asks PROJ itself which grid it uses, and needs the grids."""
import warnings

import numpy as np
import pytest

import gridbound
from gridbound import _query, available, distance_bound, distance_bounds, grid_order

from conftest import have_grid

BE = (31370, 3812, "BD72 to ETRS89 (2)")
A, B = (105000.0, 195000.0), (105100.0, 195000.0)
NAD27_Z10 = (26710, 32610, 1175)                 # NAD27 / UTM 10N to WGS 84 / UTM 10N by "NAD27 to WGS 84 (6)"
CANADA, USA = "ca_nrc_ntv2_0.tif", "us_noaa_conus.tif"


def utm10(lon, lat):
    from pyproj import Transformer
    x, y = Transformer.from_crs(4267, 26710, always_xy=True).transform(lon, lat)
    return (x, y), (x + 100.0, y)                 # for arrays: two tuples of arrays


NORTH = utm10(-122.5, 49.02)                     # British Columbia: the Canadian table has it, the US table does not
SOUTH = utm10(-122.5, 47.0)                      # Washington state: the other way round; Canada's grid is still PROJ's first here
CALIFORNIA = utm10(-121.0, 38.5)                 # south of the area of use of the Canadian transformation (40 N)


# ------------------------------------------------------------------------------------------ the grid
def test_one_grid_and_the_result_says_so():
    r = distance_bound(*BE, A, B)
    assert r.grid_choice == "the only grid with a table for this operation"
    assert [g.name for g in grid_order(*BE)] == ["be_ign_bd72lb72_etrs89lb08.tif"]


def test_the_default_grid_is_the_one_proj_takes_first_and_the_result_says_why():
    order = grid_order(*NAD27_Z10)
    assert [g.name for g in order] == [CANADA, USA]          # EPSG states 2 m for the Canadian grid, 5 m for the US one
    r = distance_bound(*NAD27_Z10, *NORTH)
    assert r.bound_m is not None and r.relative_to.name == CANADA
    assert r.grid_choice.startswith("the default: the first grid, in PROJ's ranking, among the 2 that have a table") and "2 m" in r.grid_choice
    assert USA in r.grid_choice and "PROJ itself may take another operation" in r.grid_choice
    r = distance_bound(*NAD27_Z10, *SOUTH)                   # the default grid's table has no bound here: none, and no fall-back
    assert r.bound_m is None and r.relative_to is None and r.grid_choice is None
    assert r.reason == (f"the default grid here, {CANADA}, has no bound (a point lies outside the validated area); "
                        f'{USA} has one: ask with grid="{USA}"')
    assert distance_bound(*NAD27_Z10, *SOUTH, grid=USA).bound_m is not None          # asked as the reason says
    r = distance_bound(*NAD27_Z10, *CALIFORNIA)              # outside the Canadian transformation's area: the US grid is the default
    assert r.bound_m is not None and r.relative_to.name == USA
    assert r.grid_choice.startswith("the default here: the first grid, in PROJ's ranking, among the 2 that have a table")
    assert f"the area of use of {CANADA} does not hold them" in r.grid_choice
    rs = distance_bounds(*NAD27_Z10, [NORTH[0], CALIFORNIA[0]], [CALIFORNIA[0], NORTH[0]])     # ends with different default grids
    assert np.isnan(rs.bound).all() and all(x == "the points have different default grids" for x in rs.reason)


def test_no_grid_answers_in_place_of_the_default_one():
    """Over a spread of points: a result without a named grid is against the default grid of its points or
    there is none. Where another grid has a bound, the reason names it and asking with it gives that bound."""
    rng = np.random.default_rng(5)
    lats = np.concatenate([rng.uniform(37.0, 50.5, 300), rng.uniform(49.01, 49.07, 60)])     # this US operation reaches 49.08 N
    a = np.column_stack(utm10(rng.uniform(-124.0, -120.5, 360), lats)[0])
    b = a + np.array([80.0, 0.0])
    default = distance_bounds(*NAD27_Z10, a, b)
    by = {g: distance_bounds(*NAD27_Z10, a, b, grid=g) for g in (CANADA, USA)}
    box = {CANADA: 40.0}                                     # the southern limit of the Canadian transformation's area
    from pyproj import Transformer
    lat = Transformer.from_crs(26710, 4267, always_xy=True).transform(a[:, 0], a[:, 1])[1]
    seen = set()
    for i in range(len(a)):
        first = CANADA if lat[i] >= box[CANADA] + 0.01 else USA if lat[i] <= box[CANADA] - 0.01 else None
        if first is None:
            continue
        other = USA if first == CANADA else CANADA
        if np.isfinite(by[first].bound[i]):
            assert default.bound[i] == by[first].bound[i] and default[i].relative_to.name == first
            seen.add(("default", first))
        else:
            assert np.isnan(default.bound[i])
            if np.isfinite(by[other].bound[i]):
                assert f'{other} has one: ask with grid="{other}"' in default.reason[i], default.reason[i]
                seen.add(("named", other))
    assert seen >= {("default", CANADA), ("default", USA), ("named", USA)}


def test_the_caller_names_the_grid():
    first = distance_bound(*NAD27_Z10, *SOUTH, grid=USA)
    sha = first.relative_to.sha256
    for name in (USA, USA.upper(), sha, sha.upper()):
        r = distance_bound(*NAD27_Z10, *SOUTH, grid=name)
        assert r.bound_m == first.bound_m is not None and r.relative_to.name == USA and r.grid_choice == "the grid named in the question"
    r = distance_bound(*NAD27_Z10, *SOUTH, grid=CANADA)      # named, so the other grid is not tried
    assert r.bound is None and r.reason == "a point lies outside the validated area" and r.relative_to is None and r.grid_choice is None
    r = distance_bound(*NAD27_Z10, *SOUTH, grid="no_such_grid.tif")
    assert r.bound is None and r.reason == "no table for this operation against the grid named"
    rs = distance_bounds(*NAD27_Z10, [NORTH[0], SOUTH[0]], [NORTH[1], SOUTH[1]], grid=CANADA)
    assert np.isfinite(rs.bound[0]) and np.isnan(rs.bound[1]) and rs[0].relative_to.name == CANADA


def test_available_gives_the_rank_of_each_grid():
    ops = [o for o in available() if (o.source_crs, o.target_crs, o.operation_code) == ("EPSG:26710", "EPSG:32610", "EPSG:1175")]
    assert {o.grid.name: (o.grid_rank, o.grids_for_operation) for o in ops} == {CANADA: (1, 2), USA: (2, 2)}
    assert all(o.grid_rank == 1 for o in available() if o.grids_for_operation == 1)


def test_two_grids_over_the_same_ground():
    """NAD27 in Saskatchewan has a table against the provincial grid and one against the national grid. The
    provincial one is the default (EPSG: 1.5 m against 2 m); the national one answers only when it is named.
    The operation has a third table, against the grid of the USA, which comes last."""
    both = {}
    for o in available():
        if o.grid.name in ("ca_nrc_SK27-98.tif", CANADA) and o.source_crs == "EPSG:26713":
            both.setdefault(o.operation_code, {})[o.grid.name] = o
    shared = [(code, d) for code, d in sorted(both.items()) if len(d) == 2]
    assert shared, "no operation with a table on both grids in zone 13"
    code, d = shared[0]
    sk = d["ca_nrc_SK27-98.tif"]
    assert (sk.grid_rank, d[CANADA].grid_rank) == (1, 2)
    cands, _ = _query._candidates(sk.source_crs, sk.target_crs, code, "full")
    t = _query._load([e for e in cands if e["header"]["reference"]["grid"]["name"] == sk.grid.name][0]["path"])
    w, s, e, n = sk.validated_box
    rng = np.random.default_rng(3)
    x, y = t.from_geo(rng.uniform(w, e, 400), rng.uniform(s, n, 400))
    a, b = np.column_stack([x, y]), np.column_stack([x + 50.0, y])
    default = distance_bounds(sk.source_crs, sk.target_crs, code, a, b)
    national = distance_bounds(sk.source_crs, sk.target_crs, code, a, b, grid=CANADA)
    province = distance_bounds(sk.source_crs, sk.target_crs, code, a, b, grid=sk.grid.name)
    got = np.isfinite(province.bound)                                  # where the provincial table answers, it is the default
    assert got.sum() > 100 and all(default[i].relative_to.name == sk.grid.name for i in np.nonzero(got)[0])
    assert np.array_equal(default.bound[got], province.bound[got])
    assert all(default[i].grid_choice.startswith("the default: the first grid, in PROJ's ranking, among the 3 that have a table") for i in np.nonzero(got)[0][:20])
    two = got & np.isfinite(national.bound)
    assert two.sum() > 100 and all(national[i].relative_to.name == CANADA for i in np.nonzero(two)[0])
    assert np.any(default.bound[two] != national.bound[two])          # two grids, two bounds: the grid named matters
    assert np.array_equal(np.isfinite(default.bound), got)             # no other grid answers in place of the provincial one
    other = ~got & np.isfinite(national.bound)                         # where the national table has a bound, the reason names it
    for i in np.nonzero(other)[0][:20]:
        assert f'{CANADA} has one: ask with grid="{CANADA}"' in default.reason[i], default.reason[i]


# ------------------------------------------------------------------------------------- the operation
def test_two_texts_of_one_pipeline_compare_equal():
    c = _query._canonical
    a = "proj=pipeline step inv proj=utm zone=10 ellps=clrk66 step proj=helmert x=-8 y=159 z=175 step proj=utm zone=10 ellps=WGS84"
    assert c(a) == c("+proj=pipeline  +step +inv +proj=utm +zone=10.0 +ellps=clrk66 +step +proj=helmert +x=-8 +y=159.0 +z=175 +step +proj=utm +zone=10 +ellps=WGS84")
    assert c(a) != c(a.replace("y=159", "y=159.0001"))                 # another parameter
    assert c(a) != c(a.replace("ellps=clrk66", "ellps=clrk80"))        # another ellipsoid
    assert c(a) != c(a.replace("step inv proj=utm", "step proj=utm"))  # a step turned round
    assert c(a) != c(a + " step proj=axisswap order=2,1")              # a step more
    assert c(a) != c(a.replace(" z=175", ""))                          # a parameter less


def _entry(args=BE):
    cands, _ = _query._candidates(*args, "full")
    return cands[0]


def test_no_bound_if_proj_defines_the_operation_differently(monkeypatch):
    e = _entry()
    h = e["header"]
    key = (h["source_crs"], h["target_crs"])
    assert _query._operation_state(e) is None and distance_bound(*BE, A, B).bound is not None
    real = list(_query._op_lists[key])
    assert "x=-106.8686" in h["operation"]["pipeline"]
    monkeypatch.setattr(_query, "_op_state", {})
    monkeypatch.setitem(_query._op_lists, key, [(c, g, d.replace("x=-106.8686", "x=-106.8687")) for c, g, d in real])
    r = distance_bound(*BE, A, B)
    assert r.bound is None and r.reason == _query.REASONS["operation_differs"] and r.kind is None and r.relative_to is None
    assert gridbound.area_bound(*BE, [A, B, (105100.0, 195100.0)]).reason == _query.REASONS["operation_differs"]
    assert not [o for o in available() if o.operation_code == "EPSG:15928" and o.source_crs == "EPSG:31370"][0].same_operation_in_proj
    _query._op_state.clear()
    monkeypatch.setitem(_query._op_lists, key, [x for x in real if x[0] != h["operation"]["code"]])
    r = distance_bound(*BE, A, B)
    assert r.bound is None and r.reason == _query.REASONS["operation_missing"]
    _query._op_state.clear()
    monkeypatch.setitem(_query._op_lists, key, real)
    assert distance_bound(*BE, A, B).bound is not None


def test_a_table_left_aside_does_not_hide_behind_another_reason(monkeypatch):
    """Where the table of the default grid is left aside, the reason is the operation, not 'outside the table'.
    A table of another grid is not touched by it."""
    e = [x for x in _query._candidates(*NAD27_Z10, "full")[0] if x["header"]["reference"]["grid"]["name"] == USA][0]
    assert distance_bound(*NAD27_Z10, *CALIFORNIA).bound is not None
    monkeypatch.setattr(_query, "_op_state", {e["path"]: "operation_differs"})
    assert distance_bound(*NAD27_Z10, *NORTH).relative_to.name == CANADA
    r = distance_bound(*NAD27_Z10, *CALIFORNIA)
    assert r.bound is None and r.reason == _query.REASONS["operation_differs"]


def test_with_the_proj_of_the_build_every_operation_is_the_same_and_otherwise_there_is_no_bound():
    import pyproj
    ops = available()
    heads = {e["path"].name: e["header"] for e in _query._get_index()}
    for o in ops:
        if not o.same_operation_in_proj:                     # no number then, whatever the points
            w, s, e, n = o.validated_box
            r = distance_bound(o.source_crs, o.target_crs, o.operation_code, (0.0, 0.0), (10.0, 0.0), grid=o.grid.name)
            assert r.bound is None and r.reason in (_query.REASONS[k] for k in ("operation_differs", "operation_missing", "system_unknown", "operation_unchecked"))
    built = {(heads[t]["built_with"]["proj"], heads[t]["built_with"]["epsg"]) for o in ops for t in o.tables}
    here = (pyproj.proj_version_str, pyproj.database.get_database_metadata("EPSG.VERSION"))
    if built == {here}:
        assert all(o.same_operation_in_proj for o in ops)


# ------------------------------------------------------------------------------- what PROJ itself does
@pytest.mark.parametrize("src, tgt", [(26710, 32610), (26713, 32613), (26718, 32618), (26912, 32612)])
def test_proj_itself_uses_the_default_grid(src, tgt, grid_dir):
    """Where two grid files serve one pair of systems and both answer at a point, PROJ's own choice is the
    transformation with the smaller stated accuracy, and of equal ones the smaller area: the order of grid_order."""
    from pyproj import CRS, Transformer
    from pyproj.transformer import TransformerGroup
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tg = TransformerGroup(src, tgt, always_xy=True)
        auto = Transformer.from_crs(src, tgt, always_xy=True)
    by_grid = {}
    for t in tg.transformers:
        g = [x.short_name for o in (t.operations or [t]) for x in getattr(o, "grids", [])]
        if len(g) == 1 and have_grid(g[0]):
            by_grid.setdefault(g[0], t)
    ours = {}
    for o in available():
        if (o.source_crs, o.target_crs) == (f"EPSG:{src}", f"EPSG:{tgt}"):
            ours.setdefault(o.operation_code, []).append((o.grid_rank, o.grid.name))
    orders = sorted({tuple(g for _, g in sorted(v)) for v in ours.values() if len(v) > 1}, key=len)
    order = list(orders[-1])                                 # the operation with tables against the most grids
    for shorter in orders:                                   # every coarse operation of the pair keeps that order
        assert list(shorter) == [g for g in order if g in shorter], orders
    assert all(g in by_grid for g in order)
    area = lambda t: (t.area_of_use.east - t.area_of_use.west) * (t.area_of_use.north - t.area_of_use.south)
    assert order == sorted(order, key=lambda g: (by_grid[g].accuracy, area(by_grid[g])))
    boxes = [by_grid[g].area_of_use.bounds for g in order]
    w, s, e, n = max(b[0] for b in boxes), max(b[1] for b in boxes), min(b[2] for b in boxes), min(b[3] for b in boxes)
    rng = np.random.default_rng(11)
    x, y = Transformer.from_crs(CRS(src).geodetic_crs, src, always_xy=True).transform(rng.uniform(w, e, 600), rng.uniform(s, n, 600))
    out = {g: np.column_stack(by_grid[g].transform(x, y, errcheck=False)) for g in order}
    got = np.column_stack(auto.transform(x, y, errcheck=False))
    first, second = out[order[0]], out[order[1]]
    differ = np.isfinite(first).all(1) & np.isfinite(second).all(1) & (np.hypot(*(first - second).T) > 1e-4)
    assert differ.sum() > 100
    assert np.all(np.hypot(*(got - first).T)[differ] < 1e-6)
    # and over the whole area of the first grid's transformation, not only where two grids answer: wherever
    # that grid gives a value, it is what PROJ itself gives. (For a later grid of the order this does not
    # hold everywhere: PROJ can rank a transformation without a table above it. docs/TABLES.md has the case.)
    w, s, e, n = boxes[0]
    zone = CRS(src).area_of_use
    lon, lat = rng.uniform(max(w, zone.west), min(e, zone.east), 2000), rng.uniform(s, n, 2000)
    x, y = Transformer.from_crs(CRS(src).geodetic_crs, src, always_xy=True).transform(lon, lat)
    first = np.column_stack(by_grid[order[0]].transform(x, y, errcheck=False))
    got = np.column_stack(auto.transform(x, y, errcheck=False))
    answers = np.isfinite(first).all(1)
    assert answers.sum() > 300 and np.all(np.hypot(*(got - first).T)[answers] < 1e-6)
