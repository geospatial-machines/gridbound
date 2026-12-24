"""The public functions, on the shipped Belgian table. No grid is needed."""
import numpy as np
import pytest

import gridbound
from gridbound import _query, distance_bound, distance_bounds

BE = (31370, 3812, "BD72 to ETRS89 (2)")
A, B = (105000.0, 195000.0), (105100.0, 195000.0)        # 100 m apart, near Ghent


def table():
    cands, _ = _query._candidates(*BE, "full")
    return _query._load(cands[0]["path"])


def xy(lon, lat):
    x, y = table().from_geo(np.array([lon]), np.array([lat]))
    return float(x[0]), float(y[0])


def test_the_example_of_the_readme():
    r = distance_bound(*BE, A, B)
    assert r.reason is None and r.kind == "interval-checked" and r.jump_m == 0.0
    assert 1e-5 < r.bound_m < 0.02 and r.length_m == pytest.approx(100.0)
    assert r.bound_m == pytest.approx(r.rate_ppm * 1e-6 * 100.0 + 1e-7, rel=0.05)     # one or two cells on the way
    assert r.relative_to.name == "be_ign_bd72lb72_etrs89lb08.tif" and len(r.relative_to.sha256) == 64
    assert r.table_version.startswith("BE-15928-")
    assert r.within(1.0) is True and r.within(1e-9) is False


def test_the_operation_by_name_or_code():
    ref = distance_bound(*BE, A, B).bound_m
    for op in (15928, "15928", "EPSG:15928", "epsg:15928", "bd72 to etrs89 (2)"):
        assert distance_bound(31370, 3812, op, A, B).bound_m == ref
    for src, tgt in (("EPSG:31370", "EPSG:3812"), ("epsg:31370", 3812)):
        assert distance_bound(src, tgt, BE[2], A, B).bound_m == ref
    from pyproj import CRS
    assert distance_bound(CRS.from_epsg(31370), CRS.from_epsg(3812), BE[2], A, B).bound_m == ref


@pytest.mark.parametrize("args, reason", [
    ((31370, 25831, "BD72 to ETRS89 (2)"), "no table for this pair of systems"),
    ((25831, 31370, "BD72 to ETRS89 (2)"), "no table for this pair of systems"),
    ((31468, 25832, "DHDN to ETRS89 (3)"), "no table for this pair of systems"),              # Germany: only Baden-Wuerttemberg and Saxony ship
    ((31370, 3812, "BD72 to ETRS89 (1)"), "no table for this operation between these systems"),
    ((31370, 3812, 8048), "no table for this operation between these systems"),
])
def test_no_table(args, reason):
    r = distance_bound(*args, A, B)
    assert r.bound_m is None and r.reason == reason and r.within(1.0) is None
    assert r.kind is None and r.relative_to is None and r.rate_ppm is None


def test_the_opposite_direction():
    """Belgium's grid file holds one grid, so there is a table from Lambert 2008 back to Lambert 72."""
    from pyproj import Transformer
    t = Transformer.from_crs(31370, 3812, always_xy=True)
    a2, b2 = t.transform(*A), t.transform(*B)
    for op in ("BD72 to ETRS89 (2)", "Inverse of BD72 to ETRS89 (2)", 15928):
        r = distance_bound(3812, 31370, op, a2, b2)
        assert r.reason is None and r.table_version.endswith("-inv") and r.kind == "empirically validated"
        assert 1e-5 < r.bound_m < 0.02
    fwd = distance_bound(*BE, A, B)
    assert distance_bound(3812, 31370, 15928, a2, b2).bound_m == pytest.approx(fwd.bound_m, rel=0.2)


def test_outside_the_validated_area_there_is_no_number():
    sea = xy(2.70, 51.45)                       # North Sea, inside the grid and the table
    r = distance_bound(*BE, A, sea)
    assert r.bound_m is None and r.reason == "a point lies outside the validated area"
    r = distance_bound(*BE, sea, (sea[0] + 10.0, sea[1]))
    assert r.bound_m is None and r.reason == "a point lies outside the validated area"
    r = distance_bound(*BE, A, (0.0, 0.0))
    assert r.bound_m is None and r.reason == "a point lies outside the table"
    r = distance_bound(*BE, A, (float("nan"), 195000.0))
    assert r.bound_m is None and r.reason == "a coordinate is not finite"


def test_another_edition_of_the_grid():
    r = distance_bound(*BE, A, B, grid_sha256="0" * 64)
    assert r.bound_m is None and r.reason == "the table was built for another edition of the grid than the one named"
    ok = distance_bound(*BE, A, B)
    assert distance_bound(*BE, A, B, grid_sha256=ok.relative_to.sha256).bound_m == ok.bound_m


def test_arrays_agree_with_single_calls():
    rng = np.random.default_rng(5)
    a = np.column_stack([rng.uniform(60000, 240000, 300), rng.uniform(150000, 230000, 300)])
    th = rng.uniform(0, 2 * np.pi, 300)
    s = 10 ** rng.uniform(1, 4.3, 300)
    b = a + np.column_stack([s * np.cos(th), s * np.sin(th)])
    b[7] = (0.0, 0.0)
    b[8] = (np.nan, 1.0)
    res = distance_bounds(*BE, a, b)
    assert res.bound_m.shape == (300,) and np.isfinite(res.bound_m).sum() > 200
    for i in range(0, 300, 7):
        one = distance_bound(*BE, tuple(a[i]), tuple(b[i]))
        if one.bound_m is None:
            assert np.isnan(res.bound_m[i]) and res.reason[i] == one.reason
        else:
            assert res.bound_m[i] == pytest.approx(one.bound_m, rel=1e-12) and res.reason[i] is None
            assert res.table_version[i] == one.table_version and res.relative_to[i] == one.relative_to
    assert res.reason[7] == "a point lies outside the table" and res.reason[8] == "a coordinate is not finite"
    w = res.within(0.01)
    assert np.isnan(w[7]) and set(np.unique(w[np.isfinite(w)])) <= {0.0, 1.0}
    back = distance_bounds(*BE, b, a)
    both = np.isfinite(res.bound_m) & np.isfinite(back.bound_m)
    assert np.allclose(res.bound_m[both], back.bound_m[both], rtol=1e-9)
    with pytest.raises(ValueError):
        distance_bounds(*BE, a, b[:10])
    with pytest.raises(ValueError):
        distance_bound(*BE, A, B, table="other")


def test_the_block_variant_is_never_tighter():
    rng = np.random.default_rng(6)
    a = np.column_stack([rng.uniform(60000, 240000, 500), rng.uniform(150000, 230000, 500)])
    b = a + rng.uniform(-3000, 3000, (500, 2))
    full = distance_bounds(*BE, a, b)
    block = distance_bounds(*BE, a, b, table="block")
    both = np.isfinite(full.bound_m) & np.isfinite(block.bound_m)
    assert both.sum() > 300 and (block.bound_m[both] >= full.bound_m[both] * (1 - 1e-12)).all()
    assert distance_bound(*BE, A, B, table="block").table_version.endswith("-block")


def test_public_names():
    assert set(gridbound.__all__) >= {"distance_bound", "distance_bounds", "available", "use_tables", "check", "CheckResult", "GridRead", "RelativeTo"}
    assert gridbound.__version__.startswith("0.4")
