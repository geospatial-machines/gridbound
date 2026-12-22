"""Direction and area bounds: the public functions, and the algebra behind the area bound."""
import math

import numpy as np
import pytest

import gridbound
from gridbound import _query, _table as T, area_bound, area_bounds, direction_bound, direction_bounds, distance_bound

BE = (31370, 3812, "BD72 to ETRS89 (2)")
A, B = (105000.0, 195000.0), (105100.0, 195000.0)
SQUARE = [(105000.0, 195000.0), (105100.0, 195000.0), (105100.0, 195100.0), (105000.0, 195100.0)]


def table():
    cands, _ = _query._candidates(*BE, "full")
    return _query._load(cands[0]["path"])


def test_direction_is_the_distance_bound_seen_from_afar():
    d = direction_bound(*BE, A, B)
    s = distance_bound(*BE, A, B)
    assert d.unit == "rad" and d.reason is None and d.bound_m is None and d.bound_m2 is None
    assert d.bound_rad == pytest.approx(math.asin(s.bound_m / 100.0), rel=1e-3)        # the coarse length is 100 m to 1e-4
    assert d.bound_arcsec == pytest.approx(d.bound_rad * 206264.80624709636, rel=1e-9)
    assert d.within(1e-3) is True and d.within(1e-9) is False
    assert d.kind == s.kind and d.table_version == s.table_version and d.relative_to == s.relative_to


def test_direction_of_very_close_points_can_be_anything():
    close = (A[0] + 1e-8, A[1])                       # nearer than the floating-point allowance of 1e-7 m
    d = direction_bound(*BE, A, close)
    assert d.bound_rad == pytest.approx(math.pi)
    d = direction_bound(*BE, A, A)
    assert d.bound is None and d.reason == "the two points coincide" and d.within(1.0) is None


def test_area_of_a_square():
    r = area_bound(*BE, SQUARE)
    assert r.unit == "m2" and r.reason is None and r.area_m2 == pytest.approx(10000.0)
    assert 0 < r.bound_m2 < 5.0 and r.bound_m is None
    # the same polygon from another start, or the other way round, has the same anchor and so the same bound
    assert area_bound(*BE, SQUARE[2:] + SQUARE[:2]).bound_m2 == pytest.approx(r.bound_m2, rel=1e-9)
    assert area_bound(*BE, SQUARE[::-1]).bound_m2 == pytest.approx(r.bound_m2, rel=1e-9)
    # a closed ring given with its first point repeated is the same polygon with a vertex of no weight
    assert area_bound(*BE, SQUARE + SQUARE[:1]).bound_m2 == pytest.approx(r.bound_m2, rel=0.35)
    assert r.within(5.0) is True


@pytest.mark.parametrize("vertices, reason", [
    ([A, B], "a polygon needs at least three vertices, each with two finite coordinates"),
    ([A, B, (float("nan"), 1.0)], "a coordinate is not finite"),
    ([A, B, (0.0, 0.0)], "a point lies outside the table"),
    ("nonsense", "a polygon needs at least three vertices, each with two finite coordinates"),
])
def test_area_without_a_bound(vertices, reason):
    r = area_bound(*BE, vertices)
    assert r.bound is None and r.bound_m2 is None and r.reason == reason and r.within(1.0) is None


def test_area_outside_the_validated_area():
    t = table()
    x, y = t.from_geo(np.array([2.70]), np.array([51.45]))           # North Sea
    r = area_bound(*BE, [A, B, (float(x[0]), float(y[0]))])
    assert r.bound is None and r.reason == "a point lies outside the validated area"
    assert area_bound(31468, 25832, "DHDN to ETRS89 (3)", SQUARE).reason == "no table for this pair of systems"


def test_many_at_once():
    rng = np.random.default_rng(11)
    a = np.column_stack([rng.uniform(60000, 240000, 200), rng.uniform(150000, 230000, 200)])
    b = a + rng.uniform(-2000, 2000, (200, 2))
    d = direction_bounds(*BE, a, b)
    assert len(d) == 200 and d.unit == "rad" and np.isfinite(d.bound).sum() > 120
    for i in range(0, 200, 13):
        one = direction_bound(*BE, tuple(a[i]), tuple(b[i]))
        assert (one.bound is None and np.isnan(d.bound[i])) or one.bound == pytest.approx(d.bound[i], rel=1e-12)
        assert d[i] == one
    polys = [np.array(SQUARE) + rng.uniform(-30000, 30000, 2) for _ in range(40)] + [np.array([A, B])]
    ar = area_bounds(*BE, polys)
    assert ar.unit == "m2" and np.isnan(ar.bound[-1]) and ar.reason[-1].startswith("a polygon needs")
    assert np.isfinite(ar.bound[:-1]).sum() > 20
    blk = area_bounds(*BE, polys, table="block")
    both = np.isfinite(ar.bound) & np.isfinite(blk.bound)
    assert (blk.bound[both] >= ar.bound[both] * (1 - 1e-12)).all()


def test_the_area_identity_behind_the_bound():
    """For any polygon and any moves e_i: area(c) - area(c - e) = 1/2 sum e_i x (c_(i+1) - c_(i-1)) - 1/2 sum e_i x e_(i+1)."""
    rng = np.random.default_rng(12)
    cross = lambda u, v: u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]
    area = lambda p: 0.5 * np.sum(cross(p, np.roll(p, -1, axis=0)))
    for n in (3, 4, 7, 12):
        c = rng.normal(0, 1000, (n, 2))
        e = rng.normal(0, 0.5, (n, 2))
        e -= e[2]                                                    # relative to an anchor vertex
        lhs = area(c) - area(c - e)
        rhs = 0.5 * np.sum(cross(e, np.roll(c, -1, axis=0) - np.roll(c, 1, axis=0))) - 0.5 * np.sum(cross(e, np.roll(e, -1, axis=0)))
        assert lhs == pytest.approx(rhs, rel=1e-9, abs=1e-9)
        b = np.hypot(*e.T)
        chord = np.hypot(*(np.roll(c, -1, axis=0) - np.roll(c, 1, axis=0)).T)
        assert abs(lhs) <= 0.5 * np.sum(b * chord) + 0.5 * np.sum(b * np.roll(b, -1)) + 1e-9


def test_public_names_of_0_2():
    assert {"direction_bound", "direction_bounds", "area_bound", "area_bounds"} <= set(gridbound.__all__)


def test_a_plain_shoelace_sum_can_be_off_by_more_than_the_bound():
    """The area bound is about exact areas. A plain shoelace sum on projected coordinates has a rounding
    error of its own: the products are near 2e12 m2 in UTM, and doubles resolve them to about 2e-4 m2. For a
    figure of a square metre that is more than the bound. With a local origin subtracted first, it is not.
    Shown here on the coordinates of the source system, which are of the same size as those of the target."""
    from fractions import Fraction
    import gridbound

    def plain(v):
        x, y = v[:, 0], v[:, 1]
        return 0.5 * abs(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))

    def exact(v):
        x, y = [Fraction(float(q)) for q in v[:, 0]], [Fraction(float(q)) for q in v[:, 1]]
        n = len(x)
        return abs(sum(x[i] * y[(i + 1) % n] - x[(i + 1) % n] * y[i] for i in range(n))) / 2

    U = 2.0 ** -53                                           # the rounding of one double-precision operation
    rng = np.random.default_rng(7)
    centre = np.array([450308.0, 4649737.0])                 # Iowa, NAD27 / UTM zone 15N
    above = 0
    for _ in range(200):
        th = rng.uniform(0.0, 2.0 * np.pi)
        turn = np.array([[np.cos(th), np.sin(th)], [-np.sin(th), np.cos(th)]])
        sq = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]) @ turn + centre + rng.uniform(-2000.0, 2000.0, 2)
        r = gridbound.area_bound(26715, 32615, 1175, sq, grid="us_noaa_conus.tif")
        assert r.bound_m2 is not None and r.bound_m2 < 1.5e-4 and abs(r.area_m2 - 1.0) < 1e-9
        truth = exact(sq)
        err_plain = float(abs(Fraction(float(plain(sq))) - truth))
        err_local = float(abs(Fraction(float(plain(sq - sq[0]))) - truth))
        d = float(np.abs(sq - sq[0]).max())
        assert err_plain < 1e-3 and err_local <= 4 * (4 + 3) * U * d * d * 1.01 and err_local < 1e-6 * r.bound_m2
        above += err_plain > r.bound_m2
    assert above >= 50                                       # in a quarter of the figures at least, the rounding alone is above the bound


    # A long narrow polygon: five square metres, a kilometre and a half long. From a local origin the rounding
    # error of the sum is no longer below 1e-12 m2, as an earlier text claimed: it goes with the square of the
    # extent, n (n + 3) u d2 for n vertices and a largest coordinate difference d, and stays far below the bound.
    tri = np.array([[0.0, 0.0], [1000.1, 1000.2], [1000.3, 1000.41]]) + centre
    r = gridbound.area_bound(26715, 32615, 1175, tri, grid="us_noaa_conus.tif")
    truth = exact(tri)
    err_local = float(abs(Fraction(float(plain(tri - tri[0]))) - truth))
    d = float(np.abs(tri - tri[0]).max())
    assert 4.9 < float(truth) < 5.1 and r.bound_m2 is not None
    assert 1e-12 < err_local <= 3 * (3 + 3) * U * d * d * 1.01 < 3e-9
    assert err_local < 1e-6 * r.bound_m2 and abs(r.area_m2 - float(truth)) <= 3 * (3 + 3) * U * d * d * 1.01
