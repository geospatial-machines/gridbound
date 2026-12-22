"""The table file and the bound computed from it, on small made-up tables."""
import numpy as np
import pytest

from gridbound import _table as T

TO_GEO = "+proj=pipeline +step +inv +proj=utm +zone=31 +ellps=GRS80 +step +proj=unitconvert +xy_in=rad +xy_out=deg"


INF4 = [np.full(n, np.inf, dtype=np.float32) for n in (0, 0, 0, 0)]


def grid_header(name, west, south, nx, ny, parent=-1, children=(), block=None, d=0.01):
    h = dict(file_index=0, name=name, parent=parent, children=list(children), west=west, south=south, dlon=d, dlat=d,
             cells_x=nx, cells_y=ny, window=[0, 0, nx, ny])
    if block:
        h["block"] = list(block)
    return h


def sides(nx, ny, south=np.inf, north=np.inf, west=np.inf, east=np.inf):
    """The charge along the four sides of a grid: infinite where no grid lies beyond."""
    return [np.full(nx, south, dtype=np.float32), np.full(nx, north, dtype=np.float32),
            np.full(ny, west, dtype=np.float32), np.full(ny, east, dtype=np.float32)]


def write(tmp_path, grids, parts, top=(0,), name="t.gbt", variant="full", **extra):
    header = dict(key="T", variant=variant, table_version="T-2", kind=T.KIND, to_geo=TO_GEO, grids=grids, top=list(top),
                  eps_fp_m=T.EPS_FP_M, segment=dict(cell_m=690.0), **extra)
    T.write_table(tmp_path / name, header, parts)
    return T.Table(tmp_path / name)


def make(tmp_path, rate_ppm, valid=None, block=None, name="t.gbt"):
    """A table on one grid, with nothing beyond its four sides."""
    ny, nx = rate_ppm.shape if block is None else valid.shape
    valid = np.ones((ny, nx), bool) if valid is None else valid
    return write(tmp_path, [grid_header("only", 2.0, 50.0, nx, ny, block=block)],
                 [dict(codes=T.quantise(rate_ppm), valid=valid, jumps=sides(nx, ny))], name=name, variant="block" if block else "full")


def xy(table, lon, lat):
    x, y = table.from_geo(np.atleast_1d(float(lon)), np.atleast_1d(float(lat)))
    return x[0], y[0]


def test_codes_round_up_and_have_a_ceiling():
    r = 10 ** np.random.default_rng(1).uniform(-4, 3.4, 5000)
    back = T.decode(T.quantise(r))
    assert (back >= r * (1 - 1e-12)).all()
    assert (back <= np.maximum(r, T.Q_MIN_PPM) * T.Q_STEP * (1 + 1e-9)).all()
    assert np.isinf(T.decode(T.quantise(np.array([3000.0, np.nan, np.inf])))).all()
    assert T.decode(T.quantise(np.array([0.0])))[0] == T.Q_MIN_PPM


def test_round_trip(tmp_path):
    rng = np.random.default_rng(2)
    rate = 10 ** rng.uniform(-2, 2, (30, 40))
    valid = rng.random((30, 40)) > 0.3
    t = make(tmp_path, rate, valid)
    g = t.grids[0]
    assert g.rate.shape == (30, 40) and (g.valid == valid).all()
    assert (g.rate >= rate).all() and (g.rate <= rate * 1.0601).all()
    assert T.read_header(tmp_path / "t.gbt")["payload_sha256"] == t.header["payload_sha256"]


def test_a_damaged_file_is_refused(tmp_path):
    make(tmp_path, np.full((5, 5), 10.0))
    p = tmp_path / "t.gbt"
    b = bytearray(p.read_bytes())
    b[-3] ^= 0xFF
    p.write_bytes(bytes(b))
    with pytest.raises(Exception):
        T.Table(p)


def test_uniform_rate_gives_rate_times_length(tmp_path):
    t = make(tmp_path, np.full((100, 100), 10.0))
    r = float(t.grids[0].rate[0, 0])                         # 10 ppm rounded up
    xa, ya = xy(t, 2.30, 50.40)
    for length in (10.0, 1000.0, 20000.0):
        bound, status, rmax, ln = t.bound(xa, ya, xa + length, ya)
        assert status[0] == T.OK and ln[0] == pytest.approx(length)
        assert bound[0] == pytest.approx(r * 1e-6 * length + T.EPS_FP_M, rel=1e-12)
        assert rmax[0] == pytest.approx(r)


def test_a_steep_cell_on_the_way_counts(tmp_path):
    rate = np.full((100, 100), 1.0)
    rate[40, 35] = 500.0
    t = make(tmp_path, rate)
    xa, ya = xy(t, 2.30, 50.405)                             # row 40, column 30
    xb, yb = xy(t, 2.40, 50.405)                             # row 40, column 40: passes through column 35
    bound, status, rmax, ln = t.bound(xa, ya, xb, yb)
    assert status[0] == T.OK and rmax[0] >= 500.0
    assert bound[0] > 500e-6 * 600.0                         # the steep cell is about 700 m wide
    back = t.bound(xb, yb, xa, ya)[0]
    assert back[0] == pytest.approx(bound[0], rel=1e-9)      # the same both ways


def test_reasons(tmp_path):
    rate = np.full((100, 100), 5.0)
    rate[50, 50] = np.inf
    valid = np.ones((100, 100), bool)
    valid[:, :10] = False
    t = make(tmp_path, rate, valid)
    ok = xy(t, 2.30, 50.30)
    assert t.bound(*ok, ok[0] + 100, ok[1])[1][0] == T.OK
    sea = xy(t, 2.05, 50.30)
    assert t.bound(*ok, *sea)[1][0] == T.OUTSIDE_VALIDATED
    assert t.bound(*sea, *ok)[1][0] == T.OUTSIDE_VALIDATED
    far = xy(t, 5.0, 50.30)
    assert t.bound(*ok, *far)[1][0] == T.OUTSIDE_TABLE
    assert t.bound(ok[0], np.nan, ok[0], ok[1])[1][0] == T.NOT_FINITE
    a, b = xy(t, 2.495, 50.505), xy(t, 2.515, 50.505)        # across the cell without a rate
    bound, status, _, _ = t.bound(*a, *b)
    assert status[0] == T.CELL_WITHOUT_RATE and np.isnan(bound[0])


def test_block_variant_spreads_the_block_rate(tmp_path):
    blocks = np.array([[1.0, 100.0], [10.0, 1.0]])
    t = make(tmp_path, blocks, valid=np.ones((7, 9), bool), block=(5, 4))     # blocks of 5 columns by 4 rows
    r = t.grids[0].rate
    assert r.shape == (7, 9)
    assert r[0, 0] == r[3, 4] and r[0, 5] >= 100.0 and r[4, 0] >= 10.0 and r[6, 8] < 1.1


def test_an_old_table_is_refused(tmp_path):
    import json, struct, zlib
    p = tmp_path / "old.gbt"
    hj = json.dumps(dict(format=1)).encode()
    p.write_bytes(T.MAGIC + struct.pack("<I", len(hj)) + hj + zlib.compress(b""))
    with pytest.raises(ValueError, match="format"):
        T.Table(p)


def test_a_kind_this_version_does_not_know_is_refused(tmp_path, monkeypatch):
    """`kind` has two values. A table with another one is refused by name, by a query and by available(): the
    value is not read as one of the two, and in particular the value of 0.2.0rc1 is not read as the new one."""
    import json
    import gridbound
    from pathlib import Path
    from gridbound import _query
    old = "proven"                                           # what 0.2.0rc1 wrote where 0.2.0rc2 writes "interval-checked"
    blob = (Path(gridbound.__file__).parent / "tables" / "BE-15928-eb5cb182-2.gbt").read_bytes()
    n = int.from_bytes(blob[4:8], "little")
    header = json.loads(blob[8:8 + n])
    assert header["kind"] == T.KIND_INTERVAL
    for value in (old, "certified", None):
        text = json.dumps(dict(header, kind=value)).encode()
        p = tmp_path / "BE-15928-eb5cb182-2.gbt"
        p.write_bytes(blob[:4] + len(text).to_bytes(4, "little") + text + blob[8 + n:])
        with pytest.raises(ValueError, match=f"kind {value!r}"):
            T.Table(p)
        with monkeypatch.context() as m:                     # the library with that one table and no other
            m.setattr(_query, "_dirs", lambda: [tmp_path])
            m.setattr(_query, "_index", None)
            m.setattr(_query, "_loaded", {})
            with pytest.raises(ValueError, match=f"kind {value!r}"):
                gridbound.distance_bound(31370, 3812, 15928, (105000.0, 195000.0), (105100.0, 195000.0))
            with pytest.raises(ValueError, match=f"kind {value!r}"):
                gridbound.available()
    assert gridbound.distance_bound(31370, 3812, 15928, (105000.0, 195000.0), (105100.0, 195000.0)).kind == T.KIND_INTERVAL


# ---- a file with two grids side by side: west (2.0 to 2.5) and east (2.5 to 3.0), PROJ takes the west one first
def two_grids(tmp_path, charge=0.01, rate_w=10.0, rate_e=20.0):
    nx, ny = 50, 100
    gw, ge = grid_header("west", 2.0, 50.0, nx, ny), grid_header("east", 2.5, 50.0, nx, ny)
    ge["file_index"] = 1
    pw = dict(codes=T.quantise(np.full((ny, nx), rate_w)), valid=np.ones((ny, nx), bool), jumps=sides(nx, ny, east=charge))
    pe = dict(codes=T.quantise(np.full((ny, nx), rate_e)), valid=np.ones((ny, nx), bool), jumps=sides(nx, ny, west=charge))
    return write(tmp_path, [gw, ge], [pw, pe], top=(0, 1))


def test_no_charge_away_from_an_edge_between_grids(tmp_path):
    t = two_grids(tmp_path)
    a, b = xy(t, 2.20, 50.50), xy(t, 2.30, 50.52)
    bound, status, rmax, ln, jump = t.bound_parts(*a, *b)
    assert status[0] == T.OK and jump[0] == 0.0
    assert bound[0] == pytest.approx(float(t.grids[0].rate[0, 0]) * 1e-6 * ln[0] + T.EPS_FP_M, rel=1e-9)
    t.bound(*a, *b)
    assert t.last_jump[0] == 0.0


def test_a_path_across_an_edge_carries_the_charge_of_both_grids(tmp_path):
    t = two_grids(tmp_path, charge=0.01)
    a, b = xy(t, 2.48, 50.50), xy(t, 2.53, 50.50)            # straight across the shared side, far from corners
    bound, status, rmax, ln, jump = t.bound_parts(*a, *b)
    assert status[0] == T.OK
    c = float(np.float32(0.01))
    # the piece that crosses clearly goes from inside to outside of each grid, through one side: once each
    assert jump[0] == pytest.approx(2 * c, rel=1e-6)
    assert rmax[0] >= 20.0                                   # the larger rate of the two grids counts near the edge
    assert bound[0] >= 2 * c + 10e-6 * ln[0]
    # a pair whose middle falls on the side: two pieces end in the band, neither clearly crosses, each is charged twice per grid
    jump2 = t.bound_parts(*xy(t, 2.48, 50.50), *xy(t, 2.52, 50.50))[4]
    assert jump2[0] == pytest.approx(8 * c, rel=1e-6)


def test_a_path_along_an_edge_is_charged_twice_per_piece(tmp_path):
    t = two_grids(tmp_path, charge=0.01)
    a, b = xy(t, 2.5000001, 50.50), xy(t, 2.5000001, 50.51)  # runs up the shared side, inside the tolerance band
    bound, status, rmax, ln, jump = t.bound_parts(*a, *b)
    pieces = int(2 ** np.ceil(np.log2(np.ceil(ln[0] / (t.cell_m / T.PIECES_PER_CELL)))))
    assert status[0] == T.OK
    assert jump[0] == pytest.approx(pieces * 2 * 2 * float(np.float32(0.01)), rel=1e-6)     # two grids, twice each, per piece


def test_no_bound_near_a_side_with_nothing_beyond(tmp_path):
    t = two_grids(tmp_path)
    inside = xy(t, 2.20, 50.50)
    for lon, lat in ((2.0000001, 50.50), (2.20, 50.0000001), (2.9999999, 50.50), (2.20, 50.9999999)):
        bound, status, _, _ = t.bound(*inside, *xy(t, lon, lat))
        assert status[0] != T.OK and np.isnan(bound[0])
    # a point in PROJ's sliver beyond the outer edge gets no bound either
    bound, status, _, _ = t.bound(*inside, *xy(t, 2.0 - 1e-7, 50.50))
    assert status[0] != T.OK


def test_a_corner_is_charged_for_both_sides(tmp_path):
    nx, ny = 50, 50
    g = grid_header("only", 2.0, 50.0, nx, ny)
    p = dict(codes=T.quantise(np.full((ny, nx), 10.0)), valid=np.ones((ny, nx), bool), jumps=sides(nx, ny, south=0.02, west=0.03))
    t = write(tmp_path, [g], [p])
    a, b = xy(t, 2.0000002, 50.0000002), xy(t, 2.0000003, 50.0000003)        # at the south-west corner, inside both bands
    bound, status, rmax, ln, jump = t.bound_parts(*a, *b)
    assert status[0] == T.OK
    assert jump[0] == pytest.approx(2 * (float(np.float32(0.02)) + float(np.float32(0.03))), rel=1e-6)


def test_a_piece_across_a_corner_takes_the_cell_between(tmp_path):
    """A short piece from one cell to the cell diagonally opposite passes through a third one. The lookup takes
    every cell that the box of the piece's ends touches, so the rate of the cell between counts."""
    rate = np.full((100, 100), 1.0)
    rate[40, 35] = 500.0                                     # west of longitude 2.36, north of latitude 50.40
    t = make(tmp_path, rate)
    xa, ya = xy(t, 2.36 - 0.0006, 50.40 - 0.0001)            # row 39, column 35
    xb, yb = xy(t, 2.36 + 0.0001, 50.40 + 0.0006)            # row 40, column 36
    assert t.rate_at(*t.to_geo(np.array([xa]), np.array([ya])))[0] < 2 and t.rate_at(*t.to_geo(np.array([xb]), np.array([yb])))[0] < 2
    bound, status, rmax, ln = t.bound(xa, ya, xb, yb)
    assert status[0] == T.OK and rmax[0] >= 500.0 and bound[0] > 500e-6 * 0.4 * ln[0]
