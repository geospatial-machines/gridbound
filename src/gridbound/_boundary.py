"""Targeted tests at the places where the applied field or the table changes character.

Random pairs do not find these places: a sliver at a grid edge is 1e-5 of a cell wide. Each test here puts
pairs exactly there, by PROJ's own rule and the table's own layout, and checks two things: a pair that gets
a bound stays within it, and a pair that may get no bound gets none.

    inner_edges      edges between grids of one file, their slivers on both sides, and the corners of grids
    corner_slivers   the square beyond a corner of a grid where it is continued in both directions at once
    cell_edges       edges and corners of cells inside a grid, where the rate changes most and at random
    outer_edge       the outer edge of a grid file: no bound for a path that comes within the tolerance band
    validated_edge   the edge of the validated area, and paths over cells outside it
    no_rate          cells without a rate: no bound for a path through one
    antimeridian     the 180th meridian, for a table that crosses it

docs/VALIDATION.md lists every such place and the test that covers it.
"""
from __future__ import annotations

import numpy as np

from . import _table as T
from ._build import sorted_apply
from ._validate import _seed

LENGTHS = (0.001, 0.01, 0.1, 1.0, 10.0)        # metres: across a jump the shortest pairs are the hardest
M_PER_DEG = 110_500.0


def _truth(coarse, ref, xa, ya, xb, yb):
    """What PROJ gives for the pairs: change of distance, change of the vector, and which pairs are finite."""
    n = len(xa)
    x, y = np.concatenate([xa, xb]), np.concatenate([ya, yb])
    rE, rN = sorted_apply(ref.apply, x, y)
    cE, cN = coarse.apply(x, y)
    with np.errstate(invalid="ignore"):                    # PROJ gives infinity outside the grid
        d_ref = np.hypot(rE[n:] - rE[:n], rN[n:] - rN[:n])
        d_coa = np.hypot(cE[n:] - cE[:n], cN[n:] - cN[:n])
        dE, dN = cE - rE, cN - rN
        dvec = np.hypot(dE[n:] - dE[:n], dN[n:] - dN[:n])
        return d_coa - d_ref, dvec, np.isfinite(d_ref) & np.isfinite(d_coa) & np.isfinite(dvec)


def _place(table, lon, lat):
    return (getattr(table, "_to_query", None) or table.from_geo)(lon, lat)


def _judge(table, coarse, ref, xa, ya, xb, yb, label, must_be_none=None):
    """Bounds against truth for one set of pairs. `must_be_none`: pairs that may get no bound."""
    if len(xa) == 0:
        return dict(pairs=0, with_bound=0, above=0, largest_truth_over_bound=None, bounds_where_none_may_be=0, by_length={})
    bound, status, _, _, jump = table.bound_parts(xa, ya, xb, yb)
    has = status == T.OK
    ddist, dvec, fin = _truth(coarse, ref, xa, ya, xb, yb)
    use = has & fin
    with np.errstate(invalid="ignore", divide="ignore"):
        above = use & ((dvec > bound) | (np.abs(ddist) > bound))
        ratio = np.where(use, dvec / bound, 0.0)
    out = dict(pairs=int(len(xa)), with_bound=int(use.sum()), above=int(above.sum()),
               largest_truth_over_bound=float(ratio.max()) if use.any() else None,
               bounds_where_none_may_be=int((has & must_be_none).sum()) if must_be_none is not None else 0, by_length={})
    with np.errstate(invalid="ignore"):
        out["with_an_edge_charge"] = int((use & (jump > 0)).sum())
    if above.any():                                        # the worst pair, to be reported
        q = int(np.argmax(ratio))
        out["worst"] = dict(a=[float(xa[q]), float(ya[q])], b=[float(xb[q]), float(yb[q])], truth_m=float(dvec[q]), bound_m=float(bound[q]))
    for name, sel in (label or {}).items():
        m = sel & use
        out["by_length"][name] = dict(pairs=int(sel.sum()), with_bound=int(m.sum()), above=int((sel & above).sum()),
                                      largest_truth_over_bound=float(ratio[m].max()) if m.any() else None)
    return out


def _second_end(rng, xa, ya, length):
    th = rng.uniform(0.0, 2 * np.pi, len(xa))
    return xa + length * np.cos(th), ya + length * np.sin(th)


def _eps_values(table):
    return sorted({float(g.eps) for g in table.grids})


# ---------------------------------------------------------------------------------------------- inner edges
def inner_sides(table):
    """(grid, side index, cells along the side with a finite charge): sides beyond which another grid applies."""
    out = []
    for g in table.grids:
        for q, arr in enumerate(g.jumps):
            fin = np.nonzero(np.isfinite(arr))[0]
            if len(fin):
                out.append((g, q, fin))
    return out


def sliver_points(rng, sides, eps_values, length, n_edge, n_corner):
    """Points for the first end of a pair, from PROJ's rule: PROJ switches grids on a line eps beyond the edge
    of a grid, eps being that grid's own. So around every edge the lines that matter are the edge itself and
    the edge moved by plus or minus each eps of the file. A point is put within half a pair length (at most
    the widest sliver) of one of those lines, on a random cell of a random inner side; at corners, of one such
    line in each direction. Returns longitude, latitude in degrees."""
    eps_max = max(eps_values)
    offsets = np.array([0.0] + [s * e for e in eps_values for s in (-1.0, 1.0)])
    lons, lats = [], []
    if sides and n_edge:
        w = np.array([len(f) * (g.dlon if q < 2 else g.dlat) for g, q, f in sides], dtype=float)
        pick = np.minimum(np.searchsorted(np.cumsum(w) / w.sum(), rng.uniform(0, 1, n_edge)), len(sides) - 1)
        lon, lat = np.empty(n_edge), np.empty(n_edge)
        for sidx in np.unique(pick):
            g, q, fin = sides[sidx]
            sel = pick == sidx
            m = int(sel.sum())
            c = fin[rng.integers(0, len(fin), m)] + rng.uniform(0, 1, m)
            off = offsets[rng.integers(0, len(offsets), m)]
            lat0 = g.south + 0.5 * g.NY * g.dlat
            if q < 2:                                       # south or north side: the line is a parallel
                half = min(0.5 * length / M_PER_DEG, eps_max)
                lon[sel] = g.west + (g.i0 + c) * g.dlon
                lat[sel] = (g.south if q == 0 else g.north) + off + rng.uniform(-half, half, m)
            else:
                half = min(0.5 * length / (M_PER_DEG * np.cos(np.radians(lat0))), eps_max)
                lon[sel] = (g.west if q == 2 else g.east) + off + rng.uniform(-half, half, m)
                lat[sel] = g.south + (g.j0 + c) * g.dlat
        lons.append(lon); lats.append(lat)
    if sides and n_corner:
        corners = []
        by_grid = {}
        for g, q, fin in sides:
            by_grid.setdefault(id(g), (g, {}))[1][q] = fin
        for g, per in by_grid.values():
            for qy, y in ((0, g.south), (1, g.north)):
                for qx, x in ((2, g.west), (3, g.east)):
                    # a corner counts if either side that meets there has a finite charge in its end cell
                    end_y = (0 if qx == 2 else g.nx - 1)
                    end_x = (0 if qy == 0 else g.ny - 1)
                    if (qy in per and end_y in per[qy]) or (qx in per and end_x in per[qx]):
                        corners.append((x, y, g))
        if corners:
            k = rng.integers(0, len(corners), n_corner)
            cx = np.array([corners[i][0] for i in k])
            cy = np.array([corners[i][1] for i in k])
            half_y = min(0.5 * length / M_PER_DEG, eps_max)
            half_x = np.minimum(0.5 * length / (M_PER_DEG * np.cos(np.radians(cy))), eps_max)
            lons.append(cx + offsets[rng.integers(0, len(offsets), n_corner)] + rng.uniform(-1, 1, n_corner) * half_x)
            lats.append(cy + offsets[rng.integers(0, len(offsets), n_corner)] + rng.uniform(-half_y, half_y, n_corner))
    if not lons:
        return np.zeros(0), np.zeros(0)
    return np.concatenate(lons), np.concatenate(lats)


def inner_edges(table, coarse, ref, seed_name, n_edge=6_000, n_corner=2_000, lengths=LENGTHS):
    sides = inner_sides(table)
    if not sides:
        return None
    eps = _eps_values(table)
    xa, ya, xb, yb, lab = [], [], [], [], []
    for li, length in enumerate(lengths):
        rng = np.random.default_rng(_seed(seed_name, 11, li))
        lon, lat = sliver_points(rng, sides, eps, length, n_edge, n_corner)
        x, y = _place(table, lon, lat)
        x2, y2 = _second_end(rng, x, y, length)
        xa.append(x); ya.append(y); xb.append(x2); yb.append(y2); lab.append(np.full(len(x), li))
    xa, ya, xb, yb, lab = (np.concatenate(v) for v in (xa, ya, xb, yb, lab))
    return _judge(table, coarse, ref, xa, ya, xb, yb, {f"{length:g}": lab == li for li, length in enumerate(lengths)})


# ---------------------------------------------------------------------------------------------- corner slivers
def grid_corners(table):
    """(grid, x, y, sign x, sign y) for the corners of grids at which a side with a finite charge ends: the
    signs point outwards."""
    out = []
    by_grid = {}
    for g, q, fin in inner_sides(table):
        by_grid.setdefault(id(g), (g, {}))[1][q] = fin
    for g, per in by_grid.values():
        for qy, y, sy in ((0, g.south, -1.0), (1, g.north, 1.0)):
            for qx, x, sx in ((2, g.west, -1.0), (3, g.east, 1.0)):
                end_y = 0 if qx == 2 else g.nx - 1
                end_x = 0 if qy == 0 else g.ny - 1
                if (qy in per and end_y in per[qy]) or (qx in per and end_x in per[qx]):
                    out.append((g, x, y, sx, sy))
    return out


def corner_slivers(table, coarse, ref, seed_name, n=2_000, lengths=LENGTHS):
    """Pairs with the first end in the square beyond a corner of a grid, up to the grid's own sliver width in
    both directions. There PROJ holds the grid's value at the corner node, and the grid's bilinear field
    continued differs from it by the change along both edges and by a mixed term, the twist times both
    distances (docs/METHOD.md). A third of the first ends lie at the far corner of the square, where that
    difference is largest, a third on its diagonal, a third anywhere in it. Half of the second ends lie in
    the grid's corner cell, on a line pointing into it; the others in any direction, so also in the grids
    beyond. None for a table without such a corner."""
    corners = grid_corners(table)
    if not corners:
        return None
    xa, ya, xb, yb, lab = [], [], [], [], []
    for li, length in enumerate(lengths):
        rng = np.random.default_rng(_seed(seed_name, 17, li))
        k = rng.integers(0, len(corners), n)
        eps = np.array([corners[i][0].eps for i in k])
        cx, cy = np.array([corners[i][1] for i in k]), np.array([corners[i][2] for i in k])
        sx, sy = np.array([corners[i][3] for i in k]), np.array([corners[i][4] for i in k])
        kind = rng.integers(0, 3, n)
        far = 1.0 - rng.uniform(0.0, 1e-3, n)                                    # just inside the far corner of the square
        diag = rng.uniform(0.0, 1.0, n)
        u = np.where(kind == 0, far, np.where(kind == 1, diag, rng.uniform(0.0, 1.0, n)))
        v = np.where(kind == 0, 1.0 - rng.uniform(0.0, 1e-3, n), np.where(kind == 1, diag, rng.uniform(0.0, 1.0, n)))
        lon, lat = cx + sx * u * eps, cy + sy * v * eps
        x, y = _place(table, lon, lat)
        # the second end: into the corner cell along a random line of that quadrant, or in any direction
        th = rng.uniform(np.radians(5.0), np.radians(85.0), n)
        lon2 = lon - sx * length * np.cos(th) / (M_PER_DEG * np.cos(np.radians(cy)))
        lat2 = lat - sy * length * np.sin(th) / M_PER_DEG
        x_in, y_in = _place(table, lon2, lat2)
        x_any, y_any = _second_end(rng, x, y, length)
        inward = rng.uniform(0.0, 1.0, n) < 0.5
        xa.append(x); ya.append(y)
        xb.append(np.where(inward, x_in, x_any)); yb.append(np.where(inward, y_in, y_any))
        lab.append(np.full(n, li))
    xa, ya, xb, yb, lab = (np.concatenate(v_) for v_ in (xa, ya, xb, yb, lab))
    return _judge(table, coarse, ref, xa, ya, xb, yb, {f"{length:g}": lab == li for li, length in enumerate(lengths)})


# ---------------------------------------------------------------------------------------------- cell edges
def cell_edges(table, coarse, ref, seed_name, n=2_000, lengths=LENGTHS):
    """Pairs across the edges and corners of cells: at the nodes where the rate of the four cells around
    differs most, and at random nodes of the validated area."""
    nodes = []                                             # (grid index, node i, node j) in window cell indices
    for k, g in enumerate(table.grids):
        if g.nx < 2 or g.ny < 2:
            continue
        v, r = g.valid, np.where(np.isfinite(g.rate), g.rate, np.nan)
        allv = v[:-1, :-1] & v[:-1, 1:] & v[1:, :-1] & v[1:, 1:]
        if not allv.any():
            continue
        with np.errstate(invalid="ignore"):
            stack = np.stack([r[:-1, :-1], r[:-1, 1:], r[1:, :-1], r[1:, 1:]])
            contrast = np.where(allv & np.isfinite(stack).all(axis=0), stack.max(axis=0) / np.maximum(stack.min(axis=0), T.Q_MIN_PPM), -1.0)
        jj, ii = np.nonzero(contrast > 0)
        if len(jj) == 0:
            continue
        nodes.append((k, ii + 1, jj + 1, contrast[jj, ii]))
    if not nodes:
        return None
    gk = np.concatenate([np.full(len(a[1]), a[0]) for a in nodes])
    ni, nj, con = (np.concatenate([a[q] for a in nodes]) for q in (1, 2, 3))
    top = np.argsort(-con)[:n]
    xa, ya, xb, yb, lab = [], [], [], [], []
    for li, length in enumerate(lengths):
        rng = np.random.default_rng(_seed(seed_name, 12, li))
        pick = np.concatenate([top[rng.integers(0, len(top), n // 2)], rng.integers(0, len(con), n - n // 2)])
        lon, lat = np.empty(len(pick)), np.empty(len(pick))
        for k in np.unique(gk[pick]):
            sel = gk[pick] == k
            g = table.grids[k]
            m = int(sel.sum())
            half_y = 0.5 * length / M_PER_DEG
            nlat = g.south + (g.j0 + nj[pick][sel]) * g.dlat
            half_x = 0.5 * length / (M_PER_DEG * np.cos(np.radians(nlat)))
            # a third at the node itself, a third on each of the two edges that leave it
            kind = rng.integers(0, 3, m)
            ax = np.where(kind == 1, rng.uniform(0, 1, m) * g.dlon, rng.uniform(-1, 1, m) * half_x)
            ay = np.where(kind == 2, rng.uniform(0, 1, m) * g.dlat, rng.uniform(-1, 1, m) * half_y)
            lon[sel] = g.west + (g.i0 + ni[pick][sel]) * g.dlon + ax
            lat[sel] = nlat + ay
        x, y = _place(table, lon, lat)
        x2, y2 = _second_end(rng, x, y, length)
        xa.append(x); ya.append(y); xb.append(x2); yb.append(y2); lab.append(np.full(len(x), li))
    xa, ya, xb, yb, lab = (np.concatenate(v) for v in (xa, ya, xb, yb, lab))
    return _judge(table, coarse, ref, xa, ya, xb, yb, {f"{length:g}": lab == li for li, length in enumerate(lengths)})


# ---------------------------------------------------------------------------------------------- the outer edge
def outer_edge(table, coarse, ref, seed_name, n=1_000, lengths=LENGTHS):
    """Sides with nothing beyond (the charge is infinite) or that the table does not hold: a path that comes
    within the tolerance band of such a side may get no bound. First ends are put from two slivers outside
    the edge to three tolerance bands inside it, next to validated cells where there are any."""
    spots = []                                             # (grid, side, along cells)
    for g in table.grids:
        if g.nx == 0 or g.ny == 0:
            continue
        for q, arr in enumerate(g.jumps):
            reaches = (q == 0 and g.j0 == 0) or (q == 1 and g.j0 + g.ny == g.NY) or (q == 2 and g.i0 == 0) or (q == 3 and g.i0 + g.nx == g.NX)
            if not reaches:
                continue
            border = {0: g.valid[0, :], 1: g.valid[-1, :], 2: g.valid[:, 0], 3: g.valid[:, -1]}[q]
            bad = ~np.isfinite(arr) if len(arr) == len(border) else np.ones(len(border), dtype=bool)
            cells = np.nonzero(border & bad)[0]
            if len(cells):
                spots.append((g, q, cells))
    if not spots:
        return None
    xa, ya, xb, yb, lab, near = [], [], [], [], [], []
    for li, length in enumerate(lengths):
        rng = np.random.default_rng(_seed(seed_name, 13, li))
        for g, q, cells in spots:
            m = max(8, n // len(spots))
            c = cells[rng.integers(0, len(cells), m)] + rng.uniform(0, 1, m)
            d = g.dlat if q < 2 else g.dlon
            depth = rng.uniform(-2 * g.eps, 3 * T.CELL_TOL * d, m)            # inward from the edge, degrees
            if q < 2:
                lon = g.west + (g.i0 + c) * g.dlon
                lat = (g.south + depth) if q == 0 else (g.north - depth)
            else:
                lon = (g.west + depth) if q == 2 else (g.east - depth)
                lat = g.south + (g.j0 + c) * g.dlat
            x, y = _place(table, lon, lat)
            x2, y2 = _second_end(rng, x, y, length)
            xa.append(x); ya.append(y); xb.append(x2); yb.append(y2); lab.append(np.full(m, li))
            near.append(depth < 0.5 * T.CELL_TOL * d)                         # this end is inside the band: no bound may come
    xa, ya, xb, yb, lab, near = (np.concatenate(v) for v in (xa, ya, xb, yb, lab, near))
    return _judge(table, coarse, ref, xa, ya, xb, yb, {f"{length:g}": lab == li for li, length in enumerate(lengths)}, must_be_none=near)


# ---------------------------------------------------------------------------------------------- the validated area
def _cell_of_active(table, lon, lat):
    """For points: whether the cell that holds them, in the grid PROJ applies there, is validated."""
    a = table.active(lon, lat)
    ok = np.zeros(len(lon), dtype=bool)
    for k in np.unique(a[a >= 0]):
        g = table.grids[k]
        sel = a == k
        i, j, inside = g.cell_of(lon[sel], lat[sel])
        ok[sel] = inside & g.valid[j, i]
    return ok


def validated_edge(table, coarse, ref, seed_name, n=4_000):
    """Validated cells next to cells that are not. (a) A point is validated only if its cell, in the grid PROJ
    applies there, is: checked for points on both sides of such edges, against the layout read independently.
    (b) Pairs between two validated cells with one to three other cells between them in a row or a column:
    a bound, if given, holds."""
    rng = np.random.default_rng(_seed(seed_name, 14))
    lon_a, lat_a, lon_b, lat_b, across = [], [], [], [], []
    for g in table.grids:
        if g.nx < 3 or g.ny < 3 or not g.valid.any():
            continue
        v = g.valid
        for axis in (0, 1):
            for gap in (1, 2, 3, 4):                       # 1: neighbours, one of them not validated; 2..4: over 1..3 cells
                a_ = v[:, :-gap] if axis == 1 else v[:-gap, :]
                b_ = v[:, gap:] if axis == 1 else v[gap:, :]
                if gap == 1:
                    jj, ii = np.nonzero(a_ ^ b_)
                else:
                    mid_bad = np.zeros(a_.shape, dtype=bool)
                    for s in range(1, gap):
                        mid_bad |= ~(v[:, s:s + a_.shape[1]] if axis == 1 else v[s:s + a_.shape[0], :])
                    jj, ii = np.nonzero(a_ & b_ & mid_bad)
                if len(jj) == 0:
                    continue
                k = rng.integers(0, len(jj), min(len(jj), max(64, n // 8)))
                u = rng.uniform(0.02, 0.98, (4, len(k)))
                i2 = ii[k] + (gap if axis == 1 else 0)
                j2 = jj[k] + (gap if axis == 0 else 0)
                lon_a.append(g.west + (g.i0 + ii[k] + u[0]) * g.dlon); lat_a.append(g.south + (g.j0 + jj[k] + u[1]) * g.dlat)
                lon_b.append(g.west + (g.i0 + i2 + u[2]) * g.dlon); lat_b.append(g.south + (g.j0 + j2 + u[3]) * g.dlat)
                across.append(np.full(len(k), gap > 1))
    if not lon_a:
        return None
    lon_a, lat_a, lon_b, lat_b, across = (np.concatenate(q) for q in (lon_a, lat_a, lon_b, lat_b, across))
    xa, ya = _place(table, lon_a, lat_a)
    xb, yb = _place(table, lon_b, lat_b)
    # (a) the point rule, for forward tables (a table of the opposite direction places points with a slack)
    wrong = 0
    if not table.inverse:
        for x, y, lon, lat in ((xa, ya, lon_a, lat_a), (xb, yb, lon_b, lat_b)):
            st = table.point_status(x, y) == T.OK
            wrong += int((st & ~_cell_of_active(table, lon, lat)).sum())
    out = _judge(table, coarse, ref, xa, ya, xb, yb, {"over_cells_outside": across, "neighbours": ~across})
    out["points_validated_that_may_not_be"] = wrong
    out["bounds_where_none_may_be"] = wrong
    return out


# ---------------------------------------------------------------------------------------------- cells without a rate
def no_rate(table, coarse, ref, seed_name, n=2_000):
    """A path through a cell without a rate gets no bound: pairs from the cell on one side of such a cell to
    the cell on the other side, in its row or its column."""
    rng = np.random.default_rng(_seed(seed_name, 15))
    lon_a, lat_a, lon_b, lat_b = [], [], [], []
    for g in table.grids:
        if g.nx < 3 or g.ny < 3:
            continue
        bad = ~np.isfinite(g.rate)
        for axis in (0, 1):
            core = bad[:, 1:-1] if axis == 1 else bad[1:-1, :]
            jj, ii = np.nonzero(core)
            if len(jj) == 0:
                continue
            k = rng.integers(0, len(jj), min(len(jj), n))
            u = rng.uniform(0.3, 0.7, (4, len(k)))
            ia, ja = (ii[k], jj[k]) if axis == 1 else (ii[k], jj[k])
            ib, jb = (ii[k] + 2, jj[k]) if axis == 1 else (ii[k], jj[k] + 2)
            # the same row (or column) position on both sides, so that the straight path stays in the cell between
            lon_a.append(g.west + (g.i0 + ia + u[0]) * g.dlon); lat_a.append(g.south + (g.j0 + ja + u[1]) * g.dlat)
            lon_b.append(g.west + (g.i0 + ib + (u[0] if axis == 0 else u[2])) * g.dlon)
            lat_b.append(g.south + (g.j0 + jb + (u[1] if axis == 1 else u[3])) * g.dlat)
    if not lon_a:
        return None
    lon_a, lat_a, lon_b, lat_b = (np.concatenate(q) for q in (lon_a, lat_a, lon_b, lat_b))
    xa, ya = _place(table, lon_a, lat_a)
    xb, yb = _place(table, lon_b, lat_b)
    # no bound may come where the cell between, in the grid PROJ applies at its middle, has no rate
    mid_lon, mid_lat = 0.5 * (lon_a + lon_b), 0.5 * (lat_a + lat_b)
    return _judge(table, coarse, ref, xa, ya, xb, yb, {}, must_be_none=_through_no_rate(table, mid_lon, mid_lat))


def _through_no_rate(table, lon, lat):
    """Whether the cell that holds a point, in the grid PROJ applies there, has no rate."""
    a = table.active(lon, lat)
    out = np.zeros(len(lon), dtype=bool)
    for k in np.unique(a[a >= 0]):
        g = table.grids[k]
        sel = a == k
        i, j, inside = g.cell_of(lon[sel], lat[sel])
        out[sel] = inside & ~np.isfinite(g.rate[j, i])
    return out


# ---------------------------------------------------------------------------------------------- the 180th meridian
def antimeridian(table, coarse, ref, seed_name, n=2_000, lengths=(0.01, 1.0, 100.0, 10_000.0)):
    wrap = table.header.get("lon_wrap")
    if wrap is None:
        return None
    spots = []
    for k, g in enumerate(table.grids):
        if g.nx == 0 or not (g.west + g.i0 * g.dlon < 180.0 < g.west + (g.i0 + g.nx) * g.dlon):
            continue
        i = int(np.floor((180.0 - g.west) / g.dlon)) - g.i0
        for di in (-1, 0, 1):
            if 0 <= i + di < g.nx:
                j = np.nonzero(g.valid[:, i + di])[0]
                if len(j):
                    spots.append((g, j))
    if not spots:
        return dict(pairs=0, with_bound=0, above=0, largest_truth_over_bound=None, bounds_where_none_may_be=0, by_length={},
                    note="no validated cell at the 180th meridian")
    xa, ya, xb, yb, lab = [], [], [], [], []
    for li, length in enumerate(lengths):
        rng = np.random.default_rng(_seed(seed_name, 16, li))
        for g, j in spots:
            m = max(8, n // len(spots))
            lat = g.south + (g.j0 + j[rng.integers(0, len(j), m)] + rng.uniform(0, 1, m)) * g.dlat
            half = 0.5 * length / (M_PER_DEG * np.cos(np.radians(lat)))
            lon = 180.0 + rng.uniform(-1, 1, m) * np.minimum(half, 0.4 * g.dlon)
            x, y = _place(table, lon, lat)
            x2, y2 = _second_end(rng, x, y, length)
            xa.append(x); ya.append(y); xb.append(x2); yb.append(y2); lab.append(np.full(m, li))
    xa, ya, xb, yb, lab = (np.concatenate(v) for v in (xa, ya, xb, yb, lab))
    return _judge(table, coarse, ref, xa, ya, xb, yb, {f"{length:g}": lab == li for li, length in enumerate(lengths)})


TESTS = (("inner_edges", inner_edges), ("cell_edges", cell_edges), ("outer_edge", outer_edge), ("validated_edge", validated_edge),
         ("no_rate", no_rate), ("antimeridian", antimeridian))


# Tests added after the first tables of format 2 were built. Their result is recorded only where the test has a
# place to look at, so that the header of a table without such a place stays as it was.
LATER = (("corner_slivers", corner_slivers),)


def run_all(table, coarse, ref, seed_name) -> dict:
    """Every targeted test that applies to the table. None for a test that has no place to look at; a test
    of LATER is left out in that case."""
    out = {name: fn(table, coarse, ref, seed_name) for name, fn in TESTS}
    for name, fn in LATER:
        r = fn(table, coarse, ref, seed_name)
        if r is not None:
            out[name] = r
    return out


def failed(results: dict) -> list[str]:
    """What is above a bound, or has a bound where none may be, per test."""
    out = []
    for name, r in results.items():
        if r and (r["above"] or r["bounds_where_none_may_be"]):
            out.append(f"{name}: pairs above {r['above']}, bounds where none may be {r['bounds_where_none_may_be']}")
    return out
