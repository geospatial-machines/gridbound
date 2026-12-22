"""Validation of a table against PROJ: pairs, and the pointwise check with its noise allowance."""
from __future__ import annotations

import zlib

import numpy as np

from . import _table as T
from ._build import smax2, sorted_apply

SEED = 20261221
# metres: seven lengths from 10 m to 20 km, then 1 cm and 1 m, added with the targeted tests after three pairs of
# 10 m across an edge between two grids had been found 1 to 2 micrometres above their bound (docs/VALIDATION.md)
SEPARATIONS = (10.0, 30.0, 100.0, 300.0, 1000.0, 5000.0, 20000.0, 0.01, 1.0)
MAX_ROUNDS = 400      # rounds of draws per pair length (as for the polygons) before the validated area counts as too small for it
EMPTY_ROUNDS = 20     # rounds, 400,000 draws at the default, without one pair that fits: no pair of this length is drawn


def _seed(version: str, *extra):
    return [SEED, zlib.crc32(version.encode()), *extra]


def _valid_cells(table):
    """Every validated cell of every grid of the table, with its area as weight."""
    if getattr(table, "_vcells", None) is None:
        gi, vi, vj, w = [], [], [], []
        for k, g in enumerate(table.grids):
            j, i = np.nonzero(g.valid)
            if len(j) == 0:
                continue
            lat = g.south + (g.j0 + j + 0.5) * g.dlat
            gi.append(np.full(len(j), k)); vi.append(i); vj.append(j)
            w.append(g.dlon * g.dlat * np.cos(np.radians(lat)))
        w = np.concatenate(w)
        table._vcells = (np.concatenate(gi), np.concatenate(vi), np.concatenate(vj), np.cumsum(w) / w.sum())
    return table._vcells


def _points_in_valid_cells(table, rng, n, margin=0.0):
    """n points uniform over the validated area: a validated cell drawn by area, a point uniform in it, kept
    if the cell's grid is the one PROJ applies at that point. Returns x, y, longitude, latitude."""
    gi, vi, vj, cum = _valid_cells(table)
    xs, ys, lons, lats, got = [], [], [], [], 0
    for _ in range(200):
        m = int(1.2 * (n - got)) + 16
        k = np.minimum(np.searchsorted(cum, rng.uniform(0, 1, m)), len(cum) - 1)
        u, v = rng.uniform(margin, 1.0 - margin, m), rng.uniform(margin, 1.0 - margin, m)
        lon, lat = np.empty(m), np.empty(m)
        for g_idx in np.unique(gi[k]):
            sel = gi[k] == g_idx
            g = table.grids[g_idx]
            lon[sel] = g.west + (g.i0 + vi[k][sel] + u[sel]) * g.dlon
            lat[sel] = g.south + (g.j0 + vj[k][sel] + v[sel]) * g.dlat
        keep = table.active(lon, lat) == gi[k]
        x, y = (getattr(table, "_to_query", None) or table.from_geo)(lon[keep], lat[keep])
        xs.append(x); ys.append(y); lons.append(lon[keep]); lats.append(lat[keep])
        got += int(keep.sum())
        if got >= n:
            break
    return tuple(np.concatenate(q)[:n] for q in (xs, ys, lons, lats))


def make_pairs(table, coarse, ref, n_per_sep=10_000, separations=SEPARATIONS, seed_name=None):
    """Pairs with both end points in validated cells, and what PROJ gives for them. The start point is
    uniform over the validated cells, the direction uniform; a pair whose end falls outside is drawn again.
    Where the validated area is too small for a length (one cell of an island holds no pair of 20 km), the
    drawing stops after a fixed number of rounds and the pairs found are kept: `fewer_than_asked` in the
    counts gives their number per length. Without that limit the drawing never ends."""
    name = seed_name or table.header["table_version"]
    out = dict(sep=[], xa=[], ya=[], xb=[], yb=[], ddist=[], dvec=[], ddir=[])
    counts = dict(drawn=0, end_outside_validated_area=0, not_finite=0)
    for si, s in enumerate(separations):
        rng = np.random.default_rng(_seed(name, 1, si))
        got, parts, rounds = 0, [], 0
        while got < n_per_sep and rounds < MAX_ROUNDS and (got or rounds < EMPTY_ROUNDS):
            rounds += 1
            m = 2 * n_per_sep
            xa, ya, _, _ = _points_in_valid_cells(table, rng, m)
            th = rng.uniform(0.0, 2 * np.pi, m)
            xb, yb = xa + s * np.cos(th), ya + s * np.sin(th)
            ok = (table.point_status(xb, yb) == T.OK) & (table.point_status(xa, ya) == T.OK)
            counts["drawn"] += m
            counts["end_outside_validated_area"] += int((~ok).sum())
            parts.append((xa[ok], ya[ok], xb[ok], yb[ok]))
            got += int(ok.sum())
        if got < n_per_sep:                                              # recorded only where it happens
            counts.setdefault("fewer_than_asked", {})[f"{s:g}"] = got
        if got == 0:
            continue
        xa, ya, xb, yb = (np.concatenate([p[q] for p in parts])[:n_per_sep] for q in range(4))
        x, y = np.concatenate([xa, xb]), np.concatenate([ya, yb])
        rE, rN = sorted_apply(ref.apply, x, y)
        cE, cN = coarse.apply(x, y)
        n = len(xa)
        d_ref = np.hypot(rE[n:] - rE[:n], rN[n:] - rN[:n])
        d_coa = np.hypot(cE[n:] - cE[:n], cN[n:] - cN[:n])
        dE, dN = cE - rE, cN - rN
        dvec = np.hypot(dE[n:] - dE[:n], dN[n:] - dN[:n])
        ddir = np.arctan2(cN[n:] - cN[:n], cE[n:] - cE[:n]) - np.arctan2(rN[n:] - rN[:n], rE[n:] - rE[:n])
        ddir = np.abs((ddir + np.pi) % (2 * np.pi) - np.pi)
        fin = np.isfinite(d_ref) & np.isfinite(d_coa) & np.isfinite(dvec)
        counts["not_finite"] += int((~fin).sum())
        for key, val in (("sep", np.full(n, s)), ("xa", xa), ("ya", ya), ("xb", xb), ("yb", yb), ("ddist", d_coa - d_ref),
                         ("dvec", dvec), ("ddir", ddir)):
            out[key].append(val[fin])
    return {k: np.concatenate(v) if v else np.empty(0) for k, v in out.items()}, counts


def check_pairs(table, pairs, keep=None) -> dict:
    """The table's bound against the truth of the pairs. `keep`, a dict, receives the bound for reuse."""
    bound, status, rmax, length, jump = table.bound_parts(pairs["xa"], pairs["ya"], pairs["xb"], pairs["yb"])
    if keep is not None:
        keep["segment_bound"] = (bound, status, rmax, length)
    has = status == T.OK
    dd, dv = np.abs(pairs["ddist"]), pairs["dvec"]
    with np.errstate(invalid="ignore", divide="ignore"):
        above_d = has & (dd > bound)
        above_v = has & (dv > bound)
        ratio = np.where(has, dv / bound, 0.0)
    per_sep = {}
    for s in np.unique(pairs["sep"]):
        m = (pairs["sep"] == s) & has
        per_sep[f"{s:g}"] = dict(pairs=int((pairs["sep"] == s).sum()), with_bound=int(m.sum()),
                                 bound_median_m=float(np.median(bound[m])) if m.any() else None,
                                 truth_median_m=float(np.median(dd[m])) if m.any() else None,
                                 truth_largest_m=float(dd[m].max()) if m.any() else None)
    with np.errstate(invalid="ignore"):
        jumped = has & (jump > 0)
    return dict(pairs=int(len(dd)), pairs_with_bound=int(has.sum()),
                pairs_without_bound=dict(segment_leaves_table=int((status == T.LEAVES_TABLE).sum()),
                                         cell_without_rate=int((status == T.CELL_WITHOUT_RATE).sum())),
                pairs_above=int(above_d.sum()), vector_changes_above=int(above_v.sum()),
                largest_truth_over_bound=float(ratio.max()) if has.any() else 0.0,
                pairs_across_a_grid_edge=int(jumped.sum()),
                largest_jump_term_m=float(jump[jumped].max()) if jumped.any() else 0.0,
                largest_truth_over_bound_across_an_edge=float(ratio[jumped].max()) if jumped.any() else None,
                by_separation=per_sep)


def make_edge_pairs(table, coarse, ref, n_per_sep=3_000, separations=SEPARATIONS, seed_name=None):
    """Pairs laid across the inner edges of the grid file: the middle of each pair is a random point on a
    side of a grid beyond which another grid applies. None for a table without such edges."""
    name = seed_name or table.header["table_version"]
    sides = []                                           # (grid, side, first cell, number of cells) with a finite jump
    for g in table.grids:
        for q, arr in enumerate(g.jumps):
            fin = np.nonzero(np.isfinite(arr))[0]
            if len(fin):
                sides.append((g, q, fin))
    if not sides:
        return None, dict(drawn=0)
    out = dict(sep=[], xa=[], ya=[], xb=[], yb=[], ddist=[], dvec=[], ddir=[])
    counts = dict(drawn=0, kept=0)
    w = np.array([len(f) * (g.dlon if q < 2 else g.dlat) for g, q, f in sides], dtype=float)
    cum = np.cumsum(w) / w.sum()
    for si, s in enumerate(separations):
        rng = np.random.default_rng(_seed(name, 4, si))
        parts, got = [], 0
        for _ in range(60):
            m = 4 * n_per_sep
            pick = np.minimum(np.searchsorted(cum, rng.uniform(0, 1, m)), len(sides) - 1)
            lon, lat = np.empty(m), np.empty(m)
            for sidx in np.unique(pick):
                g, q, fin = sides[sidx]
                sel = pick == sidx
                c = fin[rng.integers(0, len(fin), int(sel.sum()))] + rng.uniform(0, 1, int(sel.sum()))
                if q < 2:
                    lon[sel], lat[sel] = g.west + (g.i0 + c) * g.dlon, (g.south if q == 0 else g.north)
                else:
                    lon[sel], lat[sel] = (g.west if q == 2 else g.east), g.south + (g.j0 + c) * g.dlat
            mx, my = (getattr(table, "_to_query", None) or table.from_geo)(lon, lat)
            th = rng.uniform(0, 2 * np.pi, m)
            f = rng.uniform(0.05, 0.95, m)                # where on the pair the edge falls
            xa, ya = mx - f * s * np.cos(th), my - f * s * np.sin(th)
            xb, yb = mx + (1 - f) * s * np.cos(th), my + (1 - f) * s * np.sin(th)
            ok = (table.point_status(xa, ya) == T.OK) & (table.point_status(xb, yb) == T.OK)
            counts["drawn"] += m
            parts.append((xa[ok], ya[ok], xb[ok], yb[ok]))
            got += int(ok.sum())
            if got >= n_per_sep:
                break
        if got == 0:
            continue
        xa, ya, xb, yb = (np.concatenate([p[q] for p in parts])[:n_per_sep] for q in range(4))
        x, y = np.concatenate([xa, xb]), np.concatenate([ya, yb])
        rE, rN = sorted_apply(ref.apply, x, y)
        cE, cN = coarse.apply(x, y)
        n = len(xa)
        d_ref = np.hypot(rE[n:] - rE[:n], rN[n:] - rN[:n])
        d_coa = np.hypot(cE[n:] - cE[:n], cN[n:] - cN[:n])
        dE, dN = cE - rE, cN - rN
        dvec = np.hypot(dE[n:] - dE[:n], dN[n:] - dN[:n])
        ddir = np.arctan2(cN[n:] - cN[:n], cE[n:] - cE[:n]) - np.arctan2(rN[n:] - rN[:n], rE[n:] - rE[:n])
        ddir = np.abs((ddir + np.pi) % (2 * np.pi) - np.pi)
        fin = np.isfinite(d_ref) & np.isfinite(d_coa) & np.isfinite(dvec)
        counts["kept"] += int(fin.sum())
        for key, val in (("sep", np.full(n, s)), ("xa", xa), ("ya", ya), ("xb", xb), ("yb", yb), ("ddist", d_coa - d_ref),
                         ("dvec", dvec), ("ddir", ddir)):
            out[key].append(val[fin])
    if not out["sep"]:
        return None, counts
    return {k: np.concatenate(v) for k, v in out.items()}, counts


def pointwise(table, coarse, ref, n=100_000, h=1.0, seed_name=None) -> dict:
    """The rate of change of the difference field at random points of validated cells, by central
    differences over 2h, against the table. A flag counts only if its excess, as a length over the
    stencil, is above the floating-point allowance of the bound (the noise rule). Points whose stencil does
    not stay in one cell of one grid are not used."""
    name = seed_name or table.header["table_version"]
    rng = np.random.default_rng(_seed(name, 2))
    margin = min(0.45, 3.0 * h / table.cell_m)
    x, y, lon, lat = _points_in_valid_cells(table, rng, n, margin=margin)
    a0, i0, j0, ok0 = table.locate(lon, lat)
    same = ok0.copy()
    for dx, dy in ((h, 0), (-h, 0), (0, h), (0, -h)):
        l2, p2 = table.to_geo(x + dx, y + dy)
        a, i, j, ok = table.locate(l2, p2)
        same &= ok & (a == a0) & (i == i0) & (j == j0)

    def D(px, py):
        rE, rN = sorted_apply(ref.apply, px, py)
        cE, cN = coarse.apply(px, py)
        return cE - rE, cN - rN

    ex1, nx1 = D(x + h, y)
    ex0, nx0 = D(x - h, y)
    ey1, ny1 = D(x, y + h)
    ey0, ny0 = D(x, y - h)
    rate = smax2((ex1 - ex0) / (2 * h), (ey1 - ey0) / (2 * h), (nx1 - nx0) / (2 * h), (ny1 - ny0) / (2 * h)) * 1e6
    tab = table.rate_at(lon, lat)
    use = same & np.isfinite(rate) & np.isfinite(tab)
    excess_m = (rate - tab) * 1e-6 * 2 * h
    flag = use & (rate > tab)
    left = flag & (excess_m > table.eps)
    return dict(points=int(use.sum()), stencil_m=2 * h, flags_raw=int(flag.sum()), flags_after_noise_rule=int(left.sum()),
                largest_rate_over_table=float((rate[use] / tab[use]).max()) if use.any() else 0.0,
                largest_excess_m=float(excess_m[use].max()) if use.any() else 0.0)


def upper95(k: int, n: int) -> float:
    """One-sided 95% upper limit on a rate of which k cases were seen in n (Clopper-Pearson; exact for k = 0)."""
    if n == 0:
        return 1.0
    if k == 0:
        return 1.0 - 0.05 ** (1.0 / n)
    from math import lgamma, log, exp
    lo, hi = k / n, 1.0                                 # bisection on the binomial tail
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        tail = sum(exp(lgamma(n + 1) - lgamma(i + 1) - lgamma(n - i + 1) + i * log(mid) + (n - i) * log(1 - mid)) for i in range(k + 1))
        lo, hi = (mid, hi) if tail > 0.05 else (lo, mid)
    return hi


def check_directions(table, pairs, keep=None) -> dict:
    """The direction bound against the direction difference of the pairs."""
    if keep and "segment_bound" in keep:
        bound, status, _, _ = table.direction_from(keep["segment_bound"], pairs["xa"], pairs["ya"], pairs["xb"], pairs["yb"])
    else:
        bound, status, _, _ = table.direction_bound(pairs["xa"], pairs["ya"], pairs["xb"], pairs["yb"])
    has = status == T.OK
    with np.errstate(invalid="ignore", divide="ignore"):
        above = has & (pairs["ddir"] > bound)
        ratio = np.where(has & (bound > 0), pairs["ddir"] / bound, 0.0)
    n = int(has.sum())
    med = lambda s: float(np.median(bound[has & (pairs["sep"] == s)])) if (has & (pairs["sep"] == s)).any() else None
    return dict(pairs=int(len(has)), pairs_with_bound=n, pairs_above=int(above.sum()), upper95=upper95(int(above.sum()), n),
                largest_truth_over_bound=float(ratio.max()) if n else 0.0,
                bound_median_rad_at_100m=med(100.0), bound_median_rad_at_1km=med(1000.0))


POLYGON_CLASSES = ("compact", "long_thin", "many_cells")


def _polygon_shapes(rng, m, kind, cell_m, shrink):
    """m polygons around the origin: lists of (n, 2) offsets in metres, and their sizes."""
    n = rng.integers(3 if kind != "long_thin" else 4, 13, m)
    rot = rng.uniform(0, 2 * np.pi, m)
    if kind == "compact":
        size = 10 ** rng.uniform(np.log10(5.0), 3.0, m)                     # radius 5 m to 1 km
    elif kind == "long_thin":
        size = 10 ** rng.uniform(2.0, np.log10(20_000.0), m) * shrink       # length 100 m to 20 km
    else:
        size = np.minimum(rng.uniform(5.0, 15.0, m) * cell_m, 20_000.0) * shrink   # radius of 5 to 15 cells
    out = []
    for k in range(m):
        t = np.sort(rng.uniform(0, 2 * np.pi, n[k]))
        if kind == "long_thin":
            width = size[k] / rng.uniform(20.0, 200.0)
            x, y = 0.5 * size[k] * np.cos(t), 0.5 * width * np.sin(t)
        else:
            r = size[k] * rng.uniform(0.4, 1.0, n[k])
            x, y = r * np.cos(t), r * np.sin(t)
        c, s_ = np.cos(rot[k]), np.sin(rot[k])
        out.append(np.column_stack([c * x - s_ * y, s_ * x + c * y]))
    return out, size


def make_polygons(table, coarse, ref, n_per_class=10_000, seed_name=None):
    """Polygons of 3 to 12 vertices with every vertex in the validated area, in three classes: compact
    (radius 5 m to 1 km), long and thin (100 m to 20 km long, 20 to 200 times longer than wide) and
    spanning many cells (radius of 5 to 15 cells, at most 20 km). Where the validated area is too small
    for a class, the sizes of that class are halved until polygons fit; the sizes reached are recorded."""
    name = seed_name or table.header["table_version"]
    polys, kinds, sizes = [], [], []
    info = {}
    for ci, kind in enumerate(POLYGON_CLASSES):
        rng = np.random.default_rng(_seed(name, 3, ci))
        got, shrink, drawn, tries = [], 1.0, 0, 0
        while len(got) < n_per_class:
            m = 2 * n_per_class
            shapes, size = _polygon_shapes(rng, m, kind, table.cell_m, shrink)
            cx, cy, _, _ = _points_in_valid_cells(table, rng, m)
            verts = [sh + np.array([cx[k], cy[k]]) for k, sh in enumerate(shapes)]
            allv = np.concatenate(verts)
            ok_v = table.point_status(allv[:, 0], allv[:, 1]) == T.OK
            ends = np.cumsum([len(v) for v in verts])
            starts = ends - np.array([len(v) for v in verts])
            keep = [k for k in range(m) if ok_v[starts[k]:ends[k]].all()]
            drawn += m
            tries += 1
            got += [(verts[k], float(size[k])) for k in keep]
            if len(keep) < 0.02 * m and kind != "compact" and shrink > 1e-3:
                shrink *= 0.5                                            # the area is too small for this size
            if tries > 400:
                break
        got = got[:n_per_class]
        polys += [g[0] for g in got]
        kinds += [kind] * len(got)
        sizes += [g[1] for g in got]
        info[kind] = dict(polygons=len(got), drawn=drawn, size_factor=shrink,
                          size_median_m=float(np.median([g[1] for g in got])) if got else None)
    # the truth: areas of the transformed vertex polygons, from coordinates relative to the first vertex
    allv = np.concatenate(polys)
    rE, rN = sorted_apply(ref.apply, allv[:, 0].copy(), allv[:, 1].copy())
    cE, cN = coarse.apply(allv[:, 0].copy(), allv[:, 1].copy())
    ends = np.cumsum([len(v) for v in polys])
    starts = ends - np.array([len(v) for v in polys])
    darea = np.empty(len(polys))

    def signed(x, y):
        x, y = x - x[0], y - y[0]
        return 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)

    for k in range(len(polys)):
        sl = slice(starts[k], ends[k])
        darea[k] = signed(cE[sl], cN[sl]) - signed(rE[sl], rN[sl])
    return dict(polygons=polys, kind=np.array(kinds), size=np.array(sizes), darea=darea), info


def check_polygons(table, figs, info) -> dict:
    bound, status, _, area = table.area_bounds(figs["polygons"])
    has = (status == T.OK) & np.isfinite(figs["darea"])
    da = np.abs(figs["darea"])
    with np.errstate(invalid="ignore", divide="ignore"):
        above = has & (da > bound)
        ratio = np.where(has & (bound > 0), da / bound, 0.0)
    n = int(has.sum())
    per = {}
    for kind in POLYGON_CLASSES:
        m = has & (figs["kind"] == kind)
        with np.errstate(invalid="ignore", divide="ignore"):
            per[kind] = dict(info[kind], with_bound=int(m.sum()),
                             bound_over_area_median_ppm=float(np.median(bound[m] / area[m]) * 1e6) if m.any() else None,
                             truth_over_area_median_ppm=float(np.median(da[m] / area[m]) * 1e6) if m.any() else None,
                             largest_truth_over_bound=float(ratio[m].max()) if m.any() else None)
    vcount = np.array([len(p) for p in figs["polygons"]])
    return dict(figures=int(len(da)), figures_with_bound=n, figures_above=int(above.sum()), upper95=upper95(int(above.sum()), n),
                figures_without_bound=dict(segment_leaves_table=int((status == T.LEAVES_TABLE).sum()),
                                           cell_without_rate=int((status == T.CELL_WITHOUT_RATE).sum()),
                                           truth_not_finite=int((~np.isfinite(figs["darea"])).sum())),
                largest_truth_over_bound=float(ratio.max()) if n else 0.0,
                vertices=dict(least=int(vcount.min()), most=int(vcount.max())), by_class=per)


def passed(pair_result, point_result, direction_result=None, area_result=None) -> bool:
    ok = pair_result["pairs_above"] == 0 and pair_result["vector_changes_above"] == 0 and point_result["flags_after_noise_rule"] == 0
    if direction_result is not None:
        ok = ok and direction_result["pairs_above"] == 0
    if area_result is not None:
        ok = ok and area_result["figures_above"] == 0
    return ok
