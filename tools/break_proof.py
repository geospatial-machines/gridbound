"""Try to break the argument behind a table whose margin is interval-checked (docs/PROOF.md, section 7).

    python tools/break_proof.py TABLE.gbt --grids /folder/with/the/grid/files [--cells 300] [--out result.json]

Nothing here is part of the proof. Each check compares a number the proof claims is an upper bound with a
value measured through PROJ itself or through the formulas at single points, in the places where the bound
has least room. Any check above 1 would be a counter-example.

1. Constants of blocks. In random blocks and in the blocks of the worst cells, the derivatives of the
   formulas at random points (exact, at a point) against the block's constants.
2. Formulas against PROJ. Second and third differences of PROJ's own projections and Helmert chain against
   the derivatives of the formulas at the same points.
3. Cells. In the cells with the largest rate, the largest margin, the least room, and in random cells: a
   17 x 17 lattice through PROJ. Second differences of the difference field and of the position against the
   bounds N; the gradient of the interpolation remainder against a and b; the local rate against the rate of
   the table. In a file with several grids a cell can be shared: a neighbouring grid holds a strip of it, or a
   sub-grid covers part of it. The proof claims the rate of a cell where the cell's own grid is the one PROJ
   applies, and a path that reaches another grid pays the table's charge for the jump. So in a shared cell
   only the local rate is measured, on the part that is the cell's own; what the same measure gives across the
   line where the grid changes is reported apart, as information, and is no counter-example.
4. Pairs. Short pairs with both ends in those cells, and pairs between neighbouring cells among them,
   against the bound the table gives.
"""
import argparse
import json
import math
import os
import sys
import warnings

import numpy as np

os.environ.setdefault("PROJ_NETWORK", "OFF")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("table")
    ap.add_argument("--grids", required=True)
    ap.add_argument("--cells", type=int, default=300)
    ap.add_argument("--out")
    ap.add_argument("--seed", type=int, default=20261222)
    a = ap.parse_args(argv)
    import pyproj
    pyproj.datadir.append_data_dir(a.grids)
    pyproj.network.set_network_enabled(False)
    warnings.simplefilter("ignore")
    from pyproj import Transformer
    from pyproj.enums import TransformDirection
    from gridbound import _proof as PF, _table as T
    from gridbound._grid import GridFile
    from gridbound._proof import Jet, iv, mp

    t = T.Table(a.table)
    h = t.header
    if h["margin"].get("status") != "interval-checked constants" or h.get("inverse"):
        print("this table has no interval-checked margin")
        return 2
    rng = np.random.default_rng(a.seed)
    GF = GridFile(os.path.join(a.grids, h["reference"]["grid"]["name"]))
    parts = PF.coarse_parts(h["operation"]["pipeline"])
    F = PF.Formulas(*parts)
    M = PF.Margin(F, block_deg=h["margin"]["block_deg"], eps_node=h["margin"]["eps_node_m"])
    to_geo = Transformer.from_pipeline(h["to_geo"])
    coarse = Transformer.from_pipeline(h["operation"]["pipeline"])
    ref = Transformer.from_pipeline(h["reference"]["pipeline"])
    rad = math.pi / 180

    def proj_fields(lon, lat):
        """Through PROJ: source position, coarse result, reference result at geographic points (degrees)."""
        x, y = to_geo.transform(lon, lat, direction=TransformDirection.INVERSE, errcheck=False)
        cE, cN = coarse.transform(x, y, errcheck=False)
        rE, rN = ref.transform(x, y, errcheck=False)
        return tuple(np.asarray(v, dtype=float) for v in (x, y, cE, cN, rE, rN))

    out = dict(table=h["table_version"], operation=h["operation"]["name"], checks={})

    # the cells to attack, per grid: largest rate, least room between corner rate and table rate, random
    cells = []
    for gi, g in enumerate(t.grids):
        if g.nx == 0 or not g.valid.any():
            continue
        G = GF.grids[gi]
        rate = np.where(g.valid, g.rate, np.nan)
        jj, ii = np.nonzero(g.valid & np.isfinite(g.rate))
        if len(jj) == 0:
            continue
        order = np.argsort(-rate[jj, ii])
        pick = set(order[:a.cells // 3].tolist()) | set(rng.choice(len(jj), size=min(len(jj), a.cells // 3), replace=False).tolist())
        # largest interval-checked a over sigma: where the margin matters most (sampled, then the largest)
        samp = rng.choice(len(jj), size=min(len(jj), 20 * a.cells), replace=False)
        a_s = np.array([M.cell_ab(G, g.i0 + int(ii[q]), g.j0 + int(jj[q]), 1, 1)[0][0, 0] for q in samp[:4 * a.cells]])
        pick |= set(samp[:4 * a.cells][np.argsort(-a_s)[:a.cells // 3]].tolist())
        cells += [(gi, int(jj[q]), int(ii[q])) for q in sorted(pick)]
    out["cells"] = len(cells)

    def at_point(lam, phi, pad):
        """Norms of the derivatives of the formulas at one point (radians)."""
        jl, jp = Jet.var(iv.mpf(lam), 0), Jet.var(iv.mpf(phi), 1)
        px, py = F.P(jl, jp)
        hl, hp = F.H(jl, jp, Jet.const(1), iv.mpf(lam))
        dl = Jet(dict(hl.c)); dl.c[(1, 0, 0)] = dl.c[(1, 0, 0)] - 1
        dp = Jet(dict(hp.c)); dp.c[(0, 1, 0)] = dp.c[(0, 1, 0)] - 1
        k1, k2, _ = PF.norms(dl, dp)
        ql, qp = Jet.var(iv.mpf(lam + pad[0]), 0), Jet.var(iv.mpf(phi + pad[1]), 1)
        qx, qy = F.Q(ql, qp)
        _, m2q, m3q = PF.norms(qx, qy)
        mid = lambda x: float(mp.mpf(x.mid))
        return dict(M2_P=PF.norms(px, py)[1], k1=k1, k2=k2, M1_Q=PF._op_norm(qx, qy), M2_Q=m2q, M3_Q=m3q,
                    h=math.hypot(mid(hl.c[(0, 0, 0)]) - lam, mid(hp.c[(0, 0, 0)]) - phi),
                    jac=(mid(dl.c[(1, 0, 0)]), mid(dl.c[(0, 1, 0)]), mid(dp.c[(1, 0, 0)]), mid(dp.c[(0, 1, 0)])),
                    hvec=(mid(hl.c[(0, 0, 0)]) - lam, mid(hp.c[(0, 0, 0)]) - phi))

    # 1. constants of blocks
    worst = {k: 0.0 for k in ("M2_P", "k1", "k2", "M1_Q", "M2_Q", "M3_Q", "h_max", "centre_h", "centre_jac")}
    n_pts = 0
    for gi, j, i in [cells[q] for q in rng.choice(len(cells), size=min(len(cells), 60), replace=False)]:
        G, g = GF.grids[gi], t.grids[gi]
        _, _, det = M.cell_ab(G, g.i0 + i, g.j0 + j, 1, 1, detail=True)
        K = {k: float(v[0, 0]) for k, v in det["K"].items()}
        kx, ky = max(1, int(M.block_deg / G.dlon + 1e-9)), max(1, int(M.block_deg / G.dlat + 1e-9))
        bi, bj = (g.i0 + i) // kx, (g.j0 + j) // ky
        l0, l1 = (G.west + bi * kx * G.dlon) * rad, (G.west + min(G.nx - 1, (bi + 1) * kx) * G.dlon) * rad
        p0, p1 = (G.south + bj * ky * G.dlat) * rad, (G.south + min(G.ny - 1, (bj + 1) * ky) * G.dlat) * rad
        key = (G.index, int(bi), int(bj))
        blk = F.block((l0 - 1e-12, l1 + 1e-12, p0 - 1e-12, p1 + 1e-12), 0.0)
        for _ in range(12):
            u, v = rng.random(2)
            if _ < 4:                                       # the corners first
                u, v = float(_ % 2), float(_ // 2)
            lam, phi = l0 + u * (l1 - l0), p0 + v * (p1 - p0)
            # Q is used at points moved by the Helmert chain or by the shift: both at most h_max + the largest shift
            ang = rng.uniform(0, 2 * math.pi)
            reach = blk["h_max"] * rng.random()
            pt = at_point(lam, phi, (reach * math.cos(ang), reach * math.sin(ang)))
            for k in ("M2_P", "k1", "k2", "M1_Q", "M2_Q", "M3_Q"):
                worst[k] = max(worst[k], pt[k] / K[k])
            worst["h_max"] = max(worst["h_max"], pt["h"] / blk["h_max"])
            dh = math.hypot(pt["hvec"][0] - K["hc0"], pt["hvec"][1] - K["hc1"])
            worst["centre_h"] = max(worst["centre_h"], dh / (K["k1"] * K["half"] + K["hc_rad"]))
            dj = math.sqrt(sum((x - K[n]) ** 2 for x, n in zip(pt["jac"], ("j00", "j01", "j10", "j11"))))
            worst["centre_jac"] = max(worst["centre_jac"], dj / (K["k2"] * K["half"] + K["jc_rad"]))
            n_pts += 1
    out["checks"]["1_block_constants"] = dict(points=n_pts, largest_value_over_bound=worst)

    # 2. the formulas against PROJ, by differences of PROJ's own results
    def fd(fn, lon, lat, hh):
        """Second derivatives (three) and one third derivative of fn at a point, by central differences."""
        f = lambda dl, dp: np.array(fn(lon + dl, lat + dp))
        f0 = f(0, 0)
        d2 = [(f(hh, 0) - 2 * f0 + f(-hh, 0)) / hh ** 2, (f(hh, hh) - f(hh, -hh) - f(-hh, hh) + f(-hh, -hh)) / (4 * hh * hh),
              (f(0, hh) - 2 * f0 + f(0, -hh)) / hh ** 2]
        d3 = (f(2 * hh, 0) - 2 * f(hh, 0) + 2 * f(-hh, 0) - f(-2 * hh, 0)) / (2 * hh ** 3)
        return d2, d3
    src_fwd = lambda lon, lat: to_geo.transform(lon, lat, direction=TransformDirection.INVERSE, errcheck=False)
    tgt = Transformer.from_pipeline("+proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad +step " +
                                    " ".join("+" + x for x in parts[2].split()))
    tgt_fwd = lambda lon, lat: tgt.transform(lon, lat, errcheck=False)
    rel = dict(P_second=0.0, Q_second=0.0, Q_third=0.0)
    for gi, j, i in [cells[q] for q in rng.choice(len(cells), size=min(len(cells), 40), replace=False)]:
        G, g = GF.grids[gi], t.grids[gi]
        lon, lat = G.west + (g.i0 + i + 0.5) * G.dlon, G.south + (g.j0 + j + 0.5) * G.dlat
        jl, jp = Jet.var(iv.mpf(lon) * iv.pi / 180, 0), Jet.var(iv.mpf(lat) * iv.pi / 180, 1)
        mid = lambda x: float(mp.mpf(x.mid))
        hh = 0.02                                           # degrees
        for name, fn, jets in (("P", src_fwd, F.P(jl, jp)), ("Q", tgt_fwd, F.Q(jl, jp))):
            d2, d3 = fd(fn, lon, lat, hh)
            mine2 = [np.array([2 * mid(jets[0].c[(2, 0, 0)]), 2 * mid(jets[1].c[(2, 0, 0)])]) * rad ** 2,
                     np.array([mid(jets[0].c[(1, 1, 0)]), mid(jets[1].c[(1, 1, 0)])]) * rad ** 2,
                     np.array([2 * mid(jets[0].c[(0, 2, 0)]), 2 * mid(jets[1].c[(0, 2, 0)])]) * rad ** 2]
            scale = max(np.abs(np.concatenate(mine2)).max(), 1e-12)
            rel[name + "_second"] = max(rel[name + "_second"], max(np.abs(x - y).max() for x, y in zip(d2, mine2)) / scale)
            if name == "Q":
                mine3 = np.array([6 * mid(jets[0].c[(3, 0, 0)]), 6 * mid(jets[1].c[(3, 0, 0)])]) * rad ** 3
                rel["Q_third"] = max(rel["Q_third"], np.abs(d3 - mine3).max() / max(np.abs(mine3).max(), 1e-12))
    out["checks"]["2_formulas_against_proj"] = dict(note="largest relative difference between the derivatives of the formulas and "
                                                         "differences of PROJ's results over 0.02 degrees", **rel)

    # 3. the cells, on a 17 x 17 lattice through PROJ
    n = 16
    res = dict(D_second=0.0, p_second=0.0, grad_remainder_D=0.0, grad_remainder_p=0.0, rate=0.0)
    noise_d, noise_p = 4e-9, 4e-9                            # metres: what PROJ's last digits can add to a difference
    w = 4                                                    # stencil for second differences, in lattice steps
    worst_cell = None
    whole, shared, across, worst_across = 0, 0, 0.0, None
    for gi, j, i in cells:
        G, g = GF.grids[gi], t.grids[gi]
        lon = G.west + (g.i0 + i + np.arange(n + 1) / n) * G.dlon
        lat = G.south + (g.j0 + j + np.arange(n + 1) / n) * G.dlat
        LO, LA = np.meshgrid(lon, lat)
        x, y, cE, cN, rE, rN = (v.reshape(LO.shape) for v in proj_fields(LO.ravel(), LA.ravel()))
        if not (np.isfinite(cE).all() and np.isfinite(rE).all()):
            continue
        D = np.stack([cE - rE, cN - rN])
        p = np.stack([x, y])
        own = np.asarray(t.active(LO.ravel(), LA.ravel())).reshape(LO.shape) == gi     # where PROJ applies this cell's own grid
        is_whole = bool(own.all())
        whole, shared = whole + is_whole, shared + (not is_whole)
        a_, b_, det = M.cell_ab(G, g.i0 + i, g.j0 + j, 1, 1, detail=True)
        a_, b_ = float(a_[0, 0]), float(b_[0, 0])
        N = {k: float(det[k][0, 0]) for k in ("Nxx", "Nyy", "Nxy", "Pxx", "Pyy", "Pxy")}
        hstep = w / n

        def second(Fd, twist):
            xx = np.hypot(*(Fd[:, :, 2 * w:] - 2 * Fd[:, :, w:-w] + Fd[:, :, :-2 * w])) / hstep ** 2
            yy = np.hypot(*(Fd[:, 2 * w:, :] - 2 * Fd[:, w:-w, :] + Fd[:, :-2 * w, :])) / hstep ** 2
            xy = Fd[:, w:, w:] - Fd[:, w:, :-w] - Fd[:, :-w, w:] + Fd[:, :-w, :-w]
            xy = np.hypot(*(xy / hstep ** 2 - twist[:, None, None]))
            return xx.max(), yy.max(), xy.max()
        # the twist the proof removes is some constant vector; the best constant for the measured values is fair
        txy = (D[:, w:, w:] - D[:, w:, :-w] - D[:, :-w, w:] + D[:, :-w, :-w]) / hstep ** 2
        tw = txy.reshape(2, -1).mean(axis=1)
        if is_whole:                                         # stencils and corners of a shared cell would mix two grids
            dxx, dyy, dxy = second(D, tw)
            pxx, pyy, pxy = second(p, np.zeros(2))
            nz = 4 * noise_d / hstep ** 2
            # the proof bounds the mixed derivative less a constant by Nxy; a mean removes at most twice that
            res["D_second"] = max(res["D_second"], (dxx - nz) / N["Nxx"], (dyy - nz) / N["Nyy"], (dxy - nz) / (2 * N["Nxy"]))
            res["p_second"] = max(res["p_second"], (pxx - nz) / N["Pxx"], (pyy - nz) / N["Pyy"], (pxy - nz) / N["Pxy"])

        def grad_rem(Fd):
            f00, f10, f01, f11 = Fd[:, 0, 0], Fd[:, 0, -1], Fd[:, -1, 0], Fd[:, -1, -1]
            xi, eta = np.meshgrid(np.arange(n + 1) / n, np.arange(n + 1) / n)
            B = (f00[:, None, None] * (1 - xi) * (1 - eta) + f10[:, None, None] * xi * (1 - eta) +
                 f01[:, None, None] * (1 - xi) * eta + f11[:, None, None] * xi * eta)
            Rm = Fd - B
            gx = (Rm[:, :, 2:] - Rm[:, :, :-2]) * (n / 2)
            gy = (Rm[:, 2:, :] - Rm[:, :-2, :]) * (n / 2)
            return np.sqrt((gx[:, 1:-1, :] ** 2).sum(axis=0) + (gy[:, :, 1:-1] ** 2).sum(axis=0)).max()
        if is_whole:
            res["grad_remainder_D"] = max(res["grad_remainder_D"], (grad_rem(D) - noise_d * n * 2) / a_)
            res["grad_remainder_p"] = max(res["grad_remainder_p"], (grad_rem(p) - noise_p * n * 2) / b_)
        # the local rate, by differences over one lattice step in each direction
        A11, A21 = (D[:, :-1, 1:] - D[:, :-1, :-1])
        A12, A22 = (D[:, 1:, :-1] - D[:, :-1, :-1])
        P11, P21 = (p[:, :-1, 1:] - p[:, :-1, :-1])
        P12, P22 = (p[:, 1:, :-1] - p[:, :-1, :-1])
        detP = P11 * P22 - P12 * P21
        i11, i12, i21, i22 = P22 / detP, -P12 / detP, -P21 / detP, P11 / detP
        m11, m12 = A11 * i11 + A12 * i21, A11 * i12 + A12 * i22
        m21, m22 = A21 * i11 + A22 * i21, A21 * i12 + A22 * i22
        f_ = m11 ** 2 + m12 ** 2 + m21 ** 2 + m22 ** 2
        dd = m11 * m22 - m12 * m21
        smax = np.sqrt(0.5 * (f_ + np.sqrt(np.maximum(f_ * f_ - 4 * dd * dd, 0))))
        step_m = math.sqrt(abs(detP).min())
        sq = own[:-1, :-1] & own[:-1, 1:] & own[1:, :-1] & own[1:, 1:]        # lattice squares with all four corners on the own grid
        if sq.any():
            local = (smax[sq].max() - 2 * 1.5 * noise_d / step_m) * 1e6
            r = local / g.rate[j, i]
            if r > res["rate"]:
                res["rate"], worst_cell = float(r), dict(grid=gi, cell=[int(i), int(j)], local_rate_ppm=float(local), table_rate_ppm=float(g.rate[j, i]))
        if (~sq).any():                                      # across the line where the grid changes: not claimed, reported
            r = (smax[~sq].max() - 2 * 1.5 * noise_d / step_m) * 1e6 / g.rate[j, i]
            if r > across:
                across, worst_across = float(r), dict(grid=gi, cell=[int(i), int(j)])
    out["checks"]["3_cells"] = dict(cells=len(cells), lattice=f"{n + 1} x {n + 1}", cells_whole=whole, cells_shared_with_another_grid=shared,
                                    largest_value_over_bound=res, cell_of_largest_rate_ratio=worst_cell,
                                    across_a_change_of_grid=dict(
                                        note="information, no counter-example: the largest apparent rate over one lattice step that spans the "
                                             "line where PROJ changes grids, over the cell's rate; the proof makes no claim there and the "
                                             "table charges the jump (check 4 tests that charge)",
                                        largest_apparent_rate_over_table_rate=across, cell=worst_across))

    # 4. pairs in and between those cells
    xa, ya, xb, yb = [], [], [], []
    per = max(4, 20000 // max(1, len(cells)))
    for gi, j, i in cells:
        G, g = GF.grids[gi], t.grids[gi]
        u = rng.random((per, 4))
        spread = np.where(rng.random(per) < 0.5, 1.0, 2.0)          # inside the cell, or reaching into the neighbours
        lon_a = G.west + (g.i0 + i + u[:, 0]) * G.dlon
        lat_a = G.south + (g.j0 + j + u[:, 1]) * G.dlat
        lon_b = G.west + (g.i0 + i + 0.5 + (u[:, 2] - 0.5) * spread) * G.dlon
        lat_b = G.south + (g.j0 + j + 0.5 + (u[:, 3] - 0.5) * spread) * G.dlat
        fa, fb = src_fwd(lon_a, lat_a), src_fwd(lon_b, lat_b)
        xa.append(fa[0]); ya.append(fa[1]); xb.append(fb[0]); yb.append(fb[1])
    xa, ya, xb, yb = (np.concatenate(v) for v in (xa, ya, xb, yb))
    bound, status, _, length = t.bound(xa, ya, xb, yb)
    ok = status == T.OK
    cA, cB = coarse.transform(xa[ok], ya[ok], errcheck=False), coarse.transform(xb[ok], yb[ok], errcheck=False)
    rA, rB = ref.transform(xa[ok], ya[ok], errcheck=False), ref.transform(xb[ok], yb[ok], errcheck=False)
    dvec = np.hypot((np.asarray(cB[0]) - cA[0]) - (np.asarray(rB[0]) - rA[0]), (np.asarray(cB[1]) - cA[1]) - (np.asarray(rB[1]) - rA[1]))
    ratio = dvec / bound[ok]
    out["checks"]["4_pairs"] = dict(pairs=int(ok.sum()), without_a_bound=int((~ok).sum()), above=int((ratio > 1).sum()),
                                    largest_truth_over_bound=float(np.nanmax(ratio)) if ok.any() else None,
                                    note="truth = change of the vector between the points (coarse minus grid), which the bound covers")
    flat = [v for c in out["checks"].values() for v in (c.get("largest_value_over_bound") or {}).values()]
    flat.append(out["checks"]["4_pairs"]["largest_truth_over_bound"] or 0.0)
    out["largest_of_all"] = float(max(flat))
    out["broken"] = bool(max(flat) > 1.0)
    text = json.dumps(out, indent=1)
    if a.out:
        with open(a.out, "w", encoding="utf-8", newline="\n") as f:
            f.write(text + "\n")
    print(text)
    return 1 if out["broken"] else 0


if __name__ == "__main__":
    sys.exit(main())
