"""How far PROJ's inverse projection is from the exact inverse, per table (docs/PROOF.md, assumption A5).

    python tools/inverse_check.py [--tables DIR ...] [--points 400] [--jobs 4] [--only KEY ...] [--out docs/proof]

The argument of docs/PROOF.md is about the exact inverse of the source projection. PROJ's inverse is a
truncated series or an iteration stopped at a tolerance. Both operations of a table start with the same
inverse step, so PROJ takes a point x of the source system for the point P(I(x)), where I is PROJ's inverse
and P the exact projection. This tool measures |P(I(x)) - x| at random points of the validated cells of every
table with an interval-checked margin: PROJ's inverse in double precision, then the projection formula of
gridbound/_proof.py in 40-digit arithmetic. It is a measurement at points, not a bound over the area.

A segment gains at most the largest rate of the table times that distance at each end. The tool writes
docs/proof/INVERSE.md and inverse.json with, per table: the projection method, the largest distance, what it
can add to a segment, and the floating-point allowance of the table that has to cover it. Nothing here
changes a table.
"""
import argparse
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

HOW = {   # the inverse as PROJ 9.8.1 computes it, read in its source
    "tmerc": "tmerc.cpp, the Poder-Engsager algorithm: the series back from the rectifying to the conformal latitude, sixth order in the third flattening, then closed formulas",
    "utm": "as the transverse Mercator (tmerc.cpp): a series of sixth order, then closed formulas",
    "lcc": "lcc.cpp: closed formulas, and the latitude from the isometric latitude by iteration (pj_phi2)",
    "sterea": "sterea.cpp on gauss.cpp: closed formulas, and the latitude on the ellipsoid by iteration, stopped below 1e-14 rad or after 20 steps",
    "somerc": "somerc.cpp: closed formulas, and the latitude by iteration, stopped below 1e-10 rad or after 6 steps",
    "nzmg": "nzmg.cpp: Newton's iteration on the complex polynomial, stopped below 1e-10, then a series of nine terms for the latitude",
}


def one(job):
    path, points, seed = job
    sys.path.insert(0, str(ROOT / "src"))
    from gridbound import _proof as PF
    from gridbound import _table as T
    from gridbound._proof import Jet, iv, mp
    t = T.Table(path)
    h = t.header
    src_step, _, _ = PF.coarse_parts(h["operation"]["pipeline"])
    P = PF.make_projection(src_step)
    rng = np.random.default_rng(seed)
    lon, lat = [], []
    cells = [(g, *np.nonzero(g.valid)) for g in t.grids if g.nx and g.valid.any()]
    total = sum(len(j) for _, j, _ in cells)
    for g, j, i in cells:
        m = max(1, int(round(points * len(j) / total)))
        q = rng.integers(0, len(j), m)
        lon.append(g.west + (g.i0 + i[q] + rng.uniform(0, 1, m)) * g.dlon)
        lat.append(g.south + (g.j0 + j[q] + rng.uniform(0, 1, m)) * g.dlat)
    lon, lat = np.concatenate(lon), np.concatenate(lat)
    x, y = t.from_geo(lon, lat)                             # points of the source system, as a user would give them
    l2, p2 = t.to_geo(x, y)                                 # PROJ's inverse of them, degrees
    worst = 0.0
    n = 0
    for xi, yi, li, pi_ in zip(x, y, l2, p2):
        if not (np.isfinite(xi) and np.isfinite(li)):
            continue
        X, Y = P(Jet.const(iv.mpf(float(li)) * iv.pi / 180), Jet.const(iv.mpf(float(pi_)) * iv.pi / 180))
        dx = mp.mpf(X.c[(0, 0, 0)].mid) - mp.mpf(float(xi))
        dy = mp.mpf(Y.c[(0, 0, 0)].mid) - mp.mpf(float(yi))
        worst = max(worst, float(mp.sqrt(dx * dx + dy * dy)))
        n += 1
    rate = h["information"]["largest_rate_ppm"]
    return dict(table=h["table_version"], key=h["key"], method=PF.parse_step(src_step)["proj"], source_crs=h["source_crs"], points=n,
                largest_distance_m=worst, largest_rate_ppm=rate, adds_to_a_segment_m=2.0 * rate * 1e-6 * worst, allowance_m=h["eps_fp_m"])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tables", action="append", default=[])
    ap.add_argument("--points", type=int, default=400)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--out", default=str(ROOT / "docs" / "proof"))
    a = ap.parse_args(argv)
    sys.path.insert(0, str(ROOT / "src"))
    from gridbound import _table as T
    folders = [Path(p) for p in a.tables] or [ROOT / "src" / "gridbound" / "tables", ROOT / "tables-local", ROOT / "tables-pending"]
    jobs = []
    for folder in folders:
        for f in sorted(folder.glob("*.gbt")) if folder.is_dir() else []:
            h = T.read_header(f)
            if h["variant"] == "full" and T.check_kind(h, f) == T.KIND_INTERVAL and not (a.only and h["key"] not in a.only):
                jobs.append((str(f), a.points, 20261222))
    rows = []
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for k, r in enumerate(ex.map(one, jobs), 1):
            rows.append(r)
            print(f"table {k} of {len(jobs)}: {r['table']}  {r['largest_distance_m']:.3g} m", flush=True)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    json.dump(dict(points_per_table=a.points, tables=rows), open(out / "inverse.json", "w", encoding="utf-8", newline="\n"), indent=1)
    by = {}
    for r in rows:
        by.setdefault(r["method"], []).append(r)
    L = ["# PROJ's inverse projection against the exact inverse", "",
         "Generated by `python tools/inverse_check.py`. Do not edit. docs/PROOF.md, section 1 and assumption A5, says what this is for.", "",
         f"For every table with an interval-checked margin, at about {a.points} random points `x` of its validated cells: the distance "
         "`|P(I(x)) − x|` in the source system, with `I` PROJ's inverse projection (double precision) and `P` the exact projection formula "
         "(40-digit arithmetic). PROJ takes the point `x` for the point `P(I(x))`, in the coarse operation and in the grid operation alike, "
         "so a segment gains at most the rate times this distance at each end. **These are measurements at points, not bounds over the area.** "
         "The longitude and latitude PROJ returns are doubles in degrees, which by itself is about 3e-9 m.", "",
         "## By projection method", "",
         "| Method of the source system | How PROJ inverts it | Tables | Largest distance (m) | Most it adds to a segment (m) | Smallest allowance among them (m) |",
         "|---|---|---|---|---|---|"]
    for m, rs in sorted(by.items(), key=lambda kv: -max(r["largest_distance_m"] for r in kv[1])):
        L.append(f"| `{m}` | {HOW.get(m, '')} | {len(rs)} | {max(r['largest_distance_m'] for r in rs):.2g} | "
                 f"{max(r['adds_to_a_segment_m'] for r in rs):.2g} | {min(r['allowance_m'] for r in rs):g} |")
    worst = max(rows, key=lambda r: r["adds_to_a_segment_m"] / r["allowance_m"])
    over = [r for r in rows if r["adds_to_a_segment_m"] > r["allowance_m"]]
    L += ["", f"**Over all {len(rows)} tables:** the most a segment gains is {worst['adds_to_a_segment_m']:.2g} m "
              f"(`{worst['table']}`), {100 * worst['adds_to_a_segment_m'] / worst['allowance_m']:.0f}% of that table's allowance of "
              f"{worst['allowance_m']:g} m. Tables where it exceeds the allowance: {len(over)}.", "",
          "## Per table", "",
          "| Table | Source system | Method | Points | Largest distance (m) | Largest rate (ppm) | Most it adds to a segment (m) | Allowance (m) |",
          "|---|---|---|---|---|---|---|---|"]
    for r in sorted(rows, key=lambda r: r["table"]):
        L.append(f"| `{r['table']}` | {r['source_crs']} | `{r['method']}` | {r['points']} | {r['largest_distance_m']:.2g} | "
                 f"{r['largest_rate_ppm']:.4g} | {r['adds_to_a_segment_m']:.2g} | {r['allowance_m']:g} |")
    (out / "INVERSE.md").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    print(f"{len(rows)} tables; most added to a segment {worst['adds_to_a_segment_m']:.3g} m ({worst['table']}); above the allowance: {len(over)}")
    return 1 if over else 0


if __name__ == "__main__":
    sys.exit(main())
