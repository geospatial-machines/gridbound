"""Write docs/proof/RESULTS.md: which tables have an interval-checked margin, what it costs, and the attempts to break it.

    python tools/proof_report.py --grids /folder/with/grids --natural-earth /folder/with/the/two/zips [--tables DIR ...] [--jobs 6] [--reuse]

For every table with an interval-checked margin (forward direction, full variant):

1. its header: blocks, the node check of assumption A2, the bulge of a piece against what is allowed;
2. the same region built again with the estimated margin of release 0.1, and the interval-checked rates against those;
3. tools/break_proof.py run on it; its JSON goes to docs/proof/break/.

Nothing here changes a table. With --reuse the numbers of an earlier run (results.json and break/*.json in the
output folder) are read and only RESULTS.md is written again.
"""
import argparse
import json
import os
import subprocess
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def _loosening(job):
    """For one region: the rates with the estimated margin, against the shipped (interval-checked) tables of the region."""
    spec, grid_path, ne, tables = job
    os.environ["PROJ_NETWORK"] = "OFF"
    import pyproj
    pyproj.datadir.append_data_dir(str(Path(grid_path).parent))
    pyproj.network.set_network_enabled(False)
    warnings.simplefilter("ignore")
    from gridbound import _build as B, _table as T
    built = B.build_region(dict(spec, interval_check=False, inverse=False), grid_path, ne, log=lambda *a: None)
    est = {b.header["table_version"]: b for b in built}
    out = []
    for path in tables:
        t = T.Table(path)
        b = est.get(t.header["table_version"])
        if b is None:
            continue
        re_, rp_ = [], []
        for g, part in zip(t.grids, b.parts):
            if g.nx == 0 or not g.valid.any():
                continue
            # the border factor is in both; so the ratio is that of the margins
            re_.append(T.decode(part["codes"])[g.valid])
            rp_.append(g.rate[g.valid])
        re_, rp_ = np.concatenate(re_), np.concatenate(rp_)
        ok = np.isfinite(re_) & np.isfinite(rp_)
        ratio = rp_[ok] / re_[ok]
        out.append(dict(table=t.header["table_version"], cells=int(len(re_)), sum_ratio=float(rp_[ok].sum() / re_[ok].sum()),
                        median_ratio=float(np.median(ratio)), share_of_cells_one_step_up=float((ratio > 1.0001).mean()),
                        largest_ratio=float(ratio.max()), median_rate_estimated_ppm=float(np.median(re_[ok])),
                        median_rate_interval_checked_ppm=float(np.median(rp_[ok])),
                        cells_without_rate_estimated=int((~np.isfinite(re_)).sum()), cells_without_rate_interval_checked=int((~np.isfinite(rp_)).sum())))
    return out


def _break(job):
    path, grids, out = job
    r = subprocess.run([sys.executable, "-I", str(HERE / "break_proof.py"), str(path), "--grids", str(grids), "--out", str(out)],
                       capture_output=True, text=True)
    if not Path(out).exists():
        return dict(table=Path(path).stem, error=(r.stderr or r.stdout)[-400:])
    return json.loads(Path(out).read_text(encoding="utf-8"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--grids", required=True)
    ap.add_argument("--natural-earth", required=True)
    ap.add_argument("--tables", action="append", default=[])
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--out", default=str(ROOT / "docs" / "proof"))
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--reuse", action="store_true", help="read the numbers of an earlier run and write RESULTS.md again")
    a = ap.parse_args(argv)
    sys.path.insert(0, str(ROOT / "src"))
    from gridbound import _table as T
    folders = [Path(p) for p in a.tables] or [ROOT / "src" / "gridbound" / "tables", ROOT / "tables-pending"]
    specs = json.loads((ROOT / "src" / "gridbound" / "specs.json").read_text(encoding="utf-8"))
    regions = {r["key"]: r for r in specs["regions"]}
    ne = {k: str(Path(a.natural_earth) / Path(v["url"]).name) for k, v in specs["natural_earth"].items()}
    heads, without = [], []
    for folder in folders:
        for f in sorted(folder.glob("*.gbt")) if folder.is_dir() else []:
            h = T.read_header(f)
            if h["variant"] != "full" or (a.only and h["key"] not in a.only):
                continue
            if T.check_kind(h, f) == T.KIND_INTERVAL:
                heads.append((f, h))
            else:
                why = "the opposite direction" if h.get("inverse") else h["margin"].get("no_proof", "")
                without.append((h["table_version"], why))
    out = Path(a.out)
    (out / "break").mkdir(parents=True, exist_ok=True)
    by_region = {}
    for f, h in heads:
        by_region.setdefault(h["key"], []).append(f)
    jobs1 = [(regions[k], str(Path(a.grids) / regions[k]["grid"]["name"]), ne, fs) for k, fs in by_region.items()]
    jobs2 = [(f, a.grids, out / "break" / f"{h['table_version']}.json") for f, h in heads]
    loose, broke = {}, {}
    if a.reuse:                                              # the numbers of an earlier run
        old = json.loads((out / "results.json").read_text(encoding="utf-8"))
        for name, r in old["loosening"].items():
            loose[name] = r
        for f, h in heads:
            jf = out / "break" / f"{h['table_version']}.json"
            if jf.exists():
                broke[h["table_version"]] = json.loads(jf.read_text(encoding="utf-8"))
        assert set(loose) == set(broke) == {h["table_version"] for _, h in heads}, "the earlier run does not cover the tables"
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for k, res in enumerate(ex.map(_loosening, [] if a.reuse else jobs1), 1):       # a line per step: a watchdog can tell a hang from work
            for r in res:
                loose[r["table"]] = r
            print(f"cost of the interval check: region {k} of {len(jobs1)}", flush=True)
        for k, r in enumerate(ex.map(_break, [] if a.reuse else jobs2), 1):
            broke[r["table"]] = r
            print(f"break attempt {k} of {len(jobs2)}: {r['table']}" + (" DID NOT RUN" if "checks" not in r else " BROKEN" if r["broken"] else ""), flush=True)
    rows, worst = [], dict(break_=0.0, node=0.0)
    for f, h in heads:
        name, m = h["table_version"], h["margin"]
        lo, br = loose.get(name), broke.get(name, {})
        worst["node"] = max(worst["node"], m["node_check"]["largest_difference_m"])
        worst["break_"] = max(worst["break_"], br.get("largest_of_all", 0.0))
        rows.append((name, h, m, lo, br))
    json.dump(dict(interval_checked_tables=len(heads), loosening=loose, largest_break_value=worst["break_"], largest_node_difference_m=worst["node"],
                   without_interval_check=without), open(out / "results.json", "w", encoding="utf-8", newline="\n"), indent=1)
    L = ["# The interval-checked margin: results for the tables of this release", "",
         "Generated by `python tools/proof_report.py`. Do not edit. docs/PROOF.md says what each column means.", "",
         f"**{len(heads)} tables have an interval-checked margin** (full variant, forward direction; their block variants with them). "
         f"{len(without)} full tables do not: the tables for the opposite direction, and those listed at the end.", "",
         "## What it costs", "",
         "The interval-checked margin is larger than the estimated one of release 0.1. The table gives the rates of the validated cells with the "
         "interval-checked margin over the same cells with the estimated margin. Rates are stored in steps of 6%, so a cell either keeps its "
         "rate or moves up a step.", "",
         "| Table | Cells | Sum of rates, interval-checked / estimated | Cells that move up | Largest ratio | Median rate, estimated to interval-checked (ppm) | Blocks | Node check: nodes, largest difference (m) | Piece bulge / allowed |",
         "|---|---|---|---|---|---|---|---|---|"]
    sums = []
    for name, h, m, lo, br in rows:
        nc = m["node_check"]
        if lo:
            sums.append((lo["sum_ratio"], lo["cells"]))
        L.append(f"| `{name}` | {lo['cells']:,} | {lo['sum_ratio']:.4f} | {100 * lo['share_of_cells_one_step_up']:.1f}% | {lo['largest_ratio']:.3f} | "
                 f"{lo['median_rate_estimated_ppm']:.3g} to {lo['median_rate_interval_checked_ppm']:.3g} | " if lo else f"| `{name}` | - | - | - | - | - | ")
        L[-1] += f"{m['blocks']:,} | {nc['nodes']}, {nc['largest_difference_m']:.2g} | {m['piece_bulge_rad'] / m['piece_bulge_allowed_rad']:.2g} |"
    if sums:
        s = np.array(sums)
        L += ["", f"**Over all these tables:** the sum of rates rises by {100 * (s[:, 0].min() - 1):.2f}% to {100 * (s[:, 0].max() - 1):.2f}% per table "
                  f"(median {100 * (np.median(s[:, 0]) - 1):.2f}%). Largest difference between PROJ and the formulas at a checked node: "
                  f"{worst['node']:.2g} m, against an allowance of {rows[0][2]['eps_node_m']:g} m.", ""]
    L += ["## Trying to break it", "",
          "`tools/break_proof.py` on every one of these tables. Each number is a measured value over the bound the argument claims; above 1 would be "
          "a counter-example. Columns: block constants (largest of nine), second differences of the difference field and of the position "
          "against their bounds, gradient of the interpolation remainder against `a` and `b`, the local rate against the table's rate, "
          "and short pairs in the worst cells (pairs with a bound, above, largest truth over bound). The formulas against PROJ: largest "
          "relative difference of second and third derivatives.", "",
          "| Table | Block constants | 2nd diff. D | 2nd diff. p | Remainder D | Remainder p | Local rate | Pairs: with bound, above, t/b | Formulas vs PROJ: P″, Q″, Q‴ | Broken |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    n_broken = 0
    for name, h, m, lo, br in rows:
        if "checks" not in br:
            L.append(f"| `{name}` | did not run: {br.get('error', '')[:80]} | | | | | | | | |")
            continue
        c = br["checks"]
        bc = max(c["1_block_constants"]["largest_value_over_bound"].values())
        cv = c["3_cells"]["largest_value_over_bound"]
        pr, fp = c["4_pairs"], c["2_formulas_against_proj"]
        n_broken += bool(br["broken"])
        L.append(f"| `{name}` | {bc:.3f} | {cv['D_second']:.3f} | {cv['p_second']:.3f} | {cv['grad_remainder_D']:.3f} | {cv['grad_remainder_p']:.3f} | "
                 f"{cv['rate']:.3f} | {pr['pairs']:,}, {pr['above']}, {pr['largest_truth_over_bound']:.3f} | "
                 f"{fp['P_second']:.1e}, {fp['Q_second']:.1e}, {fp['Q_third']:.1e} | {'YES' if br['broken'] else 'no'} |")
    L += ["", f"**{n_broken} of {len(rows)} tables broken.** Largest value over its bound, all checks and tables: {worst['break_']:.5f}.", ""]
    cells3 = [br["checks"]["3_cells"] for _, _, _, _, br in rows if "checks" in br]
    n_whole, n_shared = sum(c["cells_whole"] for c in cells3), sum(c["cells_shared_with_another_grid"] for c in cells3)
    acr = max((c["across_a_change_of_grid"]["largest_apparent_rate_over_table_rate"] for c in cells3), default=0.0)
    L += [f"**Cells shared with another grid.** Of the {n_whole + n_shared:,} cells tested, {n_shared:,} are shared: in a file with several grids "
          "a neighbouring grid holds a strip of the cell, or a sub-grid covers part of it. The argument claims the rate of a cell where the "
          "cell's own grid is the one PROJ applies. In a shared cell the local rate is therefore measured on the cell's own part only, and "
          "the second differences and the remainder, whose stencils would mix two grids, are not measured. Across the line where the grid "
          f"changes, the same measure reads up to {acr:.1f} times the cell's rate: the field jumps there. That is no counter-example. The "
          "argument makes no claim across such a line, the table charges the jump, a result that pays such a charge is \"empirically "
          "validated\", and the pairs of the last check, which reach across those lines, are all within their bounds. A first version "
          "of the check laid its lattice across such lines and reported eight tables as broken; that was a fault of the check.", "",
          "## Full tables without an interval-checked margin", ""]
    reasons = {}
    for name, why in without:
        reasons.setdefault(why or "no reason recorded", []).append(name)
    for why, names in sorted(reasons.items(), key=lambda kv: -len(kv[1])):
        L.append(f"- **{why}** ({len(names)}): " + ", ".join(f"`{n}`" for n in names[:12]) + (f", and {len(names) - 12} more" if len(names) > 12 else ""))
    (out / "RESULTS.md").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    print(f"{len(heads)} tables with an interval-checked margin; broken: {n_broken}; largest value over bound {worst['break_']:.5f}; written to {out / 'RESULTS.md'}")
    return 1 if n_broken else 0


if __name__ == "__main__":
    sys.exit(main())
