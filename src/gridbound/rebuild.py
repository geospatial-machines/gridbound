"""One command: rebuild every table from the grids and rerun the validation.

    python -m gridbound.rebuild                     # from an empty folder, ./gridbound-rebuild
    python -m gridbound.rebuild --only BE NL        # some regions
    python -m gridbound.rebuild --cache ../data     # use local copies of the grids if their hash matches

It fetches each grid from PROJ's server and Natural Earth's shapes, checks their hashes, builds every table,
validates each (90,000 pairs for distance and direction, 30,000 polygons for area, the pointwise check, pairs
laid across the edges of nested grids, and the targeted tests), and compares the result with the tables this
package ships.
It stops with exit code 2 if anything is above a bound, and ends with exit code 1 if a table differs from
the shipped one or a region could not be built.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

from ._build import BuildError
from ._fetch import fetch
from ._make import BoundExceeded, make_region
from ._report import write_reports
from ._table import read_header, sha256_bytes

HERE = Path(__file__).resolve().parent
PENDING_DIR = HERE.parents[1] / "tables-pending"          # built and validated, kept out of the package: the grids' licence is share-alike (Brazil)
LOCAL_DIR = HERE.parents[1] / "tables-local"              # built and validated, not shipped: they come from the local build


def ships(spec: dict, header: dict) -> bool:
    """Whether this table of the region is part of the package. A region's `ship` rule names the variants and
    the directions that are; its other tables are built and validated all the same, kept in `tables-local`,
    and listed with their hashes in the manifest, so that a local build can be compared with them."""
    rule = spec.get("ship")
    if not rule:
        return True
    direction = "opposite" if "inverse" in header else "forward"
    return header["variant"] in rule.get("variants", ("full", "block")) and direction in rule.get("directions", ("forward", "opposite"))


def _manifest(folder: Path, records) -> dict:
    """Per table: the hash of the file and of its payload, and the version of gridbound that built it."""
    return {r["file"]: dict(sha256=sha256_bytes((folder / r["file"]).read_bytes()), payload_sha256=r["header"]["payload_sha256"],
                            table_version=r["header"]["table_version"], key=r["header"]["key"],
                            gridbound=r["header"]["built_with"]["gridbound"]) for r in records}


def _hash_as_built_by(path: Path, version: str) -> str:
    """The sha256 the table file would have if its header named `version` as the version of gridbound that
    built it, and nothing else were different."""
    blob = path.read_bytes()
    n = int.from_bytes(blob[4:8], "little")
    header = json.loads(blob[8:8 + n].decode("utf-8"))
    header["built_with"]["gridbound"] = version
    text = json.dumps(header, sort_keys=True, ensure_ascii=False).encode("utf-8")
    return sha256_bytes(blob[:4] + len(text).to_bytes(4, "little") + text + blob[8 + n:])


def _compare(name, new: dict, shipped: dict, keys, folder: Path) -> int:
    """Compare the tables just built (in `folder`) with the hashes of the manifest. A header names the version
    of gridbound that built the table, so a later version never writes the same file: such a table counts as
    identical if every byte is the same once that one entry is set to the version the manifest gives."""
    expected = {f: m for f, m in shipped.items() if keys is None or m.get("key") in keys}
    differ = [f for f, m in new.items() if f in expected and expected[f]["payload_sha256"] != m["payload_sha256"]]
    header = [f for f, m in new.items() if f in expected and expected[f]["payload_sha256"] == m["payload_sha256"] and expected[f]["sha256"] != m["sha256"]]
    extra = [f for f in new if f not in expected]
    missing = sorted(set(expected) - set(new))
    version = [f for f in header if expected[f].get("gridbound") and _hash_as_built_by(folder / f, expected[f]["gridbound"]) == expected[f]["sha256"]]
    header = [f for f in header if f not in version]
    same = len(new) - len(differ) - len(header) - len(extra)
    print(f"compared with the {name} tables: {same} identical"
          + (f" ({len(version)} of them but for the version of gridbound that the header names)" if version else "")
          + f", {len(header)} with the same rates but another header, "
          f"{len(differ)} with other rates, {len(extra)} not shipped, {len(missing)} shipped but not rebuilt")
    for what, lst in (("other rates", differ), ("same rates, another header", header), ("not shipped", extra), ("not rebuilt", missing)):
        for f in lst[:20]:
            print(f"  {what}: {f}")
    return 1 if (differ or header or extra or missing) else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m gridbound.rebuild", description=__doc__.split("\n\n")[0])
    ap.add_argument("--work", default="gridbound-rebuild", help="working folder (grids, new tables, reports)")
    ap.add_argument("--cache", help="a folder with local copies of the grids and of the Natural Earth files")
    ap.add_argument("--only", nargs="*", help="region keys to rebuild (default: all)")
    ap.add_argument("--pairs", type=int, default=10_000, help="validation pairs per separation (default 10000)")
    ap.add_argument("--polygons", type=int, default=10_000, help="validation polygons per class (default 10000)")
    ap.add_argument("--no-block", action="store_true", help="leave the block variant out")
    ap.add_argument("--update-shipped", action="store_true",
                    help="write the tables, the manifests and the generated documents into the package (maintainer)")
    ap.add_argument("--docs", help="folder for the generated documents with --update-shipped")
    ap.add_argument("--workers", type=int, default=4, help="worker processes for the interval arithmetic of the margin (default 4)")
    ap.add_argument("--min-free-gb", type=float, default=3.0,
                    help="stop before a region if the volume of the work folder has less free space than this (default 3)")
    args = ap.parse_args(argv)

    os.environ["PROJ_NETWORK"] = "OFF"
    os.environ["GRIDBOUND_WORKERS"] = str(max(1, args.workers))
    import shutil
    import pyproj
    try:
        import resource
    except ModuleNotFoundError:                             # Python on Windows does not have it: the peak of the memory is then not given
        resource = None
    work = Path(args.work)
    grids = work / "grids"
    grids.mkdir(parents=True, exist_ok=True)
    pyproj.datadir.append_data_dir(str(grids.resolve()))
    pyproj.network.set_network_enabled(False)
    specs = json.loads((HERE / "specs.json").read_text(encoding="utf-8"))
    regions = [r for r in specs["regions"] if not args.only or r["key"] in args.only]
    keys = {r["key"] for r in regions} if args.only else None
    out = (HERE / "tables") if args.update_shipped else (work / "tables")
    out_pending = PENDING_DIR if args.update_shipped else (work / "tables-pending")
    out_local = LOCAL_DIR if args.update_shipped else (work / "tables-local")
    out.mkdir(parents=True, exist_ok=True)
    versions = dict(proj=pyproj.proj_version_str, pyproj=pyproj.__version__, epsg=pyproj.database.get_database_metadata("EPSG.VERSION"))
    print(f"gridbound rebuild: {len(regions)} regions, PROJ {versions['proj']}, pyproj {versions['pyproj']}, EPSG {versions['epsg']}")
    t0 = time.time()
    ne = {k: fetch(v["url"], v["sha256"], work / "naturalearth", cache=args.cache) for k, v in specs["natural_earth"].items()}
    # Every grid of the release is fetched before PROJ is asked for any operation: PROJ remembers a grid it
    # did not find, and an operation of one region can name the grid of another. So the set of grids present
    # is the same whatever regions are rebuilt.
    grid_of = {}
    for r in specs["regions"]:
        grid_of[r["key"]] = fetch(r["grid"]["url"], r["grid"]["sha256"], grids, cache=args.cache)
    records, pending, local, left_out = [], [], [], []
    for r in regions:
        t1 = time.time()
        print(f"{r['key']}: {r['name']}  ({r['source_crs']} to {r['target_crs']})" + (f"  [not shipped: {r['pending']}]" if r.get("pending") else ""), flush=True)
        if r.get("leave_out"):                              # left out, with the reason in the specs; not built
            print(f"  left out: {r['leave_out']}")
            left_out.append(dict(key=r["key"], name=r["name"], reason=r["leave_out"]))
            continue
        free_gb = min(shutil.disk_usage(p_).free for p_ in (work, out)) / 2 ** 30
        if free_gb < args.min_free_gb:
            print(f"\nSTOP. Free disk space: {free_gb:.1f} GB, below the floor of {args.min_free_gb:g} GB. Nothing further is built.")
            return 3
        dest = out_pending if r.get("pending") else out
        try:
            recs = make_region(r, grid_of[r["key"]], ne, dest, pairs=args.pairs, polygons=args.polygons, block=not args.no_block)
        except BuildError as e:
            print(f"  left out: {e}")
            left_out.append(dict(key=r["key"], name=r["name"], reason=str(e)))
            continue
        except BoundExceeded as e:
            print(f"\nSTOP. Above the bound: {e}\nNothing further is built. This must be reported.")
            return 2
        for rec in recs:
            if r.get("pending"):
                pending.append(rec)
            elif ships(r, rec["header"]):
                records.append(rec)
            else:                                           # validated like the others, and kept out of the package
                out_local.mkdir(parents=True, exist_ok=True)
                shutil.move(str(dest / rec["file"]), str(out_local / rec["file"]))
                local.append(rec)
                print(f"    not shipped ({r['ship']['why']}): {rec['file']}")
        peak = "" if resource is None else f"peak memory of the run so far {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2 ** 30 if sys.platform == 'darwin' else 2 ** 20):.1f} GB; "
        print(f"  {time.time() - t1:.0f} s; {peak}{free_gb:.0f} GB free", flush=True)

    status = 0
    # three sets: the tables of the package; those of the local build (hashes kept in the package's manifest,
    # files in tables-local); and those built and validated but kept out of the package (tables-pending)
    for name, folder, recs in (("shipped", out, records), ("local-build", out_local, local), ("pending", out_pending, pending)):
        section = "local_build" if name == "local-build" else "tables"
        mpath = (PENDING_DIR if name == "pending" else HERE / "tables") / "manifest.json"
        new = _manifest(folder, recs)
        doc = json.loads(mpath.read_text(encoding="utf-8")) if mpath.exists() else {}
        old = doc.get(section, {})
        if args.update_shipped:
            if keys is None:
                keep = dict(new)
            else:                                            # the other regions keep their tables
                keep = {f: m for f, m in old.items() if m.get("key") not in keys and (folder / f).exists()}
                keep.update(new)
            if folder.is_dir():
                for f in folder.glob("*.gbt"):
                    if f.name not in keep:
                        f.unlink()
            if keep or mpath.exists():
                folder.mkdir(parents=True, exist_ok=True)
                mpath.parent.mkdir(parents=True, exist_ok=True)
                doc.update(format=2, built_with=versions)
                doc.setdefault("tables", {})
                doc[section] = dict(sorted(keep.items()))
                if name != "pending":
                    doc.setdefault("local_build", {})
                mpath.write_text(json.dumps(doc, indent=1), encoding="utf-8", newline="\n")
            print(f"{name} tables updated: {len(keep)} tables in {folder}")
        elif name == "pending" and not mpath.exists():      # the package does not ship them and holds no hashes of them
            if new:
                print(f"tables that are not part of the package: {len(new)} built and validated; there are no hashes to compare them with")
        elif new or old:
            status = max(status, _compare(name, new, old, keys, folder))
    if not args.update_shipped and status:
        print("A different PROJ version, EPSG database or numpy can change a table. The versions are printed above; "
              "those of the shipped tables are in tables/manifest.json.")
    if args.update_shipped:
        write_reports(HERE / "tables", Path(args.docs) if args.docs else work, left_out, PENDING_DIR, LOCAL_DIR)
    else:
        write_reports(out, work, left_out, out_pending, out_local)
    if left_out:
        print(f"{len(left_out)} region(s) left out: " + "; ".join(f"{x['key']} ({x['reason']})" for x in left_out))
        (work / "left_out.json").write_text(json.dumps(left_out, indent=1), encoding="utf-8", newline="\n")
    allrec = records + local + pending
    full = [x["header"] for x in allrec if x["header"]["variant"] == "full"]
    n_pairs = sum(h["validated"]["pairs_with_bound"] for h in full)
    n_figs = sum(h["validated"]["area"]["figures_with_bound"] for h in full)
    n_edge = sum(h["validated"]["across_grid_edges"]["pairs_with_bound"] for h in full if h["validated"].get("across_grid_edges"))
    n_target = sum(r_["with_bound"] for h in full for r_ in (h["validated"].get("boundaries") or {}).values() if r_)
    print(f"validated: {len(allrec)} tables; on the full tables {n_pairs:,} pairs (distance and direction), {n_figs:,} polygons (area), "
          f"{n_edge:,} pairs across grid edges and {n_target:,} pairs of the targeted tests at structural boundaries, none above its bound. "
          f"{time.time() - t0:.0f} s in all.")
    return status


def _key_of(path) -> str:
    return read_header(path)["key"]


if __name__ == "__main__":
    sys.exit(main())
