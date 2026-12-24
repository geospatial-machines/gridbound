"""What ships: the tables, their manifest, and what `available()` says about them."""
import hashlib
import json
from pathlib import Path

import gridbound
from gridbound import _table as T

TABLES = Path(gridbound.__file__).resolve().parent / "tables"
BLOCK_ONLY = {"de_lgl_bw_BWTA2017.tif"}        # the full tables of this grid come from the local build (docs/TABLES.md)


def headers():
    return {f.name: T.read_header(f) for f in sorted(TABLES.glob("*.gbt"))}


def test_manifest_matches_the_files():
    m = json.loads((TABLES / "manifest.json").read_text(encoding="utf-8"))["tables"]
    files = {f.name for f in TABLES.glob("*.gbt")}
    assert files == set(m) and len(files) > 20
    for name, entry in m.items():
        assert hashlib.sha256((TABLES / name).read_bytes()).hexdigest() == entry["sha256"]
        assert T.Table(TABLES / name).header["payload_sha256"] == entry["payload_sha256"]


def test_every_table_was_validated_and_nothing_was_above():
    hs = headers()
    for name, h in hs.items():
        v = h["validated"]
        assert h["kind"] in ("interval-checked", "empirically validated")
        assert v["pairs"] >= 80_000 and v["pairs_above"] == 0 and v["vector_changes_above"] == 0, name
        assert v["pointwise"]["flags_after_noise_rule"] == 0 and v["largest_truth_over_bound"] <= 1.0, name
        assert v["direction"]["pairs_above"] == 0 and v["area"]["figures_above"] == 0, name
        assert len(h["reference"]["grid"]["sha256"]) == 64
        assert h["margin"]["status"] in ("estimated constants", "interval-checked constants")
        if h["kind"] == "interval-checked":            # forward, constants from interval arithmetic, the node check passed
            m = h["margin"]
            assert not h.get("inverse") and m["status"] == "interval-checked constants" and m["blocks_failed"] == 0, name
            assert m["node_check"]["largest_difference_m"] <= 0.25 * m["eps_node_m"], name
            assert m["piece_bulge_rad"] <= m["piece_bulge_allowed_rad"], name
        # the targeted tests at structural boundaries: nothing above, no bound where none may be
        for test, r in v["boundaries"].items():
            assert r is None or (r["above"] == 0 and r["bounds_where_none_may_be"] == 0), (name, test)
        e = v.get("across_grid_edges")
        assert e is None or (e["pairs_above"] == 0 and e["vector_changes_above"] == 0 and e["direction_pairs_above"] == 0), name
        if len(h["grids"]) > 1:                         # several grids in the file: no opposite direction
            assert not h.get("inverse"), name


def test_tables_with_edges_between_grids_were_tested_there():
    hs = headers()
    tested = [n for n, h in hs.items() if (h["validated"]["boundaries"].get("inner_edges") or {}).get("with_bound", 0) > 0]
    assert len(tested) >= 20
    for n in tested:
        by = hs[n]["validated"]["boundaries"]["inner_edges"]["by_length"]
        assert set(by) == {"0.001", "0.01", "0.1", "1", "10"}, n


def test_a_block_table_ships_next_to_its_full_table():
    hs = headers()
    for name, h in hs.items():                         # on the same pairs
        if h["variant"] == "block" and h["reference"]["grid"]["name"] in BLOCK_ONLY:
            local = json.loads((TABLES / "manifest.json").read_text(encoding="utf-8"))["local_build"]
            assert name.replace("-block", "") in local and name.replace("-block", "") not in hs
            assert h["validated"]["same_pairs_as"] == name.replace("-block.gbt", "")
        elif h["variant"] == "block":
            full = hs[name.replace("-block", "")]
            assert h["validated"]["same_pairs_as"] == full["table_version"] == full["validated"]["same_pairs_as"]
            assert h["validated"]["pairs"] == full["validated"]["pairs"]


def test_what_does_not_ship():
    for h in headers().values():
        grid = h["reference"]["grid"]["name"]
        assert grid != "de_adv_BETA2007.tif", "the national German grid does not ship"
        assert not grid.startswith("br_"), "Brazil does not ship: share-alike licence"
        assert grid != "ca_nrc_NA83SCRS.tif", "Quebec NAD83 is left out"
        assert "conformal_and_distortion" in h["reference"]["grid"]["name"] or "GDA94 to GDA2020" not in h["operation"]["name"], \
            "the conformal Australian grid is the same transformation as the coarse operation"
        assert h["information"]["largest_position_difference_m"] >= 1e-3, "a same-transformation pair"


def test_available_gives_accuracy_scope_and_position_difference():
    ops = gridbound.available()
    assert len(ops) >= 15
    names = {(o.source_crs, o.operation) for o in ops}
    assert ("EPSG:31370", "BD72 to ETRS89 (2)") in names
    assert ("EPSG:3812", "Inverse of BD72 to ETRS89 (2)") in names          # the opposite direction, a file with one grid
    assert any(o.kind == "interval-checked" for o in ops) and any(o.kind == "empirically validated" for o in ops)
    for o in ops:
        assert o.stated_accuracy_m > 0 and o.largest_position_difference_m > 0
        assert o.operation_scope and o.reference_scope and o.operation_area and o.reference_area
        assert o.kind in ("interval-checked", "empirically validated") and o.pairs_validated >= 80_000
        assert ("full" in o.variants) != (o.grid.name in BLOCK_ONLY), o.variants
        assert o.licence and o.attribution and len(o.grid.sha256) == 64
    au = [o for o in ops if o.operation == "GDA94 to GDA2020 (1)"]
    assert au and all("GNSS CORS" in o.operation_scope and "distortion" in o.reference_scope for o in au)
    assert not any(o.operation == "Inverse of GDA94 to GDA2020 (1)" for o in ops)      # several grids in that file
    # one operation against two grids is listed for each grid
    keys = [(o.source_crs, o.target_crs, o.operation_code, o.grid.sha256) for o in ops]
    assert len(keys) == len(set(keys))


def test_the_squares_beyond_grid_corners_were_tested():
    """The targeted test added after the second review: where a file has corners between grids, every table
    on it was tested there and nothing was above; a table on a file with one grid has no such record."""
    hs = headers()
    with_corners = [n for n, h in hs.items() if "corner_slivers" in h["validated"]["boundaries"]]
    assert len(with_corners) >= 20
    for n in with_corners:
        r = hs[n]["validated"]["boundaries"]["corner_slivers"]
        assert r["pairs"] == 10_000 and r["above"] == 0 and r["bounds_where_none_may_be"] == 0, n
    assert not any("corner_slivers" in h["validated"]["boundaries"] for h in hs.values() if len(h["grids"]) == 1)
