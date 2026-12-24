"""A region whose full tables do not ship (Baden-Württemberg): what the package holds, and what a question gets."""
import json
from pathlib import Path

import gridbound
from gridbound import _query

TABLES = Path(gridbound.__file__).parent / "tables"
GRID = "de_lgl_bw_BWTA2017.tif"


def test_only_the_block_tables_ship_in_both_directions():
    m = json.loads((TABLES / "manifest.json").read_text(encoding="utf-8"))
    shipped = [f for f, x in m["tables"].items() if x["key"] == "BW"]
    local = [f for f, x in m["local_build"].items() if x["key"] == "BW"]
    assert shipped and all(f.endswith("-block.gbt") for f in shipped)
    assert any("-inv-" in f for f in shipped) and any("-inv-" not in f for f in shipped)
    assert local and not any(f.endswith("-block.gbt") for f in local)          # the full tables: hashes only
    assert not any((TABLES / f).exists() for f in local)
    assert all((TABLES / f).exists() for f in shipped)


def test_the_default_table_gives_no_bound_and_says_why():
    ops = [o for o in gridbound.available() if o.grid.name == GRID]
    assert {o.source_crs for o in ops} == {"EPSG:31467", "EPSG:25832"}
    for o in ops:
        a = (3513000.0, 5403000.0) if o.source_crs == "EPSG:31467" else (513000.0, 5402000.0)       # near Stuttgart
        b = (a[0] + 200.0, a[1])
        r = gridbound.distance_bound(o.source_crs, o.target_crs, o.operation_code, a, b)
        assert r.bound_m is None and r.reason == _query.REASONS["no_full"]     # no silent fall-back to the block table
        r = gridbound.distance_bound(o.source_crs, o.target_crs, o.operation_code, a, b, table="block")
        assert r.bound_m is not None and 0.0 < r.bound_m < 0.1 and r.table_version.endswith("-block"), r   # blocks of 0.25 km


def test_the_block_tables_that_ship_have_small_blocks():
    """Baden-Württemberg ships block tables with blocks of about 0.25 km, 5 by 5 cells; the others have 10 km."""
    from gridbound import _table as T
    for f in sorted(TABLES.glob("*-block.gbt")):
        h = T.read_header(f)
        if h["reference"]["grid"]["name"] == GRID:
            assert h["block_km"] == 0.25 and h["grids"][0]["block"] == [5, 5] and 600_000 < f.stat().st_size < 700_000, f.name
        else:
            assert h["block_km"] == 10.0, f.name
