"""The shipped tables against PROJ itself, with pairs other than those of the rebuild. Needs the grids."""
import numpy as np
import pytest

from gridbound import _query, _table as T
from gridbound._build import list_operations
from gridbound import _boundary as BD
from gridbound._validate import check_pairs, make_pairs, pointwise

from conftest import have_grid

CASES = [("EPSG:31370", "EPSG:3812", "EPSG:15928"), ("EPSG:28992", "EPSG:25831", None), ("EPSG:21781", "EPSG:25832", None),
         ("EPSG:27700", "EPSG:32630", None), ("ESRI:102114", "EPSG:32604", None), ("EPSG:28355", "EPSG:7855", "EPSG:8048"),
         ("EPSG:3398", "EPSG:25833", None), ("EPSG:20252", "EPSG:28352", "EPSG:15979")]     # Saxony (sub-grids), AGD66 zone 52 (edges between grids; docs/VALIDATION.md)


@pytest.mark.parametrize("src, tgt, code", CASES)
@pytest.mark.parametrize("variant", ["full", "block"])
def test_fresh_pairs_stay_within_the_bound(src, tgt, code, variant, grid_dir):
    entries = [e for e in _query._get_index() if e["source"] == src and e["target"] == tgt and e["variant"] == variant
               and (code is None or e["op_code"] == code)]
    if not entries:
        pytest.skip("no table of this variant")
    for e in entries:
        table = _query._load(e["path"])
        h = table.header
        if not have_grid(h["reference"]["grid"]["name"]):
            pytest.skip("grid file not present")
        ops = list_operations(src, tgt)
        coarse = next(o for o in ops if o.code == h["operation"]["code"] and not o.grids)
        ref = next(o for o in ops if o.grids == [h["reference"]["grid"]["name"]])
        pairs, _ = make_pairs(table, coarse, ref, n_per_sep=1500, seed_name="tests-" + h["table_version"])
        r = check_pairs(table, pairs)
        assert r["pairs"] > 9000 and r["pairs_above"] == 0 and r["vector_changes_above"] == 0
        assert 0.3 < r["largest_truth_over_bound"] <= 1.0          # a bound, and not a slack one
        p = pointwise(table, coarse, ref, n=20_000, seed_name="tests-" + h["table_version"])
        assert p["flags_after_noise_rule"] == 0
        # the targeted tests at structural boundaries, with other seeds than the rebuild's
        assert BD.failed(BD.run_all(table, coarse, ref, "tests-" + h["table_version"])) == []
