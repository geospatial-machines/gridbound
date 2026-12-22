"""Build, validate and write the tables of one region. Shared by `gridbound.build` and `gridbound.rebuild`."""
from __future__ import annotations

from pathlib import Path

from . import _boundary as BD
from . import _table as T
from ._build import build_region
from ._validate import (check_directions, check_pairs, check_polygons, make_edge_pairs, make_pairs, make_polygons, passed,
                        pointwise, upper95)


class BoundExceeded(RuntimeError):
    """A pair, a vector change or a pointwise flag is above the bound. The table is not written."""


def make_region(spec, grid_path, ne_zip, out_dir, *, pairs=10_000, polygons=10_000, block=True, operations=None, log=print) -> list[dict]:
    """Returns one record per table written. Raises BuildError if the region meets no rule, BoundExceeded
    if the validation finds anything above the bound."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    records = []
    for b in build_region(spec, grid_path, ne_zip, operations=operations, log=log):
        variants = [(b.header, b.parts)]
        if block and b.block is not None:
            variants.append(b.block)
        full_name = b.header["table_version"]
        pair_set, counts, figs, fig_info, edge_set, edge_counts = None, None, None, None, None, None
        for header, parts in variants:
            path = out_dir / f"{header['table_version']}.gbt"
            T.write_table(path, header, parts)                          # written first, so that what is validated is what ships
            table = T.Table(path)
            if getattr(b, "to_query", None):                             # the opposite direction: grid points go through the grid
                table._to_query = b.to_query
            if pair_set is None:                                         # the block variant gets the same pairs and polygons
                pair_set, counts = make_pairs(table, b.op, b.ref, n_per_sep=pairs, seed_name=full_name)
                figs, fig_info = make_polygons(table, b.op, b.ref, n_per_class=polygons, seed_name=full_name)
                edge_set, edge_counts = make_edge_pairs(table, b.op, b.ref, n_per_sep=max(1, (3 * pairs) // 10), seed_name=full_name)
            keep = {}
            pr = check_pairs(table, pair_set, keep)
            pr["upper95"] = upper95(pr["pairs_above"] + pr["vector_changes_above"], pr["pairs_with_bound"])
            pw = pointwise(table, b.op, b.ref, seed_name=full_name)
            dr = check_directions(table, pair_set, keep)
            ar = check_polygons(table, figs, fig_info)
            er = None
            if edge_set is not None:                                     # pairs laid across the inner edges of a nested file
                ekeep = {}
                er = check_pairs(table, edge_set, ekeep)
                er["direction_pairs_above"] = check_directions(table, edge_set, ekeep)["pairs_above"]
                er["upper95"] = upper95(er["pairs_above"] + er["vector_changes_above"], er["pairs_with_bound"])
                er.pop("by_separation")
            # the targeted tests at structural boundaries (docs/VALIDATION.md): same seeds for the block variant
            bd = BD.run_all(table, b.op, b.ref, full_name)
            bd_bad = BD.failed(bd)
            validated = dict(pr, sampling=counts, pointwise=pw, direction=dr, area=ar, across_grid_edges=er, boundaries=bd, seed_name=full_name,
                             pairs_per_separation=pairs, polygons_per_class=polygons, same_pairs_as=full_name)
            edge_bad = er is not None and (er["pairs_above"] or er["vector_changes_above"] or er["direction_pairs_above"])
            if not passed(pr, pw, dr, ar) or edge_bad or bd_bad:
                path.unlink()
                raise BoundExceeded(f"{header['table_version']}: distance: pairs above {pr['pairs_above']}, vector changes above "
                                    f"{pr['vector_changes_above']}; pointwise flags after the noise rule {pw['flags_after_noise_rule']}; "
                                    f"direction: pairs above {dr['pairs_above']}; area: polygons above {ar['figures_above']}"
                                    + (f"; across grid edges: pairs above {er['pairs_above']}, vector changes {er['vector_changes_above']}, "
                                       f"directions {er['direction_pairs_above']}" if er else "")
                                    + ("; targeted tests: " + "; ".join(bd_bad) if bd_bad else "")
                                    + "".join(f"; worst pair of {k}: {v['worst']}" for k, v in bd.items() if v and v.get("worst")))
            written = T.write_table(path, dict(header, validated=validated), parts)
            records.append(dict(file=path.name, header=written))
            log(f"    {header['variant']:<5} {path.name}: distance {pr['pairs']:,} pairs, largest truth/bound {pr['largest_truth_over_bound']:.3f}; "
                f"direction {dr['pairs_with_bound']:,} pairs, {dr['largest_truth_over_bound']:.3f}; "
                f"area {ar['figures_with_bound']:,} polygons, {ar['largest_truth_over_bound']:.3f}; none above; "
                f"without a bound {sum(pr['pairs_without_bound'].values())} pairs, {sum(ar['figures_without_bound'].values())} polygons; "
                f"pointwise {pw['flags_raw']} raw, {pw['flags_after_noise_rule']} left"
                + (f"; across grid edges {er['pairs_with_bound']:,} pairs, {er['largest_truth_over_bound']:.3f}, largest jump term "
                   f"{er['largest_jump_term_m']:.3g} m" if er else "")
                + "; targeted " + ", ".join(f"{k} {v['with_bound']:,} ({v['largest_truth_over_bound']:.3f})" if v["with_bound"] else f"{k} 0"
                                            for k, v in bd.items() if v)
                + f"; {path.stat().st_size:,} bytes")
        for note in b.notes:
            log(f"    {note}")
    return records
