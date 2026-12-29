"""Which operations have a table, chosen by their systems, as plain data: for `gridbound list` and for the MCP server."""
from __future__ import annotations

from ._query import REASONS, OperationInfo, _get_index, _operation_state, available, crs_id

ANY_PAIR = "works for any two systems, with heights or without, at your points"


def chosen(source_crs=None, target_crs=None) -> list[OperationInfo]:
    """The operations with a table from this system, to this one, or both; None leaves that side open. Systems compare as in
    the bound functions. Per operation the grids stand in PROJ's order, the one asked first in front."""
    source, target = (None if c is None else crs_id(c) for c in (source_crs, target_crs))
    return sorted((o for o in available() if source in (None, o.source_crs) and target in (None, o.target_crs)),
                  key=lambda o: (o.source_crs, o.target_crs, o.operation_code, o.grid_rank))


def by_pair(ops, entry) -> dict:
    """{source: {target: [entry of each operation]}}."""
    out: dict = {}
    for o in ops:
        out.setdefault(o.source_crs, {}).setdefault(o.target_crs, []).append(entry(o))
    return out


def every_field(o: OperationInfo) -> dict:
    return dict(source_crs=o.source_crs, target_crs=o.target_crs, operation=o.operation, operation_code=o.operation_code,
                stated_accuracy_m=o.stated_accuracy_m, reference=o.reference, reference_code=o.reference_code,
                grid=o.grid.name, grid_sha256=o.grid.sha256, grid_rank=o.grid_rank, grids_for_operation=o.grids_for_operation,
                same_operation_in_proj=o.same_operation_in_proj, kind=o.kind, variants=list(o.variants),
                largest_position_difference_m=o.largest_position_difference_m, median_rate_ppm=o.median_rate_ppm,
                largest_rate_ppm=o.largest_rate_ppm, validated_box=list(o.validated_box), licence=o.licence,
                attribution=o.attribution)


def for_a_question(o: OperationInfo) -> dict:
    """What a question for a bound needs. Two things more, only where they matter: the variants where there is no full
    table, and that PROJ here has another definition of the operation, with what that means."""
    d = dict(operation=o.operation, operation_code=o.operation_code, stated_accuracy_m=o.stated_accuracy_m, grid=o.grid.name,
             grid_rank=o.grid_rank, validated_box=list(o.validated_box), median_rate_ppm=o.median_rate_ppm)
    if "full" not in o.variants:
        d["variants"] = list(o.variants)
    if not o.same_operation_in_proj:
        why = {_operation_state(e) for e in _get_index() if e["path"].name in o.tables} - {None}
        d["same_operation_in_proj"], d["no_bound_here"] = False, REASONS[sorted(why)[0]]
    return d


def instead_of_a_pair(source_crs) -> dict:
    """What there is where a pair of systems has no table."""
    targets = sorted({o.target_crs for o in chosen(source_crs)})
    return dict(targets_with_a_table=targets or "none from this source_crs", check_transformation=ANY_PAIR + ": call it with the same source_crs and target_crs")


def instead_of_an_operation(source_crs, target_crs) -> dict:
    """What there is where a pair of systems has tables, but not for the operation asked for."""
    names = dict.fromkeys((o.operation, o.operation_code) for o in chosen(source_crs, target_crs))
    return dict(operations=[dict(operation=name, operation_code=code) for name, code in names])


def nothing_found(source_crs, target_crs) -> dict:
    """The answer to a choice that no operation fits: the reason, and what there is instead."""
    if source_crs is not None and target_crs is not None:
        return dict(reason=REASONS["no_pair"], instead=instead_of_a_pair(source_crs))
    side = "to this target_crs" if source_crs is None else "from this source_crs"
    return dict(reason=f"no table {side}", instead=dict(check_transformation=ANY_PAIR))
