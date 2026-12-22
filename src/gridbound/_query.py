"""The public functions: the bounds on distance, direction and area, available, grid_order, use_tables."""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import _table as T

REASONS = {
    "no_pair": "no table for this pair of systems",
    "no_operation": "no table for this operation between these systems",
    "no_variant": "no table of this variant for this operation",
    "no_full": "only the block table of this operation is installed: ask for table=\"block\", or build the full table locally (docs/LOCAL-BUILD.md)",
    "grid_edition": "the table was built for another edition of the grid than the one named",
    "no_grid": "no table for this operation against the grid named",
    "default_no_bound": "the default grid here, {default}, has no bound ({why}); {other} has one: ask with grid=\"{other}\"",
    "defaults_differ": "the points have different default grids",
    "ask_with": "; {other} has a bound for them: ask with grid=\"{other}\"",
    "operation_differs": "PROJ here defines the coarse operation differently from the one the table was built with",
    "operation_missing": "PROJ here does not list the coarse operation the table was built with",
    "operation_unchecked": "the coarse operation could not be compared with PROJ's own here",
    "system_unknown": "PROJ here does not know one of the two coordinate systems of the table",
    T.NOT_FINITE: "a coordinate is not finite",
    T.OUTSIDE_TABLE: "a point lies outside the table",
    T.OUTSIDE_VALIDATED: "a point lies outside the validated area",
    "different_tables": "the points lie in different tables of this operation",
    T.LEAVES_TABLE: "the segment leaves the table",
    T.CELL_WITHOUT_RATE: "the segment crosses a cell without a rate",
    T.POINTS_COINCIDE: "the two points coincide",
    T.TOO_FEW_VERTICES: "a polygon needs at least three vertices, each with two finite coordinates",
}
VARIANTS = ("full", "block")
ARCSEC = 206264.80624709636


@dataclass(frozen=True)
class GridRef:
    """The reference grid a bound is relative to."""
    name: str
    sha256: str


@dataclass(frozen=True)
class Result:
    """The answer to one question. `bound` is None when there is no bound; `reason` then says why.

    `unit` is "m" for a distance, "m2" for an area, "rad" for a direction. `bound_m`, `bound_m2` and
    `bound_rad` give the bound in that unit, and None for a result of another kind.

    `kind` is "interval-checked" or "empirically validated". The first says that the constants behind the
    table's margin are bounded by interval arithmetic and that the path pays no charge at an edge between
    grids. It is not a proof of the number returned (docs/METHOD.md, docs/PROOF.md). `jump_m` is the part, in
    metres, of the distance bounds behind this result that comes from jumps of the reference at edges between
    grids of one file; a result with such a part is always "empirically validated".

    `relative_to` is the grid file the bound is relative to, and `grid_choice` says how it came to be that
    one: the only grid with a table for the operation, the grid the caller named, or the default among
    several: the first, in PROJ's ranking, among the grids the package has a table for (see `grid_order`).
    PROJ itself may take another operation, depending on the grids installed."""
    bound: float | None
    unit: str
    reason: str | None
    rate_ppm: float | None
    length_m: float | None
    area_m2: float | None
    kind: str | None
    relative_to: GridRef | None
    table_version: str | None
    jump_m: float | None = None
    grid_choice: str | None = None

    @property
    def bound_m(self):
        return self.bound if self.unit == "m" else None

    @property
    def bound_m2(self):
        return self.bound if self.unit == "m2" else None

    @property
    def bound_rad(self):
        return self.bound if self.unit == "rad" else None

    @property
    def bound_arcsec(self):
        return None if self.bound is None or self.unit != "rad" else self.bound * ARCSEC

    def within(self, tolerance) -> bool | None:
        """True if the bound shows the error is at most the tolerance (in the unit of the result), False if
        it does not, None when there is no bound. False does not mean the error is larger: only that it is
        not shown."""
        return None if self.bound is None else bool(self.bound <= tolerance)


@dataclass(frozen=True)
class Results:
    """The answers for many pairs or polygons. Where there is no bound, `bound` is nan and `reason` says why."""
    bound: np.ndarray
    unit: str
    reason: np.ndarray
    rate_ppm: np.ndarray
    length_m: np.ndarray | None
    area_m2: np.ndarray | None
    kind: np.ndarray
    table_version: np.ndarray
    relative_to: np.ndarray
    jump_m: np.ndarray | None = None
    grid_choice: np.ndarray | None = None

    @property
    def bound_m(self):
        return self.bound if self.unit == "m" else None

    @property
    def bound_m2(self):
        return self.bound if self.unit == "m2" else None

    @property
    def bound_rad(self):
        return self.bound if self.unit == "rad" else None

    def within(self, tolerance) -> np.ndarray:
        """1.0 where the bound is within the tolerance, 0.0 where it is not, nan where there is no bound."""
        return np.where(np.isnan(self.bound), np.nan, (self.bound <= tolerance).astype(float))

    def __len__(self):
        return len(self.bound)

    def __getitem__(self, i) -> Result:
        i = int(i)
        none = bool(np.isnan(self.bound[i]))
        return Result(None if none else float(self.bound[i]), self.unit, self.reason[i],
                      None if none else float(self.rate_ppm[i]),
                      None if self.length_m is None else float(self.length_m[i]),
                      None if self.area_m2 is None else float(self.area_m2[i]),
                      None if none else self.kind[i], self.relative_to[i], self.table_version[i],
                      None if none or self.jump_m is None else float(self.jump_m[i]),
                      None if none or self.grid_choice is None else self.grid_choice[i])


@dataclass(frozen=True)
class OperationInfo:
    """One operation that has a table. The position difference is information, not a bound."""
    source_crs: str
    target_crs: str
    operation: str
    operation_code: str
    stated_accuracy_m: float
    operation_scope: str
    operation_area: str
    reference: str
    reference_code: str
    reference_stated_accuracy_m: float
    reference_scope: str
    reference_area: str
    grid: GridRef
    largest_position_difference_m: float
    median_position_difference_m: float
    largest_rate_ppm: float
    median_rate_ppm: float
    validated_cells: int
    validated_box: tuple
    variants: tuple
    table_versions: tuple
    pairs_validated: int
    licence: str
    attribution: str
    kind: str = T.KIND
    tables: tuple = field(default=(), repr=False)
    grid_rank: int = 1                 # 1: the first in PROJ's ranking; 2, 3: later in it. There is no fall-back: they answer where they are the default, or named
    grids_for_operation: int = 1
    same_operation_in_proj: bool = True            # whether PROJ here defines the coarse operation as the table has it


# ---------------------------------------------------------------------------------------------- registry
_extra_dirs: list[Path] = []
_index: list[dict] | None = None
_loaded: dict[Path, T.Table] = {}


def _dirs():
    dirs = [Path(__file__).resolve().parent / "tables"]
    for d in os.environ.get("GRIDBOUND_TABLES", "").split(os.pathsep):
        if d:
            dirs.append(Path(d))
    return dirs + _extra_dirs


def use_tables(path) -> None:
    """Also look for tables in this folder, for example tables built locally (docs/LOCAL-BUILD.md)."""
    global _index
    p = Path(path)
    if p not in _extra_dirs:
        _extra_dirs.append(p)
    _index = None


def _get_index():
    global _index
    if _index is None:
        idx = []
        for d in _dirs():
            for f in sorted(d.glob("*.gbt")) if d.is_dir() else []:
                h = T.read_header(f)
                idx.append(dict(path=f, header=h, source=h["source_crs"], target=h["target_crs"],
                                op_name=h["operation"]["name"], op_code=h["operation"]["code"], variant=h["variant"]))
        _index = idx
    return _index


def _load(path) -> T.Table:
    if path not in _loaded:
        _loaded[path] = T.Table(path)
    return _loaded[path]


def crs_id(crs) -> str:
    """31370, "EPSG:31370", "esri:102114" or a pyproj CRS, as "AUTHORITY:CODE"."""
    if isinstance(crs, (int, np.integer)):
        return f"EPSG:{int(crs)}"
    if isinstance(crs, str):
        s = crs.strip()
        if s.isdigit():
            return f"EPSG:{s}"
        if ":" in s:
            a, c = s.split(":", 1)
            return f"{a.upper()}:{c}"
        return s
    to_auth = getattr(crs, "to_authority", None)
    if to_auth:
        auth = to_auth()
        if auth:
            return f"{auth[0].upper()}:{auth[1]}"
    raise TypeError(f"cannot read a coordinate system from {crs!r}")


def _op_matches(entry, operation) -> bool:
    name, code = entry["op_name"], entry["op_code"]
    if isinstance(operation, (int, np.integer)):
        want = f"EPSG:{int(operation)}"
    else:
        want = str(operation).strip()
        if want.isdigit():
            want = f"EPSG:{want}"
    if want.lower() == name.lower() or "inverse of " + want.lower() == name.lower():
        return True
    w = want.upper()
    return w == code.upper() or w == code.upper().split("+")[-1]


def _grid_key(header) -> tuple:
    """Where a table's grid stands among the grids of one operation. PROJ, asked for a transformation
    between two systems, takes at each point the operation with the smallest stated accuracy among those
    whose area holds the point, and of two with the same accuracy the one with the smaller area (PROJ 9.8.1,
    src/trans.cpp, pj_get_suggested_operation). The same order is used here, from the values EPSG states,
    as the table header records them."""
    rf = header["reference"]
    acc = rf.get("stated_accuracy_m")
    w, s, e, n = rf.get("bbox") or (-180.0, -90.0, 180.0, 90.0)
    width = (e - w) % 360.0 or 360.0
    return (acc if acc is not None and acc >= 0 else float("inf"), width * (n - s), rf["grid"]["name"], rf["grid"]["sha256"])


def grid_order(source_crs, target_crs, operation, *, table="full") -> list[GridRef]:
    """The grids that have a table for this operation, in PROJ's order: smallest stated accuracy first, then
    smaller area. A question that names no grid is answered against the default grid at its points: the
    first of these whose area of use (the box EPSG gives the grid transformation) holds them. Where that
    grid's table has no bound there is no bound; the reason then names a grid that has one."""
    cands, _ = _candidates(source_crs, target_crs, operation, table)
    seen, out = set(), []
    for e in cands:
        g = e["header"]["reference"]["grid"]
        if g["sha256"] not in seen:
            seen.add(g["sha256"])
            out.append(GridRef(g["name"], g["sha256"]))
    return out


def _acc(header) -> str:
    return f"{header['reference']['stated_accuracy_m']:g} m"


def _choice_texts(cands, named: bool) -> dict:
    """Per grid (sha256): how a result against it came to be against it."""
    order, heads = [], {}
    for e in cands:
        g = e["header"]["reference"]["grid"]["sha256"]
        if g not in heads:
            heads[g] = e["header"]
            order.append(g)
    name = lambda g: heads[g]["reference"]["grid"]["name"]
    if named:
        return {g: "the grid named in the question" for g in order}
    if len(order) == 1:
        return {order[0]: "the only grid with a table for this operation"}
    out = {}
    for k, g in enumerate(order):
        others = ", ".join(f"{name(o)} ({_acc(heads[o])})" for o in order if o != g)
        if k == 0:
            out[g] = (f"the default: the first grid, in PROJ's ranking, among the {len(order)} that have a table and whose area of "
                      f"use holds the point (smallest stated accuracy first, here {_acc(heads[g])}; of equal ones, the smaller area). "
                      f"PROJ itself may take another operation. Other grid: {others}")
        else:
            before = ", ".join(name(o) for o in order[:k])
            out[g] = (f"the default here: the first grid, in PROJ's ranking, among the {len(order)} that have a table and whose area "
                      f"of use holds these points (stated accuracy {_acc(heads[g])}); the area of use of {before} does not hold them. "
                      f"PROJ itself may take another operation")
    return out


def _in_box(box, lon, lat):
    """Whether points lie in an area of use as EPSG gives it: west, south, east, north, in degrees."""
    w, s, e, n = box
    lon = (np.asarray(lon, dtype=float) + 180.0) % 360.0 - 180.0
    with np.errstate(invalid="ignore"):
        in_lon = ((lon >= w) & (lon <= e)) if w <= e else ((lon >= w) | (lon <= e))
        return in_lon & (lat >= s) & (lat <= n)


def _default_grid(cands, order, points, n) -> np.ndarray:
    """Per item, the place in `order` of its default grid: the first grid, in PROJ's order, whose area of
    use holds the point. -1 where no grid's area holds the points of the item, -2 where its points have
    different default grids."""
    boxes = {}
    for e in cands:
        rf = e["header"]["reference"]
        boxes.setdefault(rf["grid"]["sha256"], rf.get("bbox") or (-180.0, -90.0, 180.0, 90.0))
    pts = points(np.arange(n))
    counts = np.array([len(v) for v in pts])
    out = np.full(n, -1)
    if counts.sum() == 0:
        return out
    xy = np.concatenate([v for v in pts if len(v)])
    lon, lat = _load(cands[0]["path"]).to_geo(xy[:, 0], xy[:, 1])        # every table of the pair takes the same coordinates
    first = np.full(len(xy), -1)
    for k in range(len(order) - 1, -1, -1):
        first = np.where(_in_box(boxes[order[k]], lon, lat), k, first)
    ends = np.cumsum(counts)
    for i in range(n):
        f = first[ends[i] - counts[i]:ends[i]]
        if len(f):
            out[i] = f[0] if np.all(f == f[0]) else -2
    return out


# ------------------------------------------------------------------- is the operation still the same one
_op_state: dict[Path, str | None] = {}
_op_lists: dict[tuple, list] = {}


def _canonical(pipeline: str) -> list:
    """A PROJ pipeline as a list of steps, each a dict of its parameters, numbers as numbers: two texts
    that say the same thing compare equal, whatever the spacing or the `+` signs."""
    steps, cur = [], None
    for tok in str(pipeline).split():
        tok = tok[1:] if tok.startswith("+") else tok
        if tok == "step":
            cur = {}
            steps.append(cur)
            continue
        if cur is None:
            if tok == "proj=pipeline":
                continue
            cur = {}
            steps.append(cur)
        k, eq, v = tok.partition("=")
        if eq:
            try:
                v = float(v)
            except ValueError:
                pass
        cur[k] = v if eq else True
    return steps


def _operation_state(entry) -> str | None:
    """None if PROJ, as installed here, defines the coarse operation of this table exactly as the table
    records it (every step and every parameter of the pipeline between the two projected systems); else the
    key of the reason. The version number of PROJ plays no part. Looked up once per table."""
    path = entry["path"]
    if path in _op_state:
        return _op_state[path]
    h = entry["header"]
    state = None
    try:
        a, b = (h["target_crs"], h["source_crs"]) if "inverse" in h else (h["source_crs"], h["target_crs"])
        if (a, b) not in _op_lists:
            from ._build import list_operations
            _op_lists[(a, b)] = [(o.code, bool(o.grids), o.pipeline) for o in list_operations(a, b)]
        same_code = [d for code, grids, d in _op_lists[(a, b)] if code == h["operation"]["code"] and not grids]
        want = _canonical(h["operation"]["pipeline"])
        if not same_code:
            state = "operation_missing"
        elif not any(_canonical(d) == want for d in same_code):
            state = "operation_differs"
    except Exception as err:                                # PROJ could not be asked: no bound, rather than an unchecked one
        state = "system_unknown" if type(err).__name__ == "CRSError" else "operation_unchecked"
    _op_state[path] = state
    return state


def _candidates(source_crs, target_crs, operation, table):
    """The tables for this request, the default grid first, or the reason there are none."""
    if table not in VARIANTS:
        raise ValueError(f"table must be one of {VARIANTS}")
    src, tgt = crs_id(source_crs), crs_id(target_crs)
    pair = [e for e in _get_index() if e["source"] == src and e["target"] == tgt]
    if not pair:
        return [], REASONS["no_pair"]
    ops = [e for e in pair if _op_matches(e, operation)]
    if not ops:
        return [], REASONS["no_operation"]
    var = [e for e in ops if e["variant"] == table]
    if not var:
        return [], REASONS["no_full" if table == "full" else "no_variant"]
    return sorted(var, key=lambda e: _grid_key(e["header"]) + (e["path"].name,)), None


def _named(cands, grid):
    """The tables against the grid the caller named: its file name or the sha256 of the file."""
    want = str(grid).strip().lower()
    return [e for e in cands if want in (e["header"]["reference"]["grid"]["name"].lower(), e["header"]["reference"]["grid"]["sha256"].lower())]


# ---------------------------------------------------------------------------------------------- queries
_RANK = {T.TOO_FEW_VERTICES: 7, T.NOT_FINITE: 6, T.POINTS_COINCIDE: 5, T.CELL_WITHOUT_RATE: 4, T.LEAVES_TABLE: 3,
         T.OUTSIDE_VALIDATED: 2, T.OUTSIDE_TABLE: 1, T.OK: 0}


def _solve(source_crs, target_crs, operation, table, grid, grid_sha256, n, unit, run, points_valid, points):
    """Ask the tables of the operation. `run(t, idx)` gives bound, status, rate and a size for the items idx;
    `points_valid(t, idx)` gives, per item, which of its points lie in t's validated area; `points(idx)`
    gives the points of each item.

    Where the operation has tables against several grids and the caller named none, an item is answered
    against its default grid only (`_default_grid`). There is no fall-back to another grid: where the
    default grid's table has no bound, there is none, and the reason names a grid that has one."""
    bound, rate, size, jump = np.full(n, np.nan), np.full(n, np.nan), np.full(n, np.nan), np.full(n, np.nan)
    reason, version, ref, kind, choice = (np.empty(n, dtype=object) for _ in range(5))
    cands, why = _candidates(source_crs, target_crs, operation, table)
    if cands and grid is not None:
        cands = _named(cands, grid)
        why = None if cands else REASONS["no_grid"]
    if cands and grid_sha256 is not None:
        cands = [e for e in cands if e["header"]["reference"]["grid"]["sha256"] == grid_sha256]
        why = None if cands else REASONS["grid_edition"]
    if not cands:
        reason[:] = why
        return bound, reason, rate, size, version, ref, kind, jump, choice
    named = grid is not None or grid_sha256 is not None
    texts = _choice_texts(cands, named=named)
    order = list(texts)                                  # the grids, in PROJ's order
    sha_of = lambda e: e["header"]["reference"]["grid"]["sha256"]
    name_of = {sha_of(e): e["header"]["reference"]["grid"]["name"] for e in cands}
    several = len(order) > 1 and not named
    default = _default_grid(cands, order, points, n) if several else None
    open_ = np.ones(n, dtype=bool)
    best = np.full(n, T.OUTSIDE_TABLE)
    seen = [None] * n                                    # per item: which of its points some table validates
    not_same = np.empty(n, dtype=object)                 # a table left aside: PROJ's operation is not the table's
    for e in cands:
        mine = open_ & (default == order.index(sha_of(e))) if several else open_
        idx = np.nonzero(mine)[0]
        if len(idx) == 0:
            continue
        state = _operation_state(e)
        if state is not None:
            for i in idx:
                not_same[i] = not_same[i] or state
            continue
        t = _load(e["path"])
        bd, st, rm, sz = run(t, idx)
        jp = getattr(t, "last_jump", None)
        jp = np.zeros(len(idx)) if jp is None or len(jp) != len(idx) else np.where(np.isfinite(jp), jp, 0.0)
        checked = t.header["kind"] == T.KIND_INTERVAL
        if len(cands) > 1 and not several:
            for i, v in zip(idx, points_valid(t, idx)):
                seen[i] = v if seen[i] is None else (seen[i] | v)
        size[idx] = np.where(np.isfinite(sz), sz, size[idx])
        ok = st == T.OK
        got = idx[ok]
        bound[got], rate[got], jump[got] = bd[ok], rm[ok], jp[ok]
        # the kind of the table only where no jump at a grid edge is part of the bound: the jumps are measured
        kind[got] = np.where(checked & (jp[ok] == 0), T.KIND_INTERVAL, T.KIND)
        version[got] = t.header["table_version"]
        g = t.header["reference"]["grid"]
        ref[got] = GridRef(g["name"], g["sha256"])
        choice[got] = texts[g["sha256"]]
        open_[got] = False
        for i, code in zip(idx[~ok], st[~ok]):
            if _RANK[int(code)] > _RANK[int(best[i])]:
                best[i] = code
    answers = [[] for _ in range(n)]                     # per item without a bound: the other grids that have one
    if several and open_.any():
        for e in cands:
            k = order.index(sha_of(e))
            idx = np.nonzero(open_ & (default != k))[0]
            if len(idx) == 0 or _operation_state(e) is not None:
                continue
            t = _load(e["path"])
            _, st, _, sz = run(t, idx)
            size[idx] = np.where(np.isfinite(size[idx]), size[idx], sz)
            for i, code in zip(idx, st):
                if code == T.OK:
                    if name_of[order[k]] not in answers[i]:
                        answers[i].append(name_of[order[k]])
                elif default[i] < 0 and _RANK[int(code)] > _RANK[int(best[i])]:
                    best[i] = code                           # no default grid: the plain reason comes from all tables
    for i in np.nonzero(open_)[0]:
        code = int(best[i])
        if not_same[i] is not None:
            plain = REASONS[not_same[i]]                     # a table was not asked: say that, not "outside the table"
        elif code in (T.OUTSIDE_TABLE, T.OUTSIDE_VALIDATED) and seen[i] is not None and bool(np.all(seen[i])):
            plain = REASONS["different_tables"]              # every point is validated somewhere, never together
        else:
            plain = REASONS[code]
        if several and code not in (T.NOT_FINITE, T.POINTS_COINCIDE, T.TOO_FEW_VERTICES):
            if default[i] >= 0 and answers[i]:
                plain = REASONS["default_no_bound"].format(default=name_of[order[default[i]]], why=plain, other=answers[i][0])
            elif default[i] == -2:
                plain = REASONS["defaults_differ"] + (REASONS["ask_with"].format(other=answers[i][0]) if answers[i] else "")
            elif answers[i]:
                plain = plain + REASONS["ask_with"].format(other=answers[i][0])
        reason[i] = plain
    return bound, reason, rate, size, version, ref, kind, jump, choice


def _pairs(points_a, points_b):
    a = np.atleast_2d(np.asarray(points_a, dtype=float))
    b = np.atleast_2d(np.asarray(points_b, dtype=float))
    if a.shape != b.shape or a.ndim != 2 or a.shape[1] != 2:
        raise ValueError("points_a and points_b must both be (n, 2) arrays")
    return a, b


def _pair_results(source_crs, target_crs, operation, points_a, points_b, table, grid, grid_sha256, unit, method) -> Results:
    a, b = _pairs(points_a, points_b)

    def run(t, idx):
        return getattr(t, method)(a[idx, 0], a[idx, 1], b[idx, 0], b[idx, 1])

    def valid(t, idx):
        va = t.point_status(a[idx, 0], a[idx, 1]) == T.OK
        vb = t.point_status(b[idx, 0], b[idx, 1]) == T.OK
        return np.column_stack([va, vb])

    def points(idx):
        return [np.array([a[i], b[i]]) for i in idx]

    bound, reason, rate, _, version, ref, kind, jump, choice = _solve(source_crs, target_crs, operation, table, grid, grid_sha256, len(a), unit, run, valid, points)
    length = np.hypot(b[:, 0] - a[:, 0], b[:, 1] - a[:, 1])
    return Results(bound, unit, reason, rate, length, None, kind, version, ref, jump, choice)


def distance_bounds(source_crs, target_crs, operation, points_a, points_b, *, table="full", grid=None, grid_sha256=None) -> Results:
    """Distance bounds for arrays of point pairs. `points_a` and `points_b` are (n, 2) arrays of coordinates
    in the source system, easting first."""
    return _pair_results(source_crs, target_crs, operation, points_a, points_b, table, grid, grid_sha256, "m", "bound")


def distance_bound(source_crs, target_crs, operation, point_a, point_b, *, table="full", grid=None, grid_sha256=None) -> Result:
    """A bound in metres on the error of the distance between two points, if the coarse `operation` is used
    between the two systems in place of the national grid. The points are in the source system, easting first.

    The bound is relative to the grid as PROJ applies it, not to the ground. Where there is no bound,
    `bound` is None and `reason` says why; no number is returned that the table does not support.

    `grid` names the reference grid, by its file name or the sha256 of the file, where an operation has
    tables against more than one (`grid_order` lists them). Without it only the default grid at the points
    is asked: the first, in PROJ's ranking, among the grids the package has a table for and whose area of use
    holds the points (PROJ itself may take another operation, depending on the grids installed). Where its
    table has no bound there is none, and the
    reason names a grid that has one; there is no fall-back to another grid. `relative_to` and `grid_choice`
    of the result say which grid answered and why. `grid_sha256` asks that the table be built on exactly that edition of the
    grid file.

    There is no bound either if PROJ, as installed here, defines the coarse operation differently from the
    one the table was built with: the definition is compared, step by step, the first time a table is used."""
    return distance_bounds(source_crs, target_crs, operation, [point_a], [point_b], table=table, grid=grid, grid_sha256=grid_sha256)[0]


def direction_bounds(source_crs, target_crs, operation, points_a, points_b, *, table="full", grid=None, grid_sha256=None) -> Results:
    """Direction bounds, in radians, for arrays of point pairs."""
    return _pair_results(source_crs, target_crs, operation, points_a, points_b, table, grid, grid_sha256, "rad", "direction_bound")


def direction_bound(source_crs, target_crs, operation, point_a, point_b, *, table="full", grid=None, grid_sha256=None) -> Result:
    """A bound in radians on the error of the direction from `point_a` to `point_b`: the angle between the
    line as the coarse operation gives it and as the grid operation gives it, both in the target system.
    `bound_arcsec` gives the same in seconds of arc. For two points closer together than the bound on their
    distance, the direction can be anything and the bound is pi."""
    return direction_bounds(source_crs, target_crs, operation, [point_a], [point_b], table=table, grid=grid, grid_sha256=grid_sha256)[0]


def area_bounds(source_crs, target_crs, operation, polygons, *, table="full", grid=None, grid_sha256=None) -> Results:
    """Area bounds, in square metres, for a list of polygons. Each polygon is an (n, 2) array of vertices."""
    polys = []
    for p in polygons:
        try:
            v = np.asarray(p, dtype=float)
        except (TypeError, ValueError):
            v = np.empty((0, 2))
        polys.append(v if v.ndim == 2 and v.shape[1:] == (2,) else np.empty((0, 2)))

    def run(t, idx):
        return t.area_bounds([polys[i] for i in idx])

    def valid(t, idx):
        out = []
        for i in idx:
            v = polys[i]
            out.append(t.point_status(v[:, 0], v[:, 1]) == T.OK if len(v) else np.zeros(1, bool))
        return out

    def points(idx):
        return [polys[i] for i in idx]

    bound, reason, rate, area, version, ref, kind, jump, choice = _solve(source_crs, target_crs, operation, table, grid, grid_sha256, len(polys), "m2", run, valid, points)
    return Results(bound, "m2", reason, rate, None, area, kind, version, ref, jump, choice)


def area_bound(source_crs, target_crs, operation, vertices, *, table="full", grid=None, grid_sha256=None) -> Result:
    """A bound in square metres on the error of the area of a polygon, if the coarse `operation` is used in
    place of the national grid. `vertices` are the corners in the source system, in order, easting first;
    the polygon is closed from the last to the first. The area is that of the polygon through the
    transformed vertices, as a GIS computes it. `area_m2` is the plane area in the source system.

    Every vertex must lie in the validated area, and so must the straight lines from one of them (the one
    nearest the middle) to all the others have a rate in every cell they cross."""
    return area_bounds(source_crs, target_crs, operation, [vertices], table=table, grid=grid, grid_sha256=grid_sha256)[0]


def available() -> list[OperationInfo]:
    """The operations that have a table, one entry per operation, pair of systems and grid file. Where an
    operation has tables against two grids (a national grid and a provincial one), it is listed once for each."""
    groups: dict[tuple, list] = {}
    for e in _get_index():
        groups.setdefault((e["source"], e["target"], e["op_code"], e["header"]["reference"]["grid"]["sha256"]), []).append(e)
    out = []
    ranks: dict[tuple, list] = {}
    for (src, tgt, code, sha), es in groups.items():
        ranks.setdefault((src, tgt, code), []).append((_grid_key(es[0]["header"]), sha))
    for (src, tgt, code, sha), es in sorted(groups.items()):
        order = [g for _, g in sorted(ranks[(src, tgt, code)])]
        states = {_operation_state(e) for e in es}
        full = [e for e in es if e["variant"] == "full"] or es
        hs = [e["header"] for e in full]
        kinds = {T.check_kind(e["header"], e["path"]) for e in full}
        h0 = hs[0]
        op, rf = h0["operation"], h0["reference"]
        boxes = np.array([h["information"]["validated_box"] for h in hs])
        cells = [h["information"]["validated_cells"] for h in hs]
        wmed = lambda k: float(np.average([h["information"][k] for h in hs], weights=cells))
        out.append(OperationInfo(
            source_crs=src, target_crs=tgt, operation=op["name"], operation_code=code,
            stated_accuracy_m=op["stated_accuracy_m"], operation_scope=op["scope"], operation_area=op["area"],
            reference=rf["name"], reference_code=rf["code"], reference_stated_accuracy_m=rf["stated_accuracy_m"],
            reference_scope=rf["scope"], reference_area=rf["area"],
            grid=GridRef(rf["grid"]["name"], rf["grid"]["sha256"]),
            largest_position_difference_m=max(h["information"]["largest_position_difference_m"] for h in hs),
            median_position_difference_m=wmed("median_position_difference_m"),
            largest_rate_ppm=max(h["information"]["largest_rate_ppm"] for h in hs),
            median_rate_ppm=wmed("median_rate_ppm"),
            validated_cells=int(sum(cells)),
            validated_box=(float(boxes[:, 0].min()), float(boxes[:, 1].min()), float(boxes[:, 2].max()), float(boxes[:, 3].max())),
            variants=tuple(sorted({e["variant"] for e in es}, key=VARIANTS.index)),
            table_versions=tuple(h["table_version"] for h in hs),
            pairs_validated=int(sum(h["validated"]["pairs"] for h in hs)),
            licence=h0["licence"], attribution=h0["attribution"],
            kind=T.KIND_INTERVAL if kinds == {T.KIND_INTERVAL} else T.KIND,
            tables=tuple(str(e["path"].name) for e in es),
            grid_rank=order.index(sha) + 1, grids_for_operation=len(order),
            same_operation_in_proj=states == {None}))
    return out
