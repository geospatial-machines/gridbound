"""check: which operation pyproj uses between two systems at given points, whether a grid is missing or not used,
and what to do about it.

It reads what pyproj itself says: the operation a Transformer used at each point, and the operations a
TransformerGroup lists for the place. No table of this package is read. Nothing is guessed: where pyproj does not
settle the answer, the status is "undetermined", with the reason.
"""
from __future__ import annotations

import math
import re
import warnings
from dataclasses import asdict, dataclass, replace

import numpy as np

from ._query import _in_box

STATUSES = ("no_datum_change", "better_installed", "grid_missing", "grid_used", "grid_alternative", "grid_to_related_system", "no_grid_known")
ADVICE = ("none", "install_grid", "name_the_operation", "choose_by_scope", "use_related_system", "avoid_ballpark", "check_points")
UNDETERMINED, MIXED = "undetermined", "mixed"

MOST_POINTS = 1000        # above this number a sample is asked, spread over the area
NEAR = 0.001              # degrees, about 100 m: how far the small box reaches beyond the points
LONGEST = 100             # characters of the name of an area of use in a message; of a scope, three times as many

# Systems that are closely related, reviewed by hand. An entry holds for the geographic system `asked` and for every
# projected system based on it. The ground of an entry is an operation that EPSG itself registers between the two, and
# the figure EPSG states for how closely they coincide.
RELATED = (
    dict(asked="EPSG:4326", asked_name="WGS 84", related="EPSG:4258", related_name="ETRS89",
         ground="EPSG:1149", ground_name="ETRS89 to WGS 84 (1)", coincide_m=1.0),
)

# Every sentence check can say. A test reads them all.
TEXTS = {
    "uses": "PROJ uses {op}, {stated}.",
    "uses_registered": "PROJ uses {op}, an operation {authority} registers from {a} to {b}, {stated}.",
    "uses_grid": "PROJ uses {op}, {stated}, with {files}.",
    "uses_ballpark": "PROJ uses a ballpark operation here, {op}: it treats the two datums as one and has no stated accuracy.",
    "outside_too": "Its area of use ({area}) does not hold {points}.",
    # no advice
    "no_datum_change": "PROJ applies no datum transformation between these two systems, only what changes the projection, the units or the "
                       "order of the axes; so no grid plays a part.",
    "none_better": "For this place it lists no operation with a grid that is stated better.",
    "none_known": "For this place it lists no operation with a grid between these two systems.",
    "gap": "{alt}, {alt_stated}, is registered for this place and {files} is installed, but the file has no value here.",
    "reads_itself": "PROJ's network is on, and PROJ reads the parts of the file it needs by itself.",
    # install_grid
    "better_needs": "For this place it also lists {alt}, {alt_stated}{for_area}; that one needs {files}, not installed here.",
    # PROJ remembers in a running session that a file was not there, so a new one is seen from the next start of Python on
    "fetch": "To fetch it from {urls}, run {commands} and start Python again; or switch on PROJ's network (PROJ_NETWORK=ON), and PROJ reads "
             "the parts it needs by itself.",
    "fetch_network_on": "To fetch it from {urls}, run {commands} and start Python again; PROJ's network is on, and gave PROJ no values of it here.",
    "no_address": "PROJ gives no address for {files}: it has to come from the authority that issues it.",
    "other_address": "It is at {urls}, outside the collection `pyproj sync` fetches from.",
    "not_by_default": "Installing it does not by itself change the operation PROJ takes by default: run check again afterwards.",
    # name_the_operation, avoid_ballpark
    "better_is_here": "For this place it also lists {alt}, {alt_stated}{for_area}, and {files} is at hand.",
    "way": "{way} gives it at {points}.",
    "way_gives": "{way} gives {gives}, {gives_stated}, at {points}{with_grid}.",
    "two_steps_give": "Two steps give {gives}, {gives_stated}, at {points}{with_grid}: {way}, then {way2}.",
    "with_grid": ", with {files}",
    "no_way": "check found no other way in this version of PROJ.",
    "grid_is_the_way": "PROJ lists {alt}, {alt_stated}{for_area}, among the operations it takes by default; that one needs {files}, not installed here{fetch}.",
    "without_it": "Without that file check found no other way in this version of PROJ.",
    "missing_as_well": "A grid is missing as well: {files}, for {alt}, {alt_stated}; {how}.",
    "how_to_fetch": "{commands} fetches it (start Python again after that)",
    "how_without_address": "PROJ gives no address for it",
    "how_elsewhere": "it is at {urls}, outside the collection `pyproj sync` fetches from",
    "and_not_by_default": ", and installing it does not change the operation PROJ takes by default",
    # choose_by_scope
    "scopes": "PROJ uses {op}, {stated}, for this scope: \"{scope}\" {alt}, {alt_stated}, uses a grid, for this scope: \"{alt_scope}\" "
              "Which of the two applies depends on where the coordinates come from.",
    "one_scope": "PROJ uses {op}, {stated}. {alt}, {alt_stated}, uses a grid. Both have the same scope: \"{scope}\" Neither "
                 "the scope nor the stated accuracy tells which of the two fits your coordinates.",
    "no_scope": "not stated.",
    "its_file": "The file of {alt}, {files}, is not installed here; {how}.",
    # use_related_system
    "related_none_to": "For this place EPSG registers no operation with a grid to {asked}{based}.",
    "related_none_from": "For this place EPSG registers no operation with a grid from {asked}{based}.",
    "based_on": ", on which {system} is based",
    "a_projected_system": "the projected system asked for",
    "related_to": "A grid operation, {alt}, leads to {related_name} ({related}), {alt_stated}.",
    "related_from": "A grid operation, {alt}, starts from {related_name} ({related}), {alt_stated}.",
    "related_ground": "{asked} and {related_name} are two systems; EPSG states that they coincide to within {coincide:g} m.",
    "related_use_to": "To use the grid, transform to {related}.",
    "related_use_from": "To use the grid, transform from {related}.",
    "related_use_to_projected": "To use the grid, transform to {related}, or to a projected system based on it.",
    "related_use_from_projected": "To use the grid, transform from {related}, or from a projected system based on it.",
    # check_points
    "outside": "Its area of use ({area}) does not hold {points}: {first}.",
    "outside_no_change": "The area of use PROJ gives for {op} ({area}) does not hold {points}: {first}.",
    "outside_look": "The coordinates or the system may not be what you think: look at the order of x and y, the units, and the code of the system.",
    # undetermined, and the sample
    "no_points": "no points were given",
    "not_finite": "a coordinate is not finite",
    "unknown_system": "pyproj does not know the system {system}",
    "heights": "{system} is a system with heights, and check looks at horizontal positions only{ask}",
    "heights_ask": ": ask with its horizontal part, {part}",
    "geocentric": "{system} is a geocentric system, with three coordinates to a point, and check takes two",
    "no_transformer": "pyproj makes no Transformer between these two systems{why}",
    "no_coordinates": "PROJ gives no coordinates at {points}{why}",
    "why_network": ": its network is on, and it got no answer from the server that holds the grids",
    "why_only_best": ": with the settings here (only_best) it takes only the best operation it knows, and that one needs {files}, not installed here",
    "no_place": "the longitude and latitude of {points} cannot be worked out",
    "not_described": "pyproj does not describe the operation it used at {points}",
    "sample": "{asked:,} of the {given:,} points were asked, spread over the area; the result says nothing about the others.",
}


# ----------------------------------------------------------------------------------------------- the result
@dataclass(frozen=True)
class GridFile:
    """A grid file an operation needs. `installed` says whether the file is on this machine, where PROJ looks for
    it. `url` is the address PROJ gives for it, None if it gives none. `read_by_proj` is True where the file is not
    on this machine and PROJ, with its network switched on, reads the parts it needs from that address itself."""
    name: str
    installed: bool
    url: str | None
    read_by_proj: bool = False


@dataclass(frozen=True)
class CheckOperation:
    """An operation between two systems, as pyproj describes it. `codes` are the authority codes of its transformation
    steps: a step without a code, such as a ballpark one, has none. `accuracy_m` is the stated accuracy, None if
    unknown; for several steps their sum, or EPSG's own figure for a chain that EPSG registers. `source_crs` and
    `target_crs` are None, except where the operation is between another pair than the one asked for: then the other
    system is named."""
    name: str
    codes: tuple
    accuracy_m: float | None
    scope: str | None
    area: str | None
    uses_grid: bool
    grids: tuple
    source_crs: str | None = None
    target_crs: str | None = None


@dataclass(frozen=True)
class CheckGroup:
    """The points that get the same operation and the same diagnosis.

    `points` are their indices. `status` is one of STATUSES, or "undetermined". `ballpark` and `outside_area` are
    flags beside it: the operation is a ballpark one; its area of use does not hold the points (False where PROJ
    gives no area). `operation` is the one in use, `alternative` the one the status points at, None if there is
    none. `advice` is a code, `message` says it in words. Where the advice is a way to another operation, `way` is
    that way as Python, one Transformer or two to apply in turn, and `way_gives` the operation it gave when check
    ran it at these points."""
    points: tuple
    status: str
    ballpark: bool
    outside_area: bool
    operation: CheckOperation | None
    alternative: CheckOperation | None
    advice: str
    message: str
    way: tuple | None = None
    way_gives: CheckOperation | None = None


@dataclass(frozen=True)
class CheckResult:
    """The answer of check: a list of groups, and what it was asked with. `status` is the status all groups have,
    or "mixed". `reason` says why, where it is "undetermined". `note` says so where only a sample was asked."""
    status: str
    groups: tuple
    source_crs: str
    target_crs: str
    proj_version: str
    pyproj_version: str
    epsg_version: str
    network_on: bool
    points_given: int
    points_asked: int
    reason: str | None = None
    note: str | None = None

    def as_dict(self, most_points=None, longest=None) -> dict:
        """The result as plain data. With `most_points`, a longer list of indices is cut to its first ones and
        `points_in_group` still gives the number. With `longest`, a longer scope or name of an area is cut to about
        that many characters, and ends in " ..."."""
        d = asdict(self)
        for g, group in zip(d["groups"], self.groups):
            g["points_in_group"] = len(group.points)
            g["points"] = list(g["points"][:most_points])
            for op in (g["operation"], g["alternative"], g["way_gives"]):
                if op and longest is not None:
                    op.update({k: op[k] and _short(op[k], longest) for k in ("scope", "area")})
        return d

    def __str__(self):
        """The result in words, as the command line prints it."""
        lines = []
        for g in self.groups:
            flags = [w for w, on in (("a ballpark operation", g.ballpark), ("outside its area of use", g.outside_area)) if on]
            some = ", ".join(map(str, g.points[:10])) + (f", ... ({len(g.points)} points)" if len(g.points) > 10 else "")
            lines += [("" if self.points_given == 1 else f"point{'s' if len(g.points) > 1 else ''} {some}: ") + g.status
                      + (f" ({', '.join(flags)})" if flags else "") + ("" if g.advice == "none" else f"; advice: {g.advice}")]
            lines += [f"  {what:<12} {_line(op)}" for what, op in (("in use", g.operation), ("alternative", g.alternative)) if op]
            lines += [f"  {g.message}", ""]
        if not self.groups:
            lines += [f"{self.status}: {self.reason}", ""]
        return "\n".join(lines + ([self.note] if self.note else []) + [
            f"{self.source_crs} to {self.target_crs}; PROJ {self.proj_version}, pyproj {self.pyproj_version}, EPSG {self.epsg_version}, PROJ's network {'on' if self.network_on else 'off'}"])


def _line(op: CheckOperation) -> str:
    """An operation on one line."""
    other = "".join(f", {side} {crs}" for side, crs in (("from", op.source_crs), ("to", op.target_crs)) if crs)
    files = "".join(f"; {g.name}, {'installed' if g.installed else 'read over the network' if g.read_by_proj else 'not installed'}" for g in op.grids)
    return (f"{op.name}{'  [' + ', '.join(op.codes) + ']' if op.codes else ''}{other}, "
            + ("no stated accuracy" if op.accuracy_m is None else f"stated {op.accuracy_m:g} m") + files)


# ------------------------------------------------------------------------------- reading an operation from pyproj
class _Op:
    """An operation as pyproj describes it: a Transformer, or a CoordinateOperation of a TransformerGroup."""

    def __init__(self, o):
        from pyproj.crs import CoordinateOperation
        steps = tuple(o.operations or ())
        if not steps:
            steps = (o if isinstance(o, CoordinateOperation) else CoordinateOperation.from_json(o.to_json()),)
        real = [s for s in steps if _changes_datum(s)]
        named = real or [s for s in steps if s.method_code not in ("9843", "9844")] or list(steps)      # not the axis-order steps
        self.names = tuple(s.name for s in named)
        ids = [_identifier(s) for s in real]
        self.codes = tuple(f"{a}:{c}" for a, c, _ in ids if a)
        self.authority = ids[0][0] if len(ids) == 1 else None
        self.inverse = ids[0][2] if len(ids) == 1 else False
        self.key = tuple((f"{a}:{c}" if a else s.name, inv) for s, (a, c, inv) in zip(real, ids))
        # of the whole operation: PROJ adds up the steps, or takes EPSG's own figure for a chain that EPSG registers
        self.accuracy = round(float(o.accuracy), 6) if o.accuracy is not None and o.accuracy >= 0 else None
        self.ballpark = any(s.has_ballpark_transformation for s in steps)
        scopes = [(s.name, (s.scope or "").strip()) for s in real]
        self.scope = scopes[0][1] or None if len(scopes) == 1 else " ".join(f"{n}: {t}" for n, t in scopes if t) or None
        area = o.area_of_use
        self.area = area.name if area else None
        self.box = tuple(area.bounds) if area else None
        files, self.elsewhere = {}, False
        for s in steps:
            for g in s.grids:
                if g.short_name.lstrip("@") != "null":
                    self.elsewhere |= not g.open_license           # an address, but outside the collection pyproj sync fetches from
                    # the path of the file; empty where it is not on this machine, and before PROJ 9.5 an address where PROJ reads it from there
                    here = g.full_name not in ("", "undefined") and "://" not in g.full_name
                    files[g.short_name] = GridFile(g.short_name, here, g.url if g.url not in ("", "undefined") else None, bool(g.available) and not here)
        self.grids = tuple(files.values())

    changes_datum = property(lambda self: bool(self.key))
    usable = property(lambda self: all(g.installed or g.read_by_proj for g in self.grids))
    missing = property(lambda self: tuple(g for g in self.grids if not (g.installed or g.read_by_proj)))

    def holds(self, lon, lat):
        return np.ones(np.shape(lon), dtype=bool) if self.box is None else _in_box(self.box, lon, lat)

    def public(self, source_crs=None, target_crs=None) -> CheckOperation:
        return CheckOperation(" + ".join(self.names), self.codes, self.accuracy, self.scope, self.area, bool(self.grids), self.grids, source_crs, target_crs)

    def without_network(self) -> "_Op":
        """The same operation where PROJ's network is on and gave no answer: its files are then not at hand."""
        other = object.__new__(_Op)
        other.__dict__.update(self.__dict__, grids=tuple(GridFile(g.name, g.installed, g.url) for g in self.grids))
        return other

    # in words
    def named(self) -> str:
        if len(self.names) == 1 and self.names[0].startswith("Inverse of "):
            return "the inverse of " + self.names[0][len("Inverse of "):]
        return " + ".join(self.names)

    def stated(self) -> str:
        if self.accuracy is None:
            return "without a stated accuracy"
        return f"stated at {self.accuracy:g} m" + (" in total" if len(self.names) > 1 else "")


def _changes_datum(step) -> bool:
    """Whether a step is a datum transformation. PROJ writes a step of that type between two systems on one datum
    as well, a null offset: no code, stated at 0 m, every parameter zero. That one is not."""
    if step.type_name == "Conversion":
        return False
    null = _identifier(step)[0] is None and not step.has_ballpark_transformation and step.accuracy == 0 and all(p.value == 0 for p in step.params)
    return not (null and step.type_name == "Transformation")


def _identifier(step):
    """Authority, code, and whether the step runs backwards. PROJ writes INVERSE(EPSG) for the last, and
    DERIVED_FROM(EPSG) where it applies the operation with a file of its own."""
    j = step.to_json_dict()
    i = j.get("id") or (j.get("ids") or [None])[0]
    if not i:
        return None, None, step.name.startswith("Inverse of ")
    authority = str(i["authority"])
    return re.sub(r"(INVERSE|DERIVED_FROM)\(|\)", "", authority), i["code"], "INVERSE(" in authority


def _better(a: _Op, b: _Op) -> bool:
    """A smaller stated accuracy; an unknown one is worse than any known one."""
    return a.accuracy is not None and (b.accuracy is None or a.accuracy < b.accuracy)


# ------------------------------------------------------------------------------------------- systems and points
def _system(value):
    from pyproj import CRS
    if isinstance(value, np.integer):
        value = int(value)
    if isinstance(value, str):
        value = int(value) if value.strip().isdigit() else value.strip()
    return CRS.from_user_input(value)


def _label(value) -> str:
    """A system in words: its code where it was given by one, else its name."""
    s = str(getattr(value, "srs", value)).strip()
    if re.fullmatch(r"\w+:[\w.]+", s) or s.isdigit():
        return f"EPSG:{s}" if s.isdigit() else s
    return str(getattr(value, "name", s))[:60]


def _points(points) -> np.ndarray:
    a = np.asarray(points, dtype=float)
    if a.size == 0:
        return np.empty((0, 2))
    if a.ndim == 1 and len(a) == 2:
        a = a[None]
    if a.ndim != 2 or a.shape[1] != 2:
        raise ValueError("points must be one pair of coordinates, or a list of pairs: x first (easting or longitude), then y")
    return a


def _spread(xy, most) -> np.ndarray:
    """At most `most` of the points, spread over their area: one from every cell of a square lattice that holds
    any, the four outermost ones, and then points at even steps through the list."""
    n = len(xy)
    if n <= most:
        return np.arange(n)
    side = int(math.sqrt(most - 4))
    low, size = xy.min(0), np.maximum(np.ptp(xy, axis=0), 1e-300)
    cell = np.minimum(((xy - low) / size * side).astype(int), side - 1)
    _, first = np.unique(cell[:, 0] * side + cell[:, 1], return_index=True)
    chosen = set(first.tolist()) | {int(f(xy[:, k])) for f in (np.argmin, np.argmax) for k in (0, 1)}
    for i in np.linspace(0, n - 1, most).astype(int).tolist():
        if len(chosen) >= most:
            break
        chosen.add(i)
    return np.array(sorted(chosen))


def _box(lon, lat) -> tuple:
    """A small box around the points: west, south, east, north, in degrees with three decimals."""
    down, up = lambda v: math.floor(v * 1000 + 1e-6) / 1000, lambda v: math.ceil(v * 1000 - 1e-6) / 1000
    return (max(-180.0, down(np.min(lon) - NEAR)), max(-90.0, down(np.min(lat) - NEAR)), min(180.0, up(np.max(lon) + NEAR)), min(90.0, up(np.max(lat) + NEAR)))


def _inside(box, area) -> bool:
    """Whether an area of use holds the whole of a box. An area across the 180th meridian has its west above its east."""
    w, s, e, n = area
    lon = w <= box[0] and box[2] <= e if w <= e else (w <= box[0] or box[2] <= e)
    return lon and s <= box[1] and box[3] <= n


# ------------------------------------------------------------------------------------------------ asking pyproj
@dataclass(frozen=True)
class _Candidate:
    """An operation a TransformerGroup lists. `run` is its Transformer, None where pyproj has none. `side` is None,
    or "target" or "source" where a related system stands in for that one."""
    op: _Op
    run: object
    order: int
    side: str | None = None


class _Unsettled(Exception):
    """Something pyproj does not settle; the text is the reason."""


class _Asker:
    """One question: the two systems, the points, and what pyproj said so far."""

    def __init__(self, source, target, xy):
        self.source, self.target, self.xy = source, target, xy
        self._read, self._lists, self._alone = {}, {}, {}
        self.related = self._related()
        self.lon, self.lat = self._degrees()

    def _related(self):
        """The entry of RELATED for this pair, with the side it stands in for; None if there is none."""
        from pyproj import CRS
        for entry in RELATED:
            is_asked = [_is(crs, entry["asked"]) or _is_based_on(crs, entry["asked"]) for crs in (self.source, self.target)]
            if is_asked[0] != is_asked[1]:
                return entry, "source" if is_asked[0] else "target", CRS(entry["related"])
        return None

    def _degrees(self):
        """Longitude and latitude of the points in degrees from Greenwich, on the datum of the source system: what
        PROJ compares with an area of use."""
        from pyproj import Transformer
        geo = self.source.geodetic_crs
        while geo is not None and geo.is_derived and geo.source_crs is not None:          # a rotated pole, for one
            geo = geo.source_crs
        if geo is None:
            raise _Unsettled(TEXTS["no_place"].format(points="these points"))
        lon, lat = Transformer.from_crs(self.source, geo, always_xy=True).transform(self.xy[:, 0].tolist(), self.xy[:, 1].tolist(), errcheck=False)
        unit, pm = math.degrees(geo.axis_info[0].unit_conversion_factor), geo.prime_meridian
        lon = np.asarray(lon, dtype=float) * unit + math.degrees(pm.longitude * pm.unit_conversion_factor)
        with np.errstate(invalid="ignore"):
            return (lon + 180.0) % 360.0 - 180.0, np.asarray(lat, dtype=float) * unit

    def read(self, o) -> _Op:
        from pyproj.exceptions import CRSError, ProjError
        key = (o.name, getattr(o, "description", None), getattr(o, "definition", None), o.accuracy, tuple(g.short_name for g in getattr(o, "grids", ())))
        if key not in self._read:
            try:
                self._read[key] = _Op(o)
            except (ProjError, CRSError, TypeError, ValueError) as e:
                raise _Unsettled(TEXTS["not_described"].format(points="these points")) from e
        return self._read[key]

    def used(self, transformer, x, y, pair):
        """The operation a Transformer uses at one point, None if it gives no coordinates there, and the coordinates.
        `pair` are the two systems it is between."""
        from pyproj.exceptions import ProjError
        out = transformer.transform(float(x), float(y))
        if not (math.isfinite(out[0]) and math.isfinite(out[1])):
            return None, out
        try:
            return self.read(transformer.get_last_used_operation()), out
        except ProjError:
            # The operation does nothing to the coordinates, so pyproj did not call PROJ. Then the Transformer itself is the
            # operation, at every point; or, where it had several and one was usable, the one in the group with its description.
            if id(transformer) not in self._alone:
                u = transformer
                if not u.to_json():
                    u = next((c.run for c in self._group(*pair, None) if c.run is not None and c.run.description == u.description), u)
                self._alone[id(transformer)] = self.read(u), transformer         # kept with it, so that no other gets its id
        return self._alone[id(transformer)][0], out

    @staticmethod
    def why_not(transformer, x, y) -> str:
        """What PROJ says where a Transformer gives no coordinates."""
        from pyproj.exceptions import ProjError
        try:
            transformer.transform(float(x), float(y), errcheck=True)
        except ProjError as e:
            return str(e)
        return ""

    def listed(self, box) -> tuple:
        """Every operation between the two systems that a TransformerGroup lists for the box (None: without one),
        whether its grids are here or not; and those between the related pair."""
        if box not in self._lists:
            out = self._group(self.source, self.target, box)
            if self.related and box is not None:
                _, side, other = self.related
                out += self._group(other if side == "source" else self.source, other if side == "target" else self.target, box, side)
            self._lists[box] = tuple(out)
        return self._lists[box]

    def _group(self, source, target, box, side=None):
        from pyproj.exceptions import ProjError
        from pyproj.transformer import AreaOfInterest, TransformerGroup
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")                  # "best transformation is not available": that is what check reports
            try:
                group = TransformerGroup(source, target, always_xy=True, area_of_interest=None if box is None else AreaOfInterest(*box))
            except ProjError:
                return []
        return [_Candidate(self.read(t), t if hasattr(t, "transform") else None, k, side)
                for k, t in enumerate(list(group.transformers) + list(group.unavailable_operations))]

    def by_place(self, idx):
        """The points, split until every area of use that a list names holds all of a part's box or the part is one
        place. PROJ looks for a system in between only where no operation between the two systems touches the box,
        so a box over a whole country does not show what a small one does. A part is split along the edge of an
        area of use, the one that divides its points most evenly; where no edge runs between them, in the middle."""
        todo, out = [np.asarray(idx)], []
        while todo:
            part = todo.pop()
            lon, lat = self.lon[part], self.lat[part]
            box = _box(lon, lat)
            found = self.listed(box)
            wide, high = np.ptp(lon), np.ptp(lat)
            if (wide == 0 and high == 0) or all(c.op.box is None or _inside(box, c.op.box) for c in found):
                out.append((part, found))
                continue
            v = lon if wide >= high else lat
            low = v <= (v.min() + v.max()) / 2
            nearest = len(part)                              # how far from an even division, times two
            for w, s, e, n in {c.op.box for c in found if c.op.box is not None}:
                for v, edge in ((lon, w), (lon, e), (lat, s), (lat, n)):
                    side = v <= edge
                    uneven = abs(2 * int(side.sum()) - len(part))
                    if uneven < nearest:                     # equal to it where the edge leaves all points on one side
                        nearest, low = uneven, side
            todo += [part[~low], part[low]]
        return out


# ------------------------------------------------------------------------------------------------- the diagnosis
def _rank(c: _Candidate, used: _Op | None = None):
    """Smallest stated accuracy first. Of equal ones: first those whose files PROJ gives an address for, then (for a
    choice by scope) those with another scope than the operation in use, then the smaller area, as PROJ does, then
    PROJ's own order."""
    w, s, e, n = c.op.box or (-180.0, -90.0, 180.0, 90.0)
    area = ((e - w) % 360.0 or 360.0) * (math.sin(math.radians(n)) - math.sin(math.radians(s)))
    return (math.inf if c.op.accuracy is None else c.op.accuracy, any(g.url is None for g in c.op.grids if not g.installed),
            used is not None and c.op.scope == used.scope, area, c.order)


@dataclass(frozen=True)
class _Verdict:
    status: str
    alternative: _Candidate | None = None
    missing: _Candidate | None = None         # a better operation whose file is missing, beside an alternative that is at hand
    gap: _Candidate | None = None             # an operation whose file is here and has no value at the point


def _settle(asker, used: _Op, idx, found) -> list:
    """The verdict at each point of one place."""
    if not used.changes_datum:
        return [_Verdict("no_datum_change")] * len(idx)
    x, y = asker.xy[idx, 0].tolist(), asker.xy[idx, 1].tolist()          # lists: some versions of pyproj take an array of one for a number
    grids = [c for c in found if c.op.grids and c.op.key != used.key and np.all(c.op.holds(asker.lon[idx], asker.lat[idx]))]
    value = {}                                               # an operation whose files are at hand is run: a file can have a gap inside its area of use
    for k, c in enumerate(grids):
        if c.op.usable and c.run is not None:
            value[k] = np.isfinite(np.asarray(c.run.transform(x, y, errcheck=False)[0], dtype=float))
            if not value[k].all() and any(g.read_by_proj for g in c.op.grids):
                p = int(np.argmin(value[k]))
                if "network" in asker.why_not(c.run, x[p], y[p]).lower():        # no answer from the network, which is not a gap in the file
                    del value[k]
                    grids[k] = replace(c, op=c.op.without_network(), run=None)
    order = sorted(range(len(grids)), key=lambda k: _rank(grids[k]))
    direct = [k for k in order if grids[k].side is None]
    better = [k for k in direct if _better(grids[k].op, used)]
    missing = next((grids[k] for k in better if grids[k].op.missing), None)
    out = []
    for p in range(len(idx)):
        here = next((grids[k] for k in better if k in value and value[k][p]), None)
        gap = next((grids[k] for k in direct if k in value and not value[k][p]), None)
        if here is not None:
            v = _Verdict("better_installed", here, missing if missing is not None and _better(missing.op, here.op) else None)
        elif missing is not None:
            v = _Verdict("grid_missing", missing)
        elif used.grids:
            v = _Verdict("grid_used", gap=gap if gap is not None and _better(gap.op, used) else None)
        else:
            by_scope = sorted((k for k in direct if k not in better), key=lambda k: _rank(grids[k], used))
            other = next((grids[k] for k in by_scope if grids[k].op.missing or (k in value and value[k][p])), None)
            related = next((grids[k] for k in order if grids[k].side is not None and (grids[k].op.missing or (k in value and value[k][p]))), None)
            if other is not None:
                v = _Verdict("grid_alternative", other)
            elif not direct and related is not None:
                v = _Verdict("grid_to_related_system", related)
            else:
                v = _Verdict("no_grid_known", gap=gap)
        out.append(v)
    return out


# --------------------------------------------------------------------------------- a way to another operation
@dataclass(frozen=True)
class _Way:
    code: tuple
    gives: _Op | tuple                        # one operation, or the two of two steps


def _find_way(asker, idx, wanted: _Op | None) -> list:
    """A way to another operation than the default, for these points: [(points, way or None)].

    Every way is run here, at the points, before it is named: at each of them the operation it gives must not be a
    ballpark one, must have an area of use that holds the point, and must be the one `wanted`, if one is. In this
    order: a small area of interest; the same without ballpark operations; two steps through a system in between.
    Where a way gives different operations at different points, each part gets a search of its own."""
    from pyproj import Transformer
    from pyproj.exceptions import ProjError
    from pyproj.transformer import AreaOfInterest
    box = _box(asker.lon[idx], asker.lat[idx])
    a, b = _argument(asker.source, "source_crs"), _argument(asker.target, "target_crs")
    for options, text in (({}, ""), (dict(allow_ballpark=False), ", allow_ballpark=False")):
        try:
            t = Transformer.from_crs(asker.source, asker.target, always_xy=True, area_of_interest=AreaOfInterest(*box), **options)
        except ProjError:
            continue
        ops = _passes(asker, t, (asker.source, asker.target), idx, asker.xy[idx])
        if ops is None or (wanted is not None and any(o.key != wanted.key for o, _ in ops)):
            continue
        kinds = {}
        for i, (o, _) in zip(idx, ops):
            kinds.setdefault(o.key, []).append(i)
        if len(kinds) > 1:
            return [w for part in kinds.values() for w in _find_way(asker, np.array(part), wanted)]
        code = f"Transformer.from_crs({a}, {b}, always_xy=True, area_of_interest=AreaOfInterest({', '.join(f'{v:g}' for v in box)}){text})"
        return [(idx, _Way((code,), ops[0][0]))]
    return _two_steps(asker, idx, box, wanted)


def _passes(asker, transformer, pair, idx, xy):
    """What a Transformer between the two systems of `pair` gives at each point, if every one of them passes the rule; else None."""
    out = []
    for i, (x, y) in zip(idx, xy):
        op, to = asker.used(transformer, x, y, pair)
        if op is None or op.ballpark or not bool(op.holds(asker.lon[i], asker.lat[i])):
            return None
        out.append((op, to))
    return out


def _two_steps(asker, idx, box, wanted) -> list:
    """Two steps through a geographic system whose area holds the points: the smallest sum of the stated accuracies.
    The systems are tried at up to eight of the points; the one chosen must pass at all of them."""
    from pyproj import CRS, Transformer
    from pyproj.database import query_crs_info
    from pyproj.enums import PJType
    from pyproj.exceptions import ProjError
    from pyproj.transformer import AreaOfInterest
    few = np.unique(np.linspace(0, len(idx) - 1, 8).astype(int))
    ends = [crs.geodetic_crs for crs in (asker.source, asker.target)]
    between = []
    for info in query_crs_info(auth_name="EPSG", pj_types=[PJType.GEOGRAPHIC_2D_CRS], area_of_interest=AreaOfInterest(*box), contains=True):
        middle = CRS(f"EPSG:{info.code}")
        if any(end is not None and middle.equals(end, ignore_axis_order=True) for end in ends):
            continue
        try:
            first = Transformer.from_crs(asker.source, middle, always_xy=True)
            one = _passes(asker, first, (asker.source, middle), idx[few], asker.xy[idx[few]])
            if one is None or any(o.accuracy is None for o, _ in one):
                continue
            second = Transformer.from_crs(middle, asker.target, always_xy=True)
            two = _passes(asker, second, (middle, asker.target), idx[few], np.array([to for _, to in one]))
        except (ProjError, _Unsettled):
            continue
        if two is None or any(o.accuracy is None for o, _ in two):
            continue
        between.append((max(o.accuracy + q.accuracy for (o, _), (q, _) in zip(one, two)), int(info.code), middle, first, second))
    a, b = _argument(asker.source, "source_crs"), _argument(asker.target, "target_crs")
    for _, code, middle, first, second in sorted(between, key=lambda r: r[:2]):
        one = _passes(asker, first, (asker.source, middle), idx, asker.xy[idx])
        two = None if one is None else _passes(asker, second, (middle, asker.target), idx, np.array([to for _, to in one]))
        if two is None or (wanted is not None and any(o.key + q.key != wanted.key for (o, _), (q, _) in zip(one, two))):
            continue
        kinds = {}
        for i, (o, _), (q, _) in zip(idx, one, two):
            kinds.setdefault((o.key, q.key), []).append((i, o, q))
        text = tuple(f"Transformer.from_crs({x}, {y}, always_xy=True)" for x, y in ((a, f'"EPSG:{code}"'), (f'"EPSG:{code}"', b)))
        return [(np.array([i for i, _, _ in part]), _Way(text, part[0][1:])) for part in kinds.values()]
    return [(idx, None)]


def _argument(crs, name) -> str:
    """How a system stands in the Python of a way: its code if it was given by one, else the name of the argument."""
    return f'"{crs.srs}"' if re.fullmatch(r"\w+:[\w.]+", crs.srs) else name


# --------------------------------------------------------------------------------------------- saying it in words
def _files(grids) -> str:
    names = [g if isinstance(g, str) else g.name for g in grids]
    return ("the grids " if len(names) > 1 else "the grid ") + " and ".join(names)


def _commands(grids) -> str:
    return " and ".join(f"`pyproj sync --file {g.name}`" for g in grids)


def _urls(grids) -> str:
    return " and ".join(g.url for g in grids)


def _short(text, longest=LONGEST) -> str:
    """A text cut at a space, if it is longer than that."""
    return text if len(text) <= longest else re.split(r"[;,.:]? \S*$", text[:longest])[0] + " ..."


def _area(op: _Op) -> str:
    text = _short(op.area or "unknown")
    return text if text.endswith(" ...") else text.rstrip(".")


def _how(op: _Op) -> str:
    if any(g.url is None for g in op.missing):
        return TEXTS["how_without_address"]
    if op.elsewhere:
        return TEXTS["how_elsewhere"].format(urls=_urls(op.missing))
    return TEXTS["how_to_fetch"].format(commands=_commands(op.missing))


def _message(asker, used: _Op, v: _Verdict, outside: bool, idx, way, network) -> tuple:
    """The advice, and the message."""
    T = TEXTS
    alt = v.alternative.op if v.alternative else None
    say = dict(op=used.named(), stated=used.stated(), files=_files(used.grids), area=_area(used), points=_these(idx))
    if alt is not None:
        say.update(alt=alt.named(), alt_stated=alt.stated(), for_area=f", for {_area(alt)}" if alt.area else "")
    if way is not None:
        two = isinstance(way.gives, tuple)
        names, total, grids = ((" + ".join(way.gives[0].names + way.gives[1].names), f"stated at {way.gives[0].accuracy + way.gives[1].accuracy:g} m in total",
                                way.gives[0].grids + way.gives[1].grids) if two else (way.gives.named(), way.gives.stated(), way.gives.grids))
        say.update(way=way.code[0], way2=way.code[-1], gives=names, gives_stated=total, with_grid=T["with_grid"].format(files=_files(grids)) if grids else "")
    default = lambda c: any(o.op.key == c.op.key for o in asker.listed(None))       # does PROJ have it among those it considers by default?
    more = [T["outside_too"].format(**say)] if outside else []

    if used.ballpark:
        if way is None and v.status == "grid_missing" and default(v.alternative):          # the missing grid is the way
            return "avoid_ballpark", [T["uses_ballpark"].format(**say), T["grid_is_the_way"].format(**{**say, "files": _files(alt.missing), "fetch": ": " + _how(alt)}), T["without_it"]]
        s = [T["uses_ballpark"].format(**say), T["no_way" if way is None else "two_steps_give" if two else "way_gives"].format(**say)]
        if v.status == "grid_to_related_system":
            entry, side, _ = asker.related
            s.append(T["related_to" if side == "target" else "related_from"].format(**{**say, **entry}))
        lacking = v.missing or (v.alternative if v.status == "grid_missing" else None)
        return "avoid_ballpark", s + ([_missing_too(lacking.op, "" if default(lacking) else T["and_not_by_default"])] if lacking else [])

    if v.status == "better_installed":
        s = [T["uses"].format(**say), *more, T["better_is_here"].format(**{**say, "files": _files(alt.grids)})]
        s.append(T["no_way" if way is None else "two_steps_give" if two else "way"].format(**say))
        return "name_the_operation", s + ([_missing_too(v.missing.op)] if v.missing else [])

    if v.status == "grid_missing":
        lost = alt.missing
        s = [T["uses"].format(**say), *more, T["better_needs"].format(**{**say, "files": _files(lost)})]
        if any(g.url is None for g in lost):
            s.append(T["no_address"].format(files=_files([g for g in lost if g.url is None])))
        else:
            s.append(T["other_address" if alt.elsewhere else "fetch_network_on" if network else "fetch"].format(urls=_urls(lost), commands=_commands(lost)))
        return "install_grid", s + ([] if default(v.alternative) else [T["not_by_default"]])

    if v.status == "grid_alternative":
        one = used.scope is not None and used.scope == alt.scope
        scope, alt_scope = (_short(o.scope or T["no_scope"], 3 * LONGEST) for o in (used, alt))
        s = [T["one_scope" if one else "scopes"].format(**say, scope=scope, alt_scope=alt_scope), *more]
        return "choose_by_scope", s + ([T["its_file"].format(alt=alt.named(), files=_names(alt.missing), how=_how(alt))] if alt.missing else [])

    if v.status == "grid_to_related_system":
        entry, side, _ = asker.related
        way_round = "to" if side == "target" else "from"
        geo = [crs.geodetic_crs.name for crs in (asker.source, asker.target)]
        system = asker.source if side == "source" else asker.target
        say.update(entry, asked=entry["asked_name"], coincide=entry["coincide_m"], authority=used.authority, a=geo[used.inverse], b=geo[not used.inverse],
                   based=T["based_on"].format(system=_with_code(system)) if system.is_projected else "")
        s = [T["uses_registered" if used.authority else "uses"].format(**say), *more]
        s += [T[k].format(**say) for k in (f"related_none_{way_round}", f"related_{way_round}", "related_ground",
                                           f"related_use_{way_round}" + ("_projected" if system.is_projected else ""))]
        return "use_related_system", s + ([T["its_file"].format(alt=alt.named(), files=_names(alt.missing), how=_how(alt))] if alt.missing else [])

    if outside:
        say["first"] = ("the first is at " if len(idx) > 1 else "it is at ") + f"longitude {asker.lon[idx[0]]:.5g}, latitude {asker.lat[idx[0]]:.5g}"
        s = [T["no_datum_change"], T["outside_no_change"]] if v.status == "no_datum_change" else [T["uses"], T["outside"]]
        return "check_points", [t.format(**say) for t in (*s, T["outside_look"])]
    if v.status == "no_datum_change":
        return "none", [T["no_datum_change"]]
    s = [T["uses_grid"].format(**say), T["none_better"]] if v.status == "grid_used" else [T["uses"].format(**say), T["none_known"]]
    if v.gap is not None:
        s[-1] = T["gap"].format(alt=v.gap.op.named(), alt_stated=v.gap.op.stated(), files=_files(v.gap.op.grids))
    if any(g.read_by_proj for g in used.grids):
        s.insert(1, T["reads_itself"])
    return "none", s


def _missing_too(op: _Op, more="") -> str:
    return TEXTS["missing_as_well"].format(files=_names(op.missing), alt=op.named(), alt_stated=op.stated(), how=_how(op) + more)


def _names(grids) -> str:
    return " and ".join(g.name for g in grids)


def _these(idx) -> str:
    return "these points" if len(idx) > 1 else "this point"


def _is(crs, code) -> bool:
    from pyproj import CRS
    return crs.equals(CRS(code), ignore_axis_order=True)


def _is_based_on(crs, code) -> bool:
    """Whether a system is a projected one and the geographic system with this code is its base."""
    return crs.is_projected and crs.geodetic_crs is not None and _is(crs.geodetic_crs, code)


def _with_code(crs) -> str:
    """A system by its name and the code it was given by. A system made from a string of parameters can have neither."""
    label = _label(crs)
    if crs.name in ("unknown", "unnamed", ""):
        return TEXTS["a_projected_system"]
    return crs.name if label == str(crs.name)[:60] else f"{crs.name} ({label})"


# ------------------------------------------------------------------------------------------------------- check
def check(source_crs, target_crs, points) -> CheckResult:
    """Which operation pyproj uses from one system to the other at these points, whether a grid is missing or not
    used, and what to do about it.

        r = check(31370, 3812, (152287, 176569))
        r.status, r.groups[0].message

    It describes what `pyproj.Transformer.from_crs(source_crs, target_crs, always_xy=True)` does with its default
    settings, in this environment, at these points. QGIS, GDAL, or a Transformer built with other options may
    choose otherwise. It describes a choice; it does not judge the accuracy on the ground.

    The systems are given as pyproj takes them: 31370, "EPSG:31370", a CRS. `points` are coordinates in the source
    system, x first (easting or longitude): one pair, or many. Points in one call can get different operations, so
    the result has groups: the points of a group have the same operation and the same diagnosis. Of more than
    1,000 points a sample is asked, spread over the area, and the result says so.

    check downloads nothing itself, leaves PROJ's network as it is, on or off, and changes no setting of pyproj.
    Where you have switched the network on, PROJ reads the parts of a grid it needs, as in any transformation.

    Where pyproj does not settle the answer the status is "undetermined", with the reason. No table of this package
    is read, and it works for every pair of systems pyproj knows, except compound ones, which carry heights."""
    import pyproj
    from pyproj.database import get_database_metadata
    from pyproj.exceptions import CRSError, ProjError
    from pyproj.network import is_network_enabled
    xy = _points(points)
    facts = dict(source_crs=_label(source_crs), target_crs=_label(target_crs), proj_version=pyproj.proj_version_str, pyproj_version=pyproj.__version__,
                 epsg_version=str(get_database_metadata("EPSG.VERSION")), network_on=bool(is_network_enabled()), points_given=len(xy))

    def unsettled(idx, reason):
        text = reason if reason.startswith("pyproj") else reason[0].upper() + reason[1:]
        return CheckGroup(tuple(int(i) for i in idx), UNDETERMINED, False, False, None, None, "none", text + ".")

    def nothing(reason):                                     # no point has an answer
        groups = (unsettled(range(len(xy)), reason),) if len(xy) else ()
        return CheckResult(UNDETERMINED, groups, points_asked=0, reason=reason, **facts)

    if len(xy) == 0:
        return nothing(TEXTS["no_points"])
    systems = []
    for which, value in (("source_crs", source_crs), ("target_crs", target_crs)):
        try:
            systems.append(_system(value))
        except CRSError:
            return nothing(TEXTS["unknown_system"].format(system=facts[which]))
        facts[which] = _label(systems[-1])
    for crs in systems:
        if crs.is_geocentric:
            return nothing(TEXTS["geocentric"].format(system=_label(crs)))
        if crs.is_compound or crs.is_vertical:
            flat = next((s for s in crs.sub_crs_list if not s.is_vertical), None)
            code = flat and flat.to_authority(min_confidence=100)
            part = f"{':'.join(code)} ({flat.name})" if code else flat and flat.name
            return nothing(TEXTS["heights"].format(system=_label(crs), ask=TEXTS["heights_ask"].format(part=part) if part else ""))
    source, target = systems
    try:
        default = pyproj.Transformer.from_crs(source, target, always_xy=True)
    except ProjError as e:
        return nothing(TEXTS["no_transformer"].format(why=_projs_words(e)))

    finite = np.isfinite(xy).all(axis=1)
    groups = [] if finite.all() else [unsettled(np.nonzero(~finite)[0], TEXTS["not_finite"])]
    asked = np.nonzero(finite)[0]
    asked = asked[_spread(xy[asked], MOST_POINTS)] if len(asked) else asked
    if len(asked):
        try:
            found = _groups(_Asker(source, target, xy[asked]), default, unsettled, facts["network_on"])
            groups += [replace(g, points=tuple(asked[list(g.points)].tolist())) for g in found]
        except _Unsettled as e:
            groups.append(unsettled(asked, str(e)))
    groups.sort(key=lambda g: g.points[0])
    states = {g.status for g in groups}
    status = states.pop() if len(states) == 1 else MIXED
    reason = "; ".join(g.message[:-1] for g in groups) if status == UNDETERMINED else None
    note = None if len(asked) == int(finite.sum()) else TEXTS["sample"].format(asked=len(asked), given=len(xy))
    return CheckResult(status, tuple(groups), points_asked=len(asked), reason=reason, note=note, **facts)


def _groups(asker, default, unsettled, network) -> list:
    """The groups of the asker's points, by their place among them."""
    out, failed, nowhere, by_op = [], [], [], {}
    for i in range(len(asker.xy)):
        if not (math.isfinite(asker.lon[i]) and math.isfinite(asker.lat[i])):
            nowhere.append(i)
            continue
        op, _ = asker.used(default, *asker.xy[i], (asker.source, asker.target))
        if op is None:
            failed.append(i)
        else:
            by_op.setdefault(op.key, (op, []))[1].append(i)
    if nowhere:
        out.append(unsettled(nowhere, TEXTS["no_place"].format(points=_these(nowhere))))
    if failed:
        said = asker.why_not(default, *asker.xy[failed[0]])
        files = list(dict.fromkeys(re.findall(r"Grid (\S+) is not available", said)))
        why = TEXTS["why_network"] if "network" in said.lower() else TEXTS["why_only_best"].format(files=_files(files)) if files else ""
        out.append(unsettled(failed, TEXTS["no_coordinates"].format(points=_these(failed), why=why)))
    same = {}
    for op, idx in by_op.values():
        idx = np.array(idx)
        outside = np.zeros(len(idx), bool) if op.box is None else ~op.holds(asker.lon[idx], asker.lat[idx])
        flag = dict(zip(idx.tolist(), outside.tolist()))
        parts = asker.by_place(idx) if op.changes_datum else [(idx, ())]
        for part, found in parts:
            for i, v in zip(part, _settle(asker, op, part, found)):
                key = (op.key, v.status, flag[int(i)]) + tuple(c and (c.op.key, c.side) for c in (v.alternative, v.missing, v.gap))
                same.setdefault(key, (op, v, flag[int(i)], []))[3].append(int(i))
    for op, v, outside, idx in same.values():
        idx = np.array(sorted(idx))
        ways = [(idx, None)]
        if op.ballpark or v.status == "better_installed":
            wanted = v.alternative.op if v.status == "better_installed" else None
            ways = _find_way(asker, idx, wanted)
            if op.ballpark and wanted is not None and any(w is None for _, w in ways):        # not that one: then any that passes
                ways = _find_way(asker, idx, None)
        for part, way in ways:
            advice, sentences = _message(asker, op, v, outside, part, way, network)
            other = v.alternative
            names = {} if other is None or other.side is None else {other.side + "_crs": asker.related[0]["related"]}
            gives = None if way is None else way.gives.public() if len(way.code) == 1 else _joined(way.gives)
            out.append(CheckGroup(tuple(int(i) for i in part), v.status, op.ballpark, bool(outside), op.public(), other.op.public(**names) if other else None,
                                  advice, " ".join(sentences), way.code if way else None, gives))
    return out


def _joined(two) -> CheckOperation:
    """Two operations, one after the other, as one."""
    a, b = (o.public() for o in two)
    scope = " ".join(f"{o.name}: {o.scope}" for o in (a, b) if o.scope) or None
    return CheckOperation(f"{a.name} + {b.name}", a.codes + b.codes, round(a.accuracy_m + b.accuracy_m, 6), scope, None,
                          a.uses_grid or b.uses_grid, a.grids + tuple(g for g in b.grids if g not in a.grids))


def _projs_words(e) -> str:
    """What PROJ said when it made no Transformer, without pyproj's frame around it."""
    m = re.search(r"Internal Proj Error: (?:\w+: )?([^.()]*(?:\([^()]*\))?)", str(e))
    text = m.group(1).strip() if m else ""
    return f": {text}" if text and not re.search(r"\b(error|wrong|bug|fault|fails|ignores|overlooks|skips|silently)\b", text, re.I) else ""
