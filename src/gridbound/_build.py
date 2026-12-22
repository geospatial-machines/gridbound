"""Building a table from a grid: the scan, the rate per cell, the validated area.

Needs pyproj and the optional "build" dependencies (tifffile, pyshp, pillow). docs/METHOD.md gives the method:
the rate of a cell from its four corners, with a margin for what is not bilinear in it. The constants of the
margin come from interval arithmetic where `_proof.py` has the formulas, and are estimated elsewhere.
"""
from __future__ import annotations

import hashlib
import re
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import __version__
from . import _table as T

MARGIN_C = 8.0            # the estimated constant: a = c * r_D, b = c * r_p
MASK_RES = 0.002          # degrees, raster of the land mask
BLOCK_KM = 10.0
DELTA_MAX = 0.5           # a cell whose delta (docs/PROOF.md, section 3) is above this gets no rate: 1 - delta must not be small
WINDOW_MARGIN = 2         # cells kept around the box
STRETCH_HEADROOM = 1.02   # on the measured stretch of the target projection, where no bound on it by interval arithmetic is at hand
BORDER_FACTOR = 1.001     # on the rate of a cell at the border of its grid: the rate also holds 1e-4 of a cell beyond


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sorted_apply(f, x, y):
    """Apply a transformation to points in spatial order. PROJ reads a large compressed grid block by block;
    in scattered order it reads the same blocks again and again. The result per point is the same."""
    order = np.lexsort((x, np.round(y, -3)))
    e, n = f(x[order], y[order])
    oe, on = np.empty_like(e), np.empty_like(n)
    oe[order], on[order] = e, n
    return oe, on


def smax2(a, b, c, d):
    f = a * a + b * b + c * c + d * d
    det = a * d - b * c
    return np.sqrt(0.5 * (f + np.sqrt(np.maximum(f * f - 4 * det * det, 0.0))))


def smin2(a, b, c, d):
    f = a * a + b * b + c * c + d * d
    det = a * d - b * c
    return np.sqrt(np.maximum(0.5 * (f - np.sqrt(np.maximum(f * f - 4 * det * det, 0.0))), 0.0))


@dataclass
class Op:
    """One operation between the two projected systems, as PROJ lists it."""
    name: str
    code: str
    accuracy: float
    scope: str
    area: str
    bbox: tuple
    pipeline: str
    grids: list
    transformer: object = field(repr=False, default=None)

    def apply(self, x, y):
        e, n = self.transformer.transform(x, y, errcheck=False)
        return np.asarray(e, dtype=float), np.asarray(n, dtype=float)

    def holds(self, lon, lat):
        w, s, e, n = self.bbox
        return (lon >= w) & (lon <= e) & (lat >= s) & (lat <= n)

    def backwards(self, x, y):
        """The operation run from the target system to the source system."""
        from pyproj.enums import TransformDirection
        e, n = self.transformer.transform(x, y, direction=TransformDirection.INVERSE, errcheck=False)
        return np.asarray(e, dtype=float), np.asarray(n, dtype=float)


class Backwards:
    """An operation seen from its target system: `apply` runs it backwards."""

    def __init__(self, op):
        self.op, self.name, self.code = op, "Inverse of " + op.name, op.code

    def apply(self, x, y):
        return self.op.backwards(x, y)


def _code(o) -> str:
    j = o.to_json_dict().get("id") or {}
    auth = re.sub(r"(INVERSE|DERIVED_FROM)\(|\)", "", str(j.get("authority", "")))
    return f"{auth}:{j.get('code')}" if auth else ""


def describe(t) -> Op:
    steps = t.operations or [t]
    mids = [o for o in steps if o.type_name != "Conversion"] or steps
    grids = [g.short_name for o in steps for g in getattr(o, "grids", [])]
    area = t.area_of_use
    return Op(name=" + ".join(o.name for o in mids), code="+".join(c for c in (_code(o) for o in mids) if c),
              accuracy=float(t.accuracy) if t.accuracy is not None else -1.0,
              scope=" | ".join(o.scope for o in mids if o.scope), area=area.name if area else "",
              bbox=tuple(area.bounds) if area else (-180.0, -90.0, 180.0, 90.0), pipeline=t.definition, grids=grids, transformer=t)


def list_operations(source_crs, target_crs) -> list[Op]:
    from pyproj.transformer import TransformerGroup
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tg = TransformerGroup(source_crs, target_crs, always_xy=True)
    return [describe(t) for t in tg.transformers]


def grid_geometry(path, ifd=0) -> dict:      # kept for tools that only need the geometry of one grid
    import tifffile
    with tifffile.TiffFile(path) as tf:
        page = tf.pages[ifd]
        sx, sy = page.tags["ModelPixelScaleTag"].value[:2]
        tie = page.tags["ModelTiepointTag"].value
        md = page.tags["GDAL_METADATA"].value if "GDAL_METADATA" in page.tags else ""
        interp = re.findall(r'name="interpolation_method"[^>]*>([^<]*)<', md)
        ny, nx = page.shape[-2], page.shape[-1]
        n_ifd = len(tf.pages)
    if interp and interp[0].strip().lower() != "bilinear":
        raise BuildError(f"the grid is not interpolated bilinearly: {interp[0]}")
    lat_top = float(tie[4])
    return dict(lon0=float(tie[3]), lat0=lat_top - (ny - 1) * float(sy), dlon=float(sx), dlat=float(sy),
                nx_nodes=int(nx), ny_nodes=int(ny), grids_in_file=int(n_ifd))


class BuildError(RuntimeError):
    """A rule of the build is not met; the region is left out, with this reason."""


class LandMask:
    """Where a point lies onshore in the country: Natural Earth 1:10m map units, drawn on a raster of
    0.002 degrees (about 200 m) over a box. `wrap` is the western limit of the longitudes used
    (for a grid across the 180th meridian, longitudes run from wrap to wrap + 360)."""

    def __init__(self, ne_zip, select, box, wrap=None):
        import shapefile
        from PIL import Image, ImageDraw
        Image.MAX_IMAGE_PIXELS = None
        self.w, self.s = box[0] - 0.05, box[1] - 0.05
        e, n = box[2] + 0.05, box[3] + 0.05
        self.nx, self.ny = int(np.ceil((e - self.w) / MASK_RES)), int(np.ceil((n - self.s) / MASK_RES))
        img = Image.new("1", (self.nx, self.ny), 0)
        drw = ImageDraw.Draw(img)
        # The parts of the shapefile are read from the zip into memory. Given the zip itself, pyshp unpacks them
        # into the user's temporary folder and leaves them there: 10 to 36 MB for every mask built.
        import io
        import zipfile
        with zipfile.ZipFile(ne_zip) as z:
            part = {n.rsplit(".", 1)[1].lower(): io.BytesIO(z.read(n)) for n in z.namelist() if n.lower().endswith((".shp", ".shx", ".dbf"))}
        r = shapefile.Reader(shp=part["shp"], shx=part["shx"], dbf=part["dbf"])
        names = [f[0] for f in r.fields[1:]]
        k = names.index(select["field"])
        area = lambda p: 0.5 * np.sum(p[:-1, 0] * p[1:, 1] - p[1:, 0] * p[:-1, 1])
        shifts = (0.0,) if wrap is None else (0.0, 360.0, -360.0)
        for i, rec in enumerate(r.records()):
            if rec[k] not in select["values"]:
                continue
            shp = r.shape(i)
            parts = list(shp.parts) + [len(shp.points)]
            rings = [np.array(shp.points[parts[q]:parts[q + 1]]) for q in range(len(parts) - 1)]
            for hole in (False, True):          # shapefile: outer rings run clockwise, holes counter-clockwise
                for p in rings:
                    if (area(p) > 0) != hole:
                        continue
                    for dx in shifts:
                        q = p + np.array([dx, 0.0])
                        if q[:, 0].max() < self.w or q[:, 0].min() > e or q[:, 1].max() < self.s or q[:, 1].min() > n:
                            continue
                        drw.polygon([((x - self.w) / MASK_RES, (n - y) / MASK_RES) for x, y in q], fill=0 if hole else 1)
        self.mask = np.asarray(img, dtype=bool)[::-1]

    def onshore(self, lon, lat):
        i = np.floor((np.asarray(lon) - self.w) / MASK_RES)
        j = np.floor((np.asarray(lat) - self.s) / MASK_RES)
        with np.errstate(invalid="ignore"):
            ok = np.isfinite(i) & np.isfinite(j) & (i >= 0) & (j >= 0) & (i < self.nx) & (j < self.ny)
        return ok & self.mask[np.where(ok, j, 0).astype(int), np.where(ok, i, 0).astype(int)]


def cell_rates(DE, DN, X, Y, interval_ab=None, info=None):
    """The rate per grid cell, from the difference field D and the source position on the half-spacing
    lattice (nodes at even indices). The margin in the form of docs/METHOD.md, with the estimated constants:

        rho = (rho_corner (1 + delta_B) + a / sigma) / (1 - delta),   delta = delta_B + b / sigma,
        a = c r_D,  b = c r_p,  c = 8,

    r_D and r_p being the largest remainder of D and of the position at the five midpoints of the cell, and
    sigma the smallest singular value of the position's corner Jacobian, the least over the four corners.
    A cell has no rate (nan) unless every corner Jacobian is invertible and delta, with all allowances in
    it, is at most DELTA_MAX. Returns rate (per metre), sigma (metres per cell) and the largest |D| over the
    cell's points. `info`, a dict, collects the largest delta of the cells with a rate and the number of
    cells that a delta between DELTA_MAX and 1 leaves without one."""
    def corners(F):
        return F[0:-2:2, 0:-2:2], F[0:-2:2, 2::2], F[2::2, 0:-2:2], F[2::2, 2::2]       # 00, 10, 01, 11

    def mids(F):
        f00, f10, f01, f11 = corners(F)
        return [F[0:-2:2, 1::2] - 0.5 * (f00 + f10), F[2::2, 1::2] - 0.5 * (f01 + f11),
                F[1::2, 0:-2:2] - 0.5 * (f00 + f01), F[1::2, 2::2] - 0.5 * (f10 + f11),
                F[1::2, 1::2] - 0.25 * (f00 + f10 + f01 + f11)]

    def edges(F):
        f00, f10, f01, f11 = corners(F)
        return {0: f10 - f00, 1: f11 - f01}, {0: f01 - f00, 1: f11 - f10}

    ex_xi, ex_eta = edges(X)
    ey_xi, ey_eta = edges(Y)
    de_xi, de_eta = edges(DE)
    dn_xi, dn_eta = edges(DN)
    with np.errstate(invalid="ignore", divide="ignore"):
        rho_c, sigma, P = None, None, {}
        for a in (0, 1):
            for b in (0, 1):
                p11, p12, p21, p22 = ex_xi[b], ex_eta[a], ey_xi[b], ey_eta[a]
                a11, a12, a21, a22 = de_xi[b], de_eta[a], dn_xi[b], dn_eta[a]
                det = p11 * p22 - p12 * p21
                i11, i12, i21, i22 = p22 / det, -p12 / det, -p21 / det, p11 / det
                r = smax2(a11 * i11 + a12 * i21, a11 * i12 + a12 * i22, a21 * i11 + a22 * i21, a21 * i12 + a22 * i22)
                rho_c = r if rho_c is None else np.maximum(rho_c, r)
                s = smin2(p11, p12, p21, p22)
                sigma = s if sigma is None else np.minimum(sigma, s)
                P[(a, b)] = (p11, p12, p21, p22, i11, i12, i21, i22)
        delta_b = np.zeros_like(rho_c)
        for k1, v1 in P.items():
            for k2, v2 in P.items():
                if k1 == k2:
                    continue
                p11, p12, p21, p22 = v1[:4]
                i11, i12, i21, i22 = v2[4:]
                delta_b = np.maximum(delta_b, smax2(p11 * i11 + p12 * i21 - 1.0, p11 * i12 + p12 * i22,
                                                    p21 * i11 + p22 * i21, p21 * i12 + p22 * i22 - 1.0))
        r_d = np.max([np.hypot(u, v) for u, v in zip(mids(DE), mids(DN))], axis=0)
        r_p = np.max([np.hypot(u, v) for u, v in zip(mids(X), mids(Y))], axis=0)
        a_, b_ = MARGIN_C * r_d, MARGIN_C * r_p
        if interval_ab is not None:                        # interval-checked constants (docs/PROOF.md) in place of the estimated ones
            a_, b_ = interval_ab
        delta = delta_b + b_ / sigma
        rate = (rho_c * (1.0 + delta_b) + a_ / sigma) / (1.0 - delta) * (1.0 + 1e-9 if interval_ab is not None else 1.0)
        if info is not None:
            fin = np.isfinite(rate) & (delta < 1.0)
            info["refused"] = info.get("refused", 0) + int((fin & (delta > DELTA_MAX)).sum())
            kept = delta[fin & (delta <= DELTA_MAX)]
            if kept.size:
                info["delta_max"] = max(info.get("delta_max", 0.0), float(kept.max()))
        rate = np.where((delta <= DELTA_MAX) & np.isfinite(rate), rate, np.nan)
        absd = np.hypot(DE, DN)
        big = np.maximum.reduce([absd[0:-2:2, 0:-2:2], absd[0:-2:2, 2::2], absd[2::2, 0:-2:2], absd[2::2, 2::2],
                                 absd[0:-2:2, 1::2], absd[2::2, 1::2], absd[1::2, 0:-2:2], absd[1::2, 2::2], absd[1::2, 1::2]])
    return rate, sigma, big, absd[1::2, 1::2]


@dataclass
class Built:
    """One table as built, before validation."""
    header: dict
    parts: list                          # per grid: codes, valid, jumps
    op: Op
    ref: Op
    block: tuple | None = None           # (header, parts) of the block variant, or None
    inverse: bool = False                # a table for the opposite direction: points in the new system
    notes: list = field(default_factory=list)


PROBES = ((0.5, 0.5), (0.25, 0.25), (0.75, 0.25), (0.25, 0.75), (0.75, 0.75))


def _pipeline_step(step: str) -> str:
    return " ".join("+" + tok for tok in step.split())


def build_region(spec: dict, grid_path, ne_zip, *, operations=None, log=print) -> list[Built]:
    """Build the tables of one region: one pair of projected systems on one grid file. Raises BuildError if
    a rule is not met. `operations`: names or codes of coarse operations to build; default, those that are
    the best operation without a grid somewhere in the area."""
    from pyproj import CRS, Transformer, __version__ as pyproj_version, proj_version_str
    from pyproj.database import get_database_metadata
    from pyproj.enums import TransformDirection

    from ._grid import GridFile

    key = spec["key"]
    grid_path = Path(grid_path)
    src, tgt = CRS.from_user_input(spec["source_crs"]), CRS.from_user_input(spec["target_crs"])
    for c, what in ((src, "source"), (tgt, "target")):
        if not c.is_projected or c.axis_info[0].unit_name != "metre":
            raise BuildError(f"the {what} system is not a projected system in metres")
    ops = list_operations(src, tgt)
    refs = [o for o in ops if o.grids == [grid_path.name]]
    if not refs:
        raise BuildError(f"PROJ lists no operation that uses {grid_path.name} alone between these systems")
    ref = refs[0]
    gridless = [o for o in ops if not o.grids and o.accuracy > 0 and "Ballpark" not in o.name]
    if not gridless:
        raise BuildError("no operation without a grid that has a stated accuracy")
    steps = [x.strip() for x in ref.pipeline.split(" step ")[1:]]
    if not (len(steps) == 3 and steps[0].startswith("inv ") and steps[1].startswith("proj=hgridshift") and " inv" not in " " + steps[1]):
        raise BuildError("the reference is not: inverse projection, grid forward, projection")
    to_geo_def = "+proj=pipeline +step " + _pipeline_step(steps[0]) + " +step +proj=unitconvert +xy_in=rad +xy_out=deg"
    to_geo = Transformer.from_pipeline(to_geo_def)
    fwd = Transformer.from_pipeline("+proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad +step " + _pipeline_step(steps[2]))

    GF = GridFile(grid_path)
    bad = sorted({g.interpolation for g in GF.grids} - {"bilinear"})
    if bad:
        raise BuildError(f"the grid is not interpolated bilinearly: {', '.join(bad)}")
    if src.area_of_use is None:
        raise BuildError("the source system has no area of use")
    # Which grid PROJ applies where, and what it gives: this library's reading against PROJ's own grid step,
    # grid by grid, inside each grid and across each of its sides. A small sub-grid placed otherwise than
    # PROJ places it would not show at random points of the whole area.
    hg = Transformer.from_pipeline("+proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad +step +proj=hgridshift +grids="
                                   + grid_path.name + " +step +proj=unitconvert +xy_in=rad +xy_out=deg")
    rs = np.random.default_rng(4321)
    for g in GF.grids:
        cl, ca = [rs.uniform(g.west, g.east, 300)], [rs.uniform(g.south, g.north, 300)]
        for q in range(4):
            t_, off = rs.uniform(0, 1, 100), rs.uniform(-3, 3, 100) * g.eps
            if q < 2:
                cl.append(g.west + t_ * (g.east - g.west)); ca.append((g.south if q == 0 else g.north) + off)
            else:
                cl.append((g.west if q == 2 else g.east) + off); ca.append(g.south + t_ * (g.north - g.south))
        cl, ca = np.concatenate(cl), np.concatenate(ca)
        pl, pp = hg.transform(cl, ca, errcheck=False)
        dl, dp, _ = GF.shift(cl, ca)
        with np.errstate(invalid="ignore"):
            dlon = (np.asarray(pl) - cl - np.degrees(dl) + 180.0) % 360.0 - 180.0
            dm = np.hypot(dlon * 111_000.0 * np.cos(np.radians(ca)), (np.asarray(pp) - ca - np.degrees(dp)) * 110_500.0)
        differs = int((np.isfinite(np.asarray(pl)) != np.isfinite(dl)).sum())
        if differs or (np.isfinite(dm).any() and float(np.nanmax(dm)) > 1e-6):
            raise BuildError(f"PROJ and this library's reading of the grid file disagree in or around grid {g.name!r}: "
                             f"{float(np.nanmax(dm)) if np.isfinite(dm).any() else float('nan'):.3g} m, coverage differs at {differs} points")
    gw, ge = min(g.west for g in GF.grids), max(g.east for g in GF.grids)
    gs, gn = min(g.south for g in GF.grids), max(g.north for g in GF.grids)
    wrap = gw if (gw < -180 or ge > 180) else None        # a grid across the 180th meridian

    def unwrap(lon):
        if wrap is None:
            return lon
        return np.where(lon < wrap, lon + 360.0, np.where(lon >= wrap + 360.0, lon - 360.0, lon))

    def box_of(b):                                         # an EPSG box in the grid's longitudes
        w, s_, e, n = b
        if wrap is not None:
            if e < w:                                      # the box itself crosses the 180th meridian
                e += 360.0
            if w >= ge:                                    # the same place, a turn further east or west than the grid
                w, e = w - 360.0, e - 360.0
            elif e <= gw:
                w, e = w + 360.0, e + 360.0
        return (w, s_, e, n)

    boxes = [box_of(src.area_of_use.bounds), box_of(ref.bbox), (gw, gs, ge, gn)]
    box = (max(b[0] for b in boxes), max(b[1] for b in boxes), min(b[2] for b in boxes), min(b[3] for b in boxes))
    if not (box[0] < box[2] and box[1] < box[3]):
        raise BuildError("the source system, the reference operation and the grid do not share an area")
    in_box = lambda lon, lat: (lon >= box[0]) & (lon <= box[2]) & (lat >= box[1]) & (lat <= box[3])
    if isinstance(ne_zip, dict):                           # one file of shapes per kind of mask
        ne_zip = ne_zip[spec["mask"].get("source", "admin0")]
    land = LandMask(ne_zip, spec["mask"], box, wrap)

    def op_holds(o, lon, lat):
        w, s_, e, n = box_of(o.bbox)
        return (lon >= w) & (lon <= e) & (lat >= s_) & (lat <= n)

    def geo_to_source(lon, lat):
        x, y = to_geo.transform(lon, lat, direction=TransformDirection.INVERSE, errcheck=False)
        return np.asarray(x, dtype=float), np.asarray(y, dtype=float)

    def reference_of(g, lon, lat):
        """Where the reference puts a point if grid g applies there: the target projection of the point
        shifted by g's own bilinear field."""
        dl, dp = g.shift(lon, lat)
        e, n = fwd.transform(lon + np.degrees(dl), lat + np.degrees(dp), errcheck=False)
        return np.asarray(e, dtype=float), np.asarray(n, dtype=float)

    # the windows, and the validated cells of each grid
    wins, probes, flags = {}, {}, {}
    for g in GF.grids:
        if g.east < box[0] or g.west > box[2] or g.north < box[1] or g.south > box[3]:
            wins[g.index] = (0, 0, 0, 0)
            continue
        NX, NY = g.nx - 1, g.ny - 1
        i0 = max(0, int(np.floor((box[0] - g.west) / g.dlon)) - WINDOW_MARGIN)
        i1 = min(NX, int(np.ceil((box[2] - g.west) / g.dlon)) + WINDOW_MARGIN)
        j0 = max(0, int(np.floor((box[1] - g.south) / g.dlat)) - WINDOW_MARGIN)
        j1 = min(NY, int(np.ceil((box[3] - g.south) / g.dlat)) + WINDOW_MARGIN)
        nx, ny = max(0, i1 - i0), max(0, j1 - j0)
        wins[g.index] = (i0, j0, nx, ny)
        if nx == 0 or ny == 0:
            continue
        # a point of each cell where this grid is the one PROJ applies: the centre, else a quarter point
        plon, plat = np.full((ny, nx), np.nan), np.full((ny, nx), np.nan)
        need = np.ones((ny, nx), dtype=bool)
        for u, v in PROBES:
            lon = g.west + (i0 + np.arange(nx) + u) * g.dlon
            lat = g.south + (j0 + np.arange(ny) + v) * g.dlat
            LO, LA = np.meshgrid(lon, lat)
            hit = need & (GF.active(LO, LA) == g.index)
            plon[hit], plat[hit] = LO[hit], LA[hit]
            need &= ~hit
            if not need.any():
                break
        with np.errstate(invalid="ignore"):
            flags[g.index] = np.isfinite(plon) & in_box(plon, plat) & land.onshore(plon, plat)
        probes[g.index] = (plon, plat)
    if not any(f.any() for f in flags.values()):
        raise BuildError("no grid cell lies onshore in the country inside the box")

    # the coarse operation at each validated cell: smallest stated accuracy among those whose box holds it
    best = {}
    for gi, f in flags.items():
        plon, plat = probes[gi]
        b_, acc = np.full(f.shape, -1), np.full(f.shape, np.inf)
        with np.errstate(invalid="ignore"):
            for k, o in enumerate(gridless):
                m = op_holds(o, plon, plat) & (o.accuracy < acc)
                b_[m], acc[m] = k, o.accuracy
        best[gi] = b_
    if operations:
        want = [str(w).lower() for w in operations]
        used = [k for k, o in enumerate(gridless) if o.name.lower() in want or o.code.lower() in want or o.code.lower().split("+")[-1] in want]
    else:
        used = sorted(set(np.concatenate([np.unique(best[gi][f]) for gi, f in flags.items() if f.any()]).tolist()) - {-1})
    if not used:
        raise BuildError("no operation without a grid holds a cell of the area in its EPSG box")

    # the interval-checked margin (docs/PROOF.md), for the coarse operations whose formulas the module has
    margins, proof_notes = {}, {}
    if spec.get("interval_check", True):
        try:
            from . import _proof as PF
        except ImportError:
            PF = None
        for k in used if PF is not None else []:
            parts3 = PF.coarse_parts(gridless[k].pipeline)
            if parts3 is None:
                proof_notes[k] = "the coarse operation is not: inverse projection, Helmert chain, projection"
                continue
            if parts3[0] != steps[0][4:] or parts3[2] != steps[2]:
                proof_notes[k] = "the coarse operation and the reference do not use the same two projections"
                continue
            F = PF.Formulas(*parts3)
            if not F.ok:
                proof_notes[k] = "a projection method or a Helmert form the proof module does not have"
                continue
            # PROJ against the formulas, at nodes of validated cells
            rs = np.random.default_rng(777)
            worst_node, n_nodes = 0.0, 0
            n_valid_grids = max(1, sum(1 for f_ in flags.values() if f_.any()))
            for g in GF.grids:
                f = flags.get(g.index)
                if f is None or not f.any():
                    continue
                i0, j0, nx, ny = wins[g.index]
                jj, ii = np.nonzero(f)
                pick = rs.choice(len(jj), size=min(len(jj), max(8, -(-64 // n_valid_grids))), replace=False)
                lon = g.west + (i0 + ii[pick]) * g.dlon
                lat = g.south + (j0 + jj[pick]) * g.dlat
                sx, sy = geo_to_source(lon, lat)
                cE, cN = gridless[k].apply(sx, sy)
                gl, gp = to_geo.transform(sx, sy, errcheck=False)        # as the scan does: at PROJ's view of the point
                rE, rN = reference_of(g, unwrap(np.asarray(gl, dtype=float)), np.asarray(gp, dtype=float))
                for q in range(len(pick)):
                    sh = (g.lon_shift[j0 + jj[pick[q]], i0 + ii[pick[q]]], g.lat_shift[j0 + jj[pick[q]], i0 + ii[pick[q]]])
                    try:
                        fp, fc, fr = F.point(float(lon[q]), float(lat[q]), sh)
                    except Exception:
                        worst_node = np.inf
                        break
                    # the two things the proof takes from PROJ at a node: the position and the difference field
                    worst_node = max(worst_node, np.hypot(fp[0] - sx[q], fp[1] - sy[q]),
                                     np.hypot((fc[0] - fr[0]) - (cE[q] - rE[q]), (fc[1] - fr[1]) - (cN[q] - rN[q])))
                    n_nodes += 1
            if not worst_node <= 0.25 * PF.EPS_NODE_M:
                proof_notes[k] = f"PROJ and the formulas differ by {worst_node:.3g} m at a node, more than a quarter of the allowance"
                continue
            margins[k] = PF.Margin(F, block_deg=float(spec.get("proof_block_deg", 0.25)))
            margins[k].node_check = dict(nodes=n_nodes, largest_difference_m=float(worst_node))

    # my reading of the grid file against PROJ's own reference operation, at random points of the box
    rng = np.random.default_rng(12345)
    tl, tp = rng.uniform(box[0], box[2], 20_000), rng.uniform(box[1], box[3], 20_000)
    act = GF.active(tl, tp)
    tx, ty = geo_to_source(tl, tp)
    pE, pN = ref.apply(tx, ty)
    # PROJ's own view of where these points are: for a projection whose inverse is only approximate (the New
    # Zealand Map Grid, to 0.1 mm) it differs a little from the point we started from, and both operations
    # start from it
    tl2, tp2 = to_geo.transform(tx, ty, errcheck=False)
    tl2, tp2 = unwrap(np.asarray(tl2, dtype=float)), np.asarray(tp2, dtype=float)
    worst = 0.0
    for gi in np.unique(act[act >= 0]):
        m = act == gi
        mE, mN = reference_of(GF.grids[gi], tl2[m], tp2[m])
        d = np.hypot(mE - pE[m], mN - pN[m])
        if np.isfinite(d).any():
            worst = max(worst, float(np.nanmax(d)))
    disagree = int((np.isfinite(pE) != (act >= 0)).sum())
    if worst > 1e-6 or disagree:
        raise BuildError(f"the grid file as read here differs from PROJ's reference: {worst:.3g} m, {disagree} points")

    # the scan of each grid, in strips of rows
    codes = {k: {} for k in used}
    dmax = {k: {} for k in used}
    dcen = {k: {} for k in used}
    sig_min = np.inf
    # the opposite direction: the field is (coarse backwards - grid backwards) in the old system, as a function
    # of the position in the new system. In the cells of the grid: position = where the reference puts the
    # lattice, field = the coarse operation run backwards from there, minus the lattice point itself.
    want_inverse = bool(spec.get("inverse", True))
    icodes = {k: {} for k in used}
    idmax = {k: {} for k in used}
    idcen = {k: {} for k in used}
    isig_min, islack = np.inf, {k: 0.0 for k in used}
    dstat, idstat = {k: {} for k in used}, {k: {} for k in used}          # delta: largest, and cells it leaves without a rate
    for g in GF.grids:
        i0, j0, nx, ny = wins[g.index]
        if nx == 0 or ny == 0:
            continue
        for k in used:
            codes[k][g.index] = np.full((ny, nx), T.NO_RATE, dtype=np.uint8)
            dmax[k][g.index] = np.zeros((ny, nx), dtype=np.float32)
            dcen[k][g.index] = np.zeros((ny, nx), dtype=np.float32)
            icodes[k][g.index] = np.full((ny, nx), T.NO_RATE, dtype=np.uint8)
            idmax[k][g.index] = np.zeros((ny, nx), dtype=np.float32)
            idcen[k][g.index] = np.zeros((ny, nx), dtype=np.float32)
        for k in used:
            if k in margins:
                margins[k].prepare(g, i0, j0, nx, ny)
        rows = max(4, int(1_500_000 // (2 * nx + 1) // 2))
        llon = g.west + i0 * g.dlon + np.arange(2 * nx + 1) * g.dlon / 2
        for ja in range(0, ny, rows):
            jb = min(ny, ja + rows)
            llat = g.south + (j0 + ja) * g.dlat + np.arange(2 * (jb - ja) + 1) * g.dlat / 2
            LON, LAT = np.meshgrid(llon, llat)
            # a cell at the border of its grid also serves the sliver beyond it, where its field is continued
            border_factor = np.ones((jb - ja, nx))
            if i0 == 0:
                border_factor[:, 0] = BORDER_FACTOR
            if i0 + nx == g.nx - 1:
                border_factor[:, -1] = BORDER_FACTOR
            if j0 + ja == 0:
                border_factor[0, :] = BORDER_FACTOR
            if j0 + jb == g.ny - 1:
                border_factor[-1, :] = BORDER_FACTOR
            x, y = geo_to_source(LON.ravel(), LAT.ravel())
            gl, gp = to_geo.transform(x, y, errcheck=False)            # where PROJ takes these points to be
            rE, rN = reference_of(g, unwrap(np.asarray(gl, dtype=float)), np.asarray(gp, dtype=float))
            X, Y = x.reshape(LON.shape), y.reshape(LON.shape)
            for k in used:
                cE, cN = gridless[k].apply(x, y)
                with np.errstate(invalid="ignore"):
                    pr = margins[k].cell_ab(g, i0, j0 + ja, nx, jb - ja) if k in margins else None
                    rate, sigma, big, cen = cell_rates((cE - rE).reshape(LON.shape), (cN - rN).reshape(LON.shape), X, Y, interval_ab=pr, info=dstat[k])
                    rate = rate * border_factor
                codes[k][g.index][ja:jb] = T.quantise(rate * 1e6)
                dmax[k][g.index][ja:jb], dcen[k][g.index][ja:jb] = big, cen
                if np.isfinite(sigma).any():
                    sig_min = min(sig_min, float(np.nanmin(sigma)))
                if want_inverse:
                    bE, bN = gridless[k].backwards(rE, rN)
                    with np.errstate(invalid="ignore"):
                        ir, isg, ibig, icen = cell_rates((bE - x).reshape(LON.shape), (bN - y).reshape(LON.shape),
                                                         rE.reshape(LON.shape), rN.reshape(LON.shape), info=idstat[k])
                        # how far the coarse operation run backwards can land from the true source position,
                        # anywhere in a cell: the largest value at its nine lattice points plus its change across it
                        reach = np.where(np.isfinite(ibig), ibig + np.where(np.isfinite(ir), ir, np.inf) * 2.0 * isg, 0.0)
                    icodes[k][g.index][ja:jb] = T.quantise(ir * 1e6)
                    idmax[k][g.index][ja:jb], idcen[k][g.index][ja:jb] = ibig, icen
                    if np.isfinite(isg).any():
                        isig_min = min(isig_min, float(np.nanmin(isg)))
                    if reach.size:
                        islack[k] = max(islack[k], float(np.max(reach)))
    if not np.isfinite(sig_min):
        raise BuildError("the scan gave no finite cell")

    # The charge at the sides of each grid (docs/METHOD.md, "Edges between grids"). PROJ widens the extent of
    # a grid by eps = (resX + resY) * 1e-5, takes the first grid in its order whose widened extent holds the
    # point, and inside the sliver between the extent and the widened extent uses the grid's values on its
    # edge. So the field switches grids on the widened line, and the switch is the difference of the two
    # applied shifts there. Along that line both shifts are piecewise linear, with breaks only at the nodes
    # and the widened bounds of the grids of the file: the largest difference on a stretch between two breaks
    # is at one of its two ends. That is computed here, at every break, for the two grids PROJ applies just
    # inside and just outside the line, and turned into metres with an upper bound on the stretch of the
    # target projection. To it comes twice the largest difference, in the sliver, between the grid's edge
    # values and its bilinear field continued (the change of the shift over the sliver).
    for g in GF.grids:
        if max(g.dlon / g.dlat, g.dlat / g.dlon) >= 8.99:     # at nine the sliver is as wide as PROJ's tolerance: refused from just below
            raise BuildError("a grid with cells nine times longer than wide, or more: PROJ's sliver rule is not covered")
    eta = min(g.eps for g in GF.grids) / 16.0
    breaks_lon = np.unique(np.concatenate([np.concatenate([g.west + np.arange(g.nx) * g.dlon, [g.west - g.eps, g.east + g.eps]]) for g in GF.grids]))
    breaks_lat = np.unique(np.concatenate([np.concatenate([g.south + np.arange(g.ny) * g.dlat, [g.south - g.eps, g.north + g.eps]]) for g in GF.grids]))
    # the stretch of the target projection, metres per radian, measured at random points of the box
    hd = 1e-4
    ql, qp = rng.uniform(box[0], box[2] - hd, 4_000), rng.uniform(box[1], box[3] - hd, 4_000)
    q0, q1, q2 = (fwd.transform(ql + a_, qp + b_, errcheck=False) for a_, b_ in ((0, 0), (hd, 0), (0, hd)))
    hr = np.radians(hd)
    with np.errstate(invalid="ignore"):
        stretch = smax2((q1[0] - q0[0]) / hr, (q2[0] - q0[0]) / hr, (q1[1] - q0[1]) / hr, (q2[1] - q0[1]) / hr)
    stretch = float(np.nanmax(stretch))
    if not stretch < 7.5e6:
        raise BuildError(f"the target projection stretches by {stretch:.4g} m per radian in the box: not a projection for this area")
    # The upper bound used for the charge: by interval arithmetic where the module has the target projection (the largest
    # |DQ| over the blocks of the window, by interval arithmetic), else the measured value with headroom.
    interval_stretch = max((m_.stretch for m_ in margins.values() if m_.blocks and not m_.failed), default=0.0)
    if interval_stretch > 0:
        lam, lam_how = interval_stretch, "by interval arithmetic: the largest stretch over the blocks of the window"
    else:
        lam, lam_how = STRETCH_HEADROOM * stretch, f"measured at 4,000 points of the box, times {STRETCH_HEADROOM}"

    def border_steepness(g, side):
        """Per border cell of this side: the largest change of the shift along an edge of the cell, radians."""
        sl, sp = g.lon_shift, g.lat_shift
        if side in "SN":
            r = 0 if side == "S" else g.ny - 2
            a_ = np.hypot(np.diff(sl[r].astype(np.float64)), np.diff(sp[r].astype(np.float64)))
            b_ = np.hypot(np.diff(sl[r + 1].astype(np.float64)), np.diff(sp[r + 1].astype(np.float64)))
            c_ = np.hypot(sl[r + 1].astype(np.float64) - sl[r], sp[r + 1].astype(np.float64) - sp[r])
        else:
            r = 0 if side == "W" else g.nx - 2
            a_ = np.hypot(np.diff(sl[:, r].astype(np.float64)), np.diff(sp[:, r].astype(np.float64)))
            b_ = np.hypot(np.diff(sl[:, r + 1].astype(np.float64)), np.diff(sp[:, r + 1].astype(np.float64)))
            c_ = np.hypot(sl[:, r + 1].astype(np.float64) - sl[:, r], sp[:, r + 1].astype(np.float64) - sp[:, r])
        return np.maximum(np.maximum(a_, b_), np.maximum(c_[:-1], c_[1:]))

    jumps, jump_max = {}, 0.0
    for g in GF.grids:
        i0, j0, nx, ny = wins[g.index]
        out4 = []
        for side in "SNWE":
            along_x = side in "SN"
            n_cells, c0 = (nx, i0) if along_x else (ny, j0)
            full = (g.nx - 1) if along_x else (g.ny - 1)
            reaches = (side == "S" and j0 == 0) or (side == "N" and j0 + ny == g.ny - 1) or \
                      (side == "W" and i0 == 0) or (side == "E" and i0 + nx == g.nx - 1)
            if n_cells == 0 or nx == 0 or ny == 0 or not reaches:
                out4.append(np.zeros(0, dtype=np.float32))
                continue
            origin, d = (g.west, g.dlon) if along_x else (g.south, g.dlat)
            lo, hi = origin + c0 * d, origin + (c0 + n_cells) * d
            lo_x = lo - g.eps if c0 == 0 else lo             # the widened line runs on past the corners
            hi_x = hi + g.eps if c0 + n_cells == full else hi
            brk = breaks_lon if along_x else breaks_lat
            t = np.unique(np.concatenate([brk[(brk > lo_x) & (brk < hi_x)], [lo_x, hi_x]]))
            mids = 0.5 * (t[1:] + t[:-1])
            sign = -1.0 if side in "SW" else 1.0
            line = {"S": g.south, "N": g.north, "W": g.west, "E": g.east}[side] + sign * g.eps
            at = (lambda u, off: (u, np.full(len(u), line + off))) if along_x else (lambda u, off: (np.full(len(u), line + off), u))
            a_in, a_out = GF.active(*at(mids, -sign * eta)), GF.active(*at(mids, sign * eta))
            J = np.zeros(len(mids))
            J[(a_out < 0) | (a_in < 0)] = np.inf             # no grid beyond: no bound for a path that comes here
            for gi_, go_ in {(int(u), int(v)) for u, v in zip(a_in, a_out) if u >= 0 and v >= 0 and u != v}:
                sel = np.nonzero((a_in == gi_) & (a_out == go_))[0]
                for ends in (t[sel], t[sel + 1]):
                    li, pi_ = GF.grids[gi_].shift(*at(ends, 0.0))
                    lo_, po_ = GF.grids[go_].shift(*at(ends, 0.0))
                    dv = lam * np.hypot(li - lo_, pi_ - po_)
                    J[sel] = np.maximum(J[sel], np.where(np.isfinite(dv), dv, np.inf))
            first = np.clip(np.floor((t[:-1] - lo) / d + 1e-9).astype(int), 0, n_cells - 1)
            last = np.clip(np.ceil((t[1:] - lo) / d - 1e-9).astype(int) - 1, 0, n_cells - 1)
            arr = np.zeros(n_cells)
            np.maximum.at(arr, first, J)
            np.maximum.at(arr, last, J)
            steep = border_steepness(g, side)[c0:c0 + n_cells]
            arr = arr + 2.0 * lam * (g.eps / g.dlon + g.eps / g.dlat) * steep * 1.001
            arr = arr * 1.000001 + 1e-9
            out4.append(np.nextafter(arr.astype(np.float32), np.float32(np.inf)).astype(np.float32))
            fin = arr[np.isfinite(arr)]
            if len(fin):
                jump_max = max(jump_max, float(fin.max()))
        jumps[g.index] = out4

    midlat = np.radians(0.5 * (box[1] + box[3]))
    grid_sha = sha256_file(grid_path)
    grid_headers = []
    for g in GF.grids:
        i0, j0, nx, ny = wins[g.index]
        grid_headers.append(dict(file_index=g.index, name=g.name, parent=g.parent, children=list(g.children), west=g.west, south=g.south,
                                 dlon=g.dlon, dlat=g.dlat, cells_x=g.nx - 1, cells_y=g.ny - 1, window=[i0, j0, nx, ny]))
    out = []
    for k in used:
        op = gridless[k]
        parts, vcount, norate, rates_v, dmx, dcn = [], 0, 0, [], 0.0, []
        vbox = [np.inf, np.inf, -np.inf, -np.inf]
        for g in GF.grids:
            i0, j0, nx, ny = wins[g.index]
            if nx == 0 or ny == 0:
                parts.append(dict(codes=np.zeros((0, 0), np.uint8), valid=np.zeros((0, 0), bool), jumps=jumps[g.index]))
                continue
            plon, plat = probes[g.index]
            with np.errstate(invalid="ignore"):
                valid = flags[g.index] & op_holds(op, plon, plat)
            parts.append(dict(codes=codes[k][g.index], valid=valid, jumps=jumps[g.index]))
            if valid.any():
                rv = T.decode(codes[k][g.index])[valid]
                vcount += int(valid.sum())
                norate += int((~np.isfinite(rv)).sum())
                rates_v.append(rv[np.isfinite(rv)])
                dmx = max(dmx, float(np.nanmax(dmax[k][g.index][valid])))
                dcn.append(dcen[k][g.index][valid])
                vj, vi = np.nonzero(valid)
                vbox = [min(vbox[0], g.west + (i0 + vi.min()) * g.dlon), min(vbox[1], g.south + (j0 + vj.min()) * g.dlat),
                        max(vbox[2], g.west + (i0 + vi.max() + 1) * g.dlon), max(vbox[3], g.south + (j0 + vj.max() + 1) * g.dlat)]
        if vcount == 0:
            continue
        rates_v = np.concatenate(rates_v) if rates_v else np.zeros(0)
        info = dict(validated_cells=vcount, cells_without_rate=norate, largest_position_difference_m=dmx,
                    median_position_difference_m=float(np.nanmedian(np.concatenate(dcn))),
                    largest_rate_ppm=float(rates_v.max()) if len(rates_v) else float("nan"),
                    median_rate_ppm=float(np.median(rates_v)) if len(rates_v) else float("nan"),
                    validated_box=[float(v) for v in vbox], grids_in_file=len(GF.grids),
                    grids_with_validated_cells=int(sum(1 for p_ in parts if p_["valid"].any())),
                    largest_edge_charge_m=jump_max)
        version = f"{key}-{op.code.replace('EPSG:', '').replace('ESRI:', 'E').replace('+', '_')}-{grid_sha[:8]}-2"
        header = dict(
            key=key, variant="full", table_version=version, kind=T.KIND,
            source_crs=spec["source_crs"], target_crs=spec["target_crs"], source_crs_name=src.name, target_crs_name=tgt.name,
            operation=dict(name=op.name, code=op.code, stated_accuracy_m=op.accuracy, scope=op.scope, area=op.area,
                           bbox=list(op.bbox), pipeline=op.pipeline),
            reference=dict(name=ref.name, code=ref.code, stated_accuracy_m=ref.accuracy, scope=ref.scope, area=ref.area,
                           bbox=list(ref.bbox), pipeline=ref.pipeline, grid=dict(name=grid_path.name, sha256=grid_sha)),
            to_geo=to_geo_def, grids=grid_headers, top=list(GF.top),
            quantisation=dict(q_min_ppm=T.Q_MIN_PPM, q_step=T.Q_STEP, no_rate=T.NO_RATE),
            eps_fp_m=T.EPS_FP_M,
            edges=dict(rule="PROJ 9.8.1 grids.cpp: extent widened by (resX + resY) * 1e-5, first grid in file order, edge values in the sliver",
                       charge="largest difference of the two applied shifts on the widened line, at every node and widened bound of the "
                              "file's grids, times the stretch bound; plus twice the change of the shift over the sliver in the border cell",
                       stretch_bound_m_per_rad=lam, stretch_bound=lam_how, stretch_measured_m_per_rad=stretch, border_rate_factor=BORDER_FACTOR,
                       crossings="twice the charge of every side a piece touches; once if it touches one side and clearly goes from inside to outside"),
            margin=dict(form="(rho_corner (1 + delta_B) + a/sigma) / (1 - delta), delta = delta_B + b/sigma, a = c r_D, b = c r_p", c=MARGIN_C,
                        status="estimated constants"),
            segment=dict(pieces_per_cell=T.PIECES_PER_CELL, cell_tol=T.CELL_TOL, cell_m=0.98 * sig_min),
            information=info,
            land_mask=dict(source=Path(ne_zip).name, sha256=sha256_file(ne_zip), select=spec["mask"], raster_deg=MASK_RES,
                           rule="cells with a point onshore in the country where their grid is the one PROJ applies, inside the "
                                "EPSG boxes of the source system and of both operations"),
            built_with=dict(gridbound=__version__, proj=proj_version_str, pyproj=pyproj_version,
                            epsg=get_database_metadata("EPSG.VERSION"), numpy=np.__version__),
            licence=spec.get("licence", ""), attribution=spec.get("attribution", ""), name=spec.get("name", key))
        if wrap is not None:
            header["lon_wrap"] = float(wrap)
        if k in margins:
            mg = margins[k]
            header["margin"] = dict(
                form="(rho_corner (1 + delta_B) + a/sigma) / (1 - delta), delta = delta_B + b/sigma, a and b from bounds on second derivatives",
                status="interval-checked constants", proof="docs/PROOF.md", block_deg=mg.block_deg, blocks=mg.blocks, blocks_failed=mg.failed,
                eps_node_m=mg.eps_node, node_check=mg.node_check)
            # the path must stay in the cells its pieces are given: the bulge of a piece between its ends
            piece = 0.98 * sig_min / T.PIECES_PER_CELL
            bulge = piece * piece / 8.0 * mg.curvature
            room = 0.5 * T.CELL_TOL * min(min(g.dlon, g.dlat) for g in GF.grids) * np.pi / 180.0
            header["margin"]["piece_bulge_rad"] = bulge
            header["margin"]["piece_bulge_allowed_rad"] = room
            if bulge <= room and mg.failed == 0:
                header["kind"] = T.KIND_INTERVAL
                if len(GF.grids) > 1:
                    header["margin"]["at_grid_edges"] = ("the jumps at edges between the grids of the file are measured, not bounded by the argument: "
                                                         "a result whose bound includes one is empirically validated")
            else:
                header["margin"]["no_proof"] = ("a piece of a path can bulge out of the cells it is given" if bulge > room else
                                                "the interval evaluation failed in a block")
        elif k in proof_notes:
            header["margin"]["no_proof"] = proof_notes[k]
        b = Built(header=header, parts=parts, op=op, ref=ref)
        # the block variant: per grid, the largest code per block of about 10 km, or of the size the region's spec gives
        block_km = float(spec.get("block_km", BLOCK_KM))
        bparts, bgrids, any_block = [], [], False
        for g, gh, p_ in zip(GF.grids, grid_headers, parts):
            kx = max(1, int(round(block_km / (g.dlon * 111.3 * np.cos(midlat)))))
            ky = max(1, int(round(block_km / (g.dlat * 110.5))))
            c = p_["codes"]
            ny, nx = c.shape
            if nx == 0 or ny == 0 or kx * ky == 1:
                bparts.append(p_)
                bgrids.append(dict(gh))
                continue
            any_block = True
            by, bx = -(-ny // ky), -(-nx // kx)
            pad = np.zeros((by * ky, bx * kx), dtype=np.uint8)
            pad[:ny, :nx] = c
            bparts.append(dict(codes=pad.reshape(by, ky, bx, kx).max(axis=(1, 3)), valid=p_["valid"], jumps=p_["jumps"]))
            bgrids.append(dict(gh, block=[kx, ky]))
        if any_block:
            b.block = (dict(header, variant="block", table_version=version + "-block", grids=bgrids, block_km=block_km), bparts)
        out.append(b)
        # the table for the opposite direction, where it can be had
        if want_inverse:
            slack = 1.05 * islack[k] + 1e-6
            cell_inv = 0.98 * isig_min
            why = None
            if len(GF.grids) > 1:
                why = ("the file has several grids: where PROJ switches between them the grid operation is not one-to-one, "
                       "and the charge at edges is derived for the forward direction only")
            elif not np.isfinite(slack):
                why = "a cell of the table has no finite rate in the opposite direction, so points cannot be placed safely"
            elif slack > 0.25 * cell_inv:
                why = f"the coarse operation run backwards can miss the cell by {slack:.3g} m, more than a quarter of a cell"
            if why:
                b.notes.append("no table for the opposite direction: " + why)
            else:
                coslat = np.cos(np.radians(min(89.0, max(abs(box[1]), abs(box[3])))))
                slack_deg = [1.05 * slack / (111_000.0 * coslat), 1.05 * slack / 110_500.0]
                iparts, rv_all, idmx, idcn = [], [], 0.0, []
                for g, p_ in zip(GF.grids, parts):
                    if p_["codes"].size == 0:
                        iparts.append(p_)
                        continue
                    ic = icodes[k][g.index]
                    iparts.append(dict(codes=ic, valid=p_["valid"], jumps=p_["jumps"]))
                    v = p_["valid"]
                    if v.any():
                        rv = T.decode(ic)[v]
                        rv_all.append(rv)
                        idmx = max(idmx, float(np.nanmax(idmax[k][g.index][v])))
                        idcn.append(idcen[k][g.index][v])
                rv_all = np.concatenate(rv_all)
                fin = np.isfinite(rv_all)
                iinfo = dict(info, cells_without_rate=int((~fin).sum()), largest_position_difference_m=idmx,
                             median_position_difference_m=float(np.nanmedian(np.concatenate(idcn))),
                             largest_rate_ppm=float(rv_all[fin].max()) if fin.any() else float("nan"),
                             median_rate_ppm=float(np.median(rv_all[fin])) if fin.any() else float("nan"))
                ih = dict(header, table_version=version + "-inv", inverse=True, kind=T.KIND,
                          margin=dict(form="(rho_corner (1 + delta_B) + a/sigma) / (1 - delta), delta = delta_B + b/sigma, a = c r_D, b = c r_p",
                                      c=MARGIN_C, status="estimated constants",
                                      no_proof="the opposite direction runs the coarse operation backwards; the proof covers the forward direction only"),
                          source_crs=spec["target_crs"], target_crs=spec["source_crs"], source_crs_name=tgt.name, target_crs_name=src.name,
                          operation=dict(header["operation"], name="Inverse of " + op.name),
                          reference=dict(header["reference"], name="Inverse of " + ref.name),
                          segment=dict(pieces_per_cell=T.PIECES_PER_CELL, cell_tol=T.CELL_TOL, cell_m=cell_inv),
                          locate_slack_m=slack, slack_deg=slack_deg, eps_fp_m=T.EPS_FP_INVERSE_M, information=iinfo)
                ib = Built(header=ih, parts=iparts, op=Backwards(op), ref=Backwards(ref), inverse=True)
                if any_block:
                    ibparts = []
                    for bg, ip in zip(bgrids, iparts):
                        if not bg.get("block") or ip["codes"].size == 0:
                            ibparts.append(ip)
                            continue
                        kx, ky = bg["block"]
                        c = ip["codes"]
                        ny, nx = c.shape
                        by, bx = -(-ny // ky), -(-nx // kx)
                        pad = np.zeros((by * ky, bx * kx), dtype=np.uint8)
                        pad[:ny, :nx] = c
                        ibparts.append(dict(codes=pad.reshape(by, ky, bx, kx).max(axis=(1, 3)), valid=ip["valid"], jumps=ip["jumps"]))
                    ib.block = (dict(ih, variant="block", table_version=version + "-inv-block", grids=bgrids, block_km=block_km), ibparts)
                # where the validation may find the reference position of a grid point
                ib.to_query = lambda lon, lat, _ref=ref: _ref.apply(*geo_to_source(lon, lat))
                out.append(ib)
        log(f"  {key}: {op.name} [{op.code}] against {ref.name}: {vcount:,} validated cells in {info['grids_with_validated_cells']} of "
            f"{len(GF.grids)} grids, median rate {info['median_rate_ppm']:.3g} ppm, largest {info['largest_rate_ppm']:.4g} ppm, "
            f"largest position difference {dmx:.3g} m, largest edge charge {jump_max:.3g} m; margin {'interval-checked' if header['kind'] == T.KIND_INTERVAL else 'estimated'}"
            + (f" ({margins[k].blocks} blocks)" if k in margins else f" ({proof_notes[k]})" if k in proof_notes else ""))
        log(f"    delta: largest {dstat[k].get('delta_max', 0.0):.3g} in a cell with a rate (limit {DELTA_MAX:g}); cells left without a rate by the "
            f"limit: {dstat[k].get('refused', 0)}"
            + (f"; opposite direction: largest {idstat[k].get('delta_max', 0.0):.3g}, cells left without a rate: {idstat[k].get('refused', 0)}"
               if idstat[k] else ""))
    if not out:
        raise BuildError("no coarse operation has a validated cell")
    return out
