"""A grid file as PROJ reads it: its grids, their hierarchy, which grid applies at a point, and the
bilinear shift. Mirrors PROJ 9.8.1 (src/grids.cpp: GTiffHGridShiftSet::open, insertIntoHierarchy,
HorizontalShiftGridSet::gridAt, HorizontalShiftGrid::gridAt, pj_hgrid_interpolate).

PROJ's rules, as read from its source:
- Each grid of the file (one TIFF directory) has a `grid_name` and perhaps a `parent_grid_name`. A grid whose
  parent is known and whose extent lies inside the parent's becomes a child of it. A grid with a name and no
  parent is a top-level grid. A grid without names becomes a child of the first top-level grid that contains
  its extent, and of the first of that grid's children that contains it, and so on.
- At a point, PROJ takes the first top-level grid, in file order, whose extent holds the point, then the first
  of its children that holds the point, and so on down. Extents are widened by (resX + resY) * 1e-5.
- The shift is the bilinear interpolation of the four nodes around the point, from single-precision values
  in radians.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

REL_TOL = 1.0e-5
DEG_TO_RAD = .017453292519943296     # PROJ's constant: extents are compared in radians, rounded as PROJ rounds them
ARCSEC = (np.pi / 180.0) / 3600.0
UNITS = {"arc-second": ARCSEC, "radian": 1.0, "degree": np.pi / 180.0}


@dataclass
class SubGrid:
    index: int                       # position in the file
    name: str
    parent_name: str
    west: float                      # degrees
    south: float
    dlon: float
    dlat: float
    nx: int                          # nodes
    ny: int
    lat_shift: np.ndarray = field(repr=False)     # (ny, nx) float32 radians, row 0 = south
    lon_shift: np.ndarray = field(repr=False)     # float32 radians, positive east
    interpolation: str = "bilinear"
    children: list = field(default_factory=list, repr=False)
    parent: int = -1
    north_tie: float = 0.0           # the north edge as the file gives it, degrees

    @property
    def east(self):
        return self.west + (self.nx - 1) * self.dlon

    @property
    def north(self):
        return self.south + (self.ny - 1) * self.dlat

    @property
    def eps(self):                   # degrees
        return (self.dlon + self.dlat) * REL_TOL

    def holds(self, lon, lat, tol=None):
        e = self.eps if tol is None else tol
        return (lat + e >= self.south) & (lat - e <= self.north) & (lon + e >= self.west) & (lon - e <= self.east)

    def _extent_rad(self):
        """west, south, east, north in radians, by PROJ's own expressions (grids.cpp, GTiffGrid setup)."""
        return (self.west * DEG_TO_RAD, (self.north_tie - self.dlat * (self.ny - 1)) * DEG_TO_RAD,
                (self.west + self.dlon * (self.nx - 1)) * DEG_TO_RAD, self.north_tie * DEG_TO_RAD)

    def contains_extent(self, o: "SubGrid"):
        """PROJ's ExtentAndRes::contains: exact comparisons, in radians. Two grids that share an edge can differ
        in the last digit in degrees and be equal in radians, so the comparison must be done as PROJ does it."""
        w, s_, e, n = self._extent_rad()
        ow, os_, oe, on = o._extent_rad()
        return ow >= w and oe <= e and os_ >= s_ and on <= n

    def shift(self, lon, lat):
        """The bilinear shift of this grid at points in degrees, as PROJ computes it: (dlon, dlat) in radians.
        nan outside the grid."""
        tx = (np.asarray(lon, dtype=float) - self.west) / self.dlon
        ty = (np.asarray(lat, dtype=float) - self.south) / self.dlat
        with np.errstate(invalid="ignore"):
            ix, iy = np.floor(tx), np.floor(ty)
            fx, fy = tx - ix, ty - iy
            ok = np.isfinite(tx) & np.isfinite(ty)
            # PROJ's tolerance of 1e-4 of a cell at the four edges
            lo = (ix == -1) & (fx > 1 - 10 * REL_TOL)
            ix, fx = np.where(lo, 0, ix), np.where(lo, 0.0, fx)
            hi = (ix + 1 == self.nx) & (fx < 10 * REL_TOL)
            ix, fx = np.where(hi, ix - 1, ix), np.where(hi, 1.0, fx)
            lo = (iy == -1) & (fy > 1 - 10 * REL_TOL)
            iy, fy = np.where(lo, 0, iy), np.where(lo, 0.0, fy)
            hi = (iy + 1 == self.ny) & (fy < 10 * REL_TOL)
            iy, fy = np.where(hi, iy - 1, iy), np.where(hi, 1.0, fy)
            ok &= (ix >= 0) & (iy >= 0) & (ix + 1 < self.nx) & (iy + 1 < self.ny)
        i = np.where(ok, ix, 0).astype(int)
        j = np.where(ok, iy, 0).astype(int)
        m10 = fx
        m11 = m10 * fy
        m01 = (1.0 - fx) * fy
        m00 = (1.0 - fx) * (1.0 - fy)
        m10 = m10 * (1.0 - fy)

        def interp(a):
            a = a.astype(np.float64)
            return m00 * a[j, i] + m10 * a[j, i + 1] + m01 * a[j + 1, i] + m11 * a[j + 1, i + 1]

        dlon, dlat = interp(self.lon_shift), interp(self.lat_shift)
        return np.where(ok, dlon, np.nan), np.where(ok, dlat, np.nan)


class GridFile:
    """All grids of one GeoTIFF file, in PROJ's hierarchy."""

    def __init__(self, path):
        import tifffile
        self.path = str(path)
        self.grids: list[SubGrid] = []
        idx_lat, idx_lon, conv, east = 0, 1, ARCSEC, True
        with tifffile.TiffFile(path) as tf:
            for k, page in enumerate(tf.pages):
                md = page.tags["GDAL_METADATA"].value if "GDAL_METADATA" in page.tags else ""
                items = re.findall(r'<Item name="([^"]+)"(?: sample="(\d+)")?[^>]*>([^<]*)</Item>', md)
                plain = {n: v for n, smp, v in items if smp == ""}
                per = {(n, int(smp)): v for n, smp, v in items if smp != ""}
                arr = page.asarray()
                if arr.ndim != 3:
                    raise ValueError(f"{path}: grid {k} has not at least two bands")
                if arr.shape[0] > arr.shape[2]:                       # bands last
                    arr = np.moveaxis(arr, 2, 0)
                for b in range(arr.shape[0]):
                    if per.get(("DESCRIPTION", b)) == "latitude_offset":
                        idx_lat = b
                    elif per.get(("DESCRIPTION", b)) == "longitude_offset":
                        idx_lon = b
                pv = per.get(("positive_value", idx_lon))
                if pv:
                    east = pv == "east"
                unit = per.get(("UNITTYPE", idx_lat))
                if unit:
                    conv = UNITS[unit]
                geokeys = page.tags["GeoKeyDirectoryTag"].value if "GeoKeyDirectoryTag" in page.tags else ()
                raster_type = next((geokeys[q + 3] for q in range(4, len(geokeys), 4) if geokeys[q] == 1025), 1)
                sx, sy = page.tags["ModelPixelScaleTag"].value[:2]
                tie = page.tags["ModelTiepointTag"].value
                ny, nx = arr.shape[1], arr.shape[2]
                west, north = float(tie[3]) - float(tie[0]) * float(sx), float(tie[4]) + float(tie[1]) * float(sy)
                if raster_type != 2:                                  # pixel is area: the node is the pixel centre
                    west, north = west + 0.5 * sx, north - 0.5 * sy
                # PROJ: the value in double times the factor, then to single precision
                lat = (arr[idx_lat].astype(np.float64) * conv).astype(np.float32)[::-1].copy()
                lon = (arr[idx_lon].astype(np.float64) * conv).astype(np.float32)[::-1].copy()
                if not east:
                    lon = -lon
                self.grids.append(SubGrid(index=k, name=plain.get("grid_name", ""), parent_name=plain.get("parent_grid_name", ""),
                                          west=west, south=north - (ny - 1) * float(sy), dlon=float(sx), dlat=float(sy), nx=nx, ny=ny,
                                          lat_shift=lat, lon_shift=lon, interpolation=plain.get("interpolation_method", "bilinear"),
                                          north_tie=float(north)))
        # the hierarchy (insertIntoHierarchy)
        self.top: list[int] = []
        by_name: dict[str, int] = {}

        def insert_under(parent, g):
            for c in self.grids[parent].children:
                if self.grids[c].contains_extent(self.grids[g]):
                    return insert_under(c, g)
            self.grids[parent].children.append(g)
            self.grids[g].parent = parent

        for g in self.grids:
            if g.name:
                by_name[g.name] = g.index
            placed = False
            if g.parent_name:
                p = by_name.get(g.parent_name)
                if p is not None and self.grids[p].contains_extent(g):
                    self.grids[p].children.append(g.index)
                    g.parent = p
                    placed = True
            elif g.name:
                self.top.append(g.index)
                placed = True
            if not placed:
                for t in self.top:
                    if self.grids[t].contains_extent(g):
                        insert_under(t, g.index)
                        placed = True
                        break
            if not placed:
                self.top.append(g.index)

    def active(self, lon, lat):
        """Index of the grid PROJ applies at each point (degrees); -1 where none holds the point."""
        lon, lat = np.asarray(lon, dtype=float), np.asarray(lat, dtype=float)
        out = np.full(lon.shape, -1)
        todo = np.ones(lon.shape, dtype=bool)
        for t in self.top:
            m = todo & self.grids[t].holds(lon, lat)
            if m.any():
                out[m] = self._descend(t, lon, lat, m)[m]
                todo &= ~m
        return out

    def _descend(self, g, lon, lat, mask):
        out = np.full(lon.shape, g)
        todo = mask.copy()
        for c in self.grids[g].children:
            m = todo & self.grids[c].holds(lon, lat)
            if m.any():
                out[m] = self._descend(c, lon, lat, m)[m]
                todo &= ~m
        return out

    def shift(self, lon, lat):
        """The shift PROJ applies at each point: (dlon, dlat) in radians, and the index of the grid used."""
        lon, lat = np.asarray(lon, dtype=float), np.asarray(lat, dtype=float)
        a = self.active(lon, lat)
        dlon, dlat = np.full(lon.shape, np.nan), np.full(lon.shape, np.nan)
        for g in np.unique(a[a >= 0]):
            m = a == g
            dlon[m], dlat[m] = self.grids[g].shift(lon[m], lat[m])
        return dlon, dlat, a

    def depth(self, g):
        d = 0
        while self.grids[g].parent >= 0:
            g, d = self.grids[g].parent, d + 1
        return d
