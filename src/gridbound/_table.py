"""The table file and the bound computed from it. Needs numpy and pyproj only."""
from __future__ import annotations

import hashlib
import json
import struct
import zlib
from pathlib import Path

import numpy as np

MAGIC = b"GBT1"
NO_RATE = 255                 # table code: the cell has no rate
Q_MIN_PPM = 1.0e-3            # code 0 means "at most 0.001 ppm"
Q_STEP = 1.06                 # each code is 6% above the one before; rates are rounded up
EPS_FP_M = 1.0e-7             # added to every bound: floating-point noise of two positions
EPS_FP_INVERSE_M = 1.0e-6     # the same for the opposite direction, where PROJ applies the grid by iteration
PIECES_PER_CELL = 8           # a segment is cut into pieces of at most 1/8 of the shortest cell side
CELL_TOL = 1.0e-3             # in cell units: a piece this close to a cell edge takes both cells
KIND = "empirically validated"
KIND_INTERVAL = "interval-checked"   # the constants of the margin come from interval arithmetic; not a proof of the number returned (docs/PROOF.md)

# outcome codes of Table.bound and of the bounds built on it
OK, NOT_FINITE, OUTSIDE_TABLE, OUTSIDE_VALIDATED, LEAVES_TABLE, CELL_WITHOUT_RATE, POINTS_COINCIDE, TOO_FEW_VERTICES = range(8)


def quantise(rate_ppm):
    """Rates in ppm to table codes, rounded up. Not finite, or above the ceiling: NO_RATE."""
    r = np.asarray(rate_ppm, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        code = np.ceil(np.log(np.maximum(r, Q_MIN_PPM) / Q_MIN_PPM) / np.log(Q_STEP) - 1e-12)
    code = np.where(np.isfinite(r) & (code < NO_RATE), code, NO_RATE)
    return code.astype(np.uint8)


def decode(code):
    r = Q_MIN_PPM * Q_STEP ** np.asarray(code, dtype=float)
    return np.where(np.asarray(code) == NO_RATE, np.inf, r)


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def check_kind(header: dict, path) -> str:
    """The kind the header of a table states. A value this version does not know is refused by name; it is
    never read as one of the two it knows."""
    kind = header.get("kind")
    if kind not in (KIND_INTERVAL, KIND):
        raise ValueError(f"{path}: kind {kind!r} in the header of the table; this version knows {KIND_INTERVAL!r} and {KIND!r}")
    return kind


def write_table(path, header: dict, parts: list) -> dict:
    """Write one table. `parts` holds, per grid of the table, a dict with `codes` (one byte per cell of the
    grid's window, or per block), `valid` (one flag per cell of the window) and `jumps` (four float32 arrays
    for the south, north, west and east side of the grid, empty where the window does not reach that side).
    Returns the header as written, with the payload hash."""
    blobs = []
    grids = [dict(g) for g in header["grids"]]
    for g, p in zip(grids, parts):
        codes = np.ascontiguousarray(p["codes"], dtype=np.uint8)
        valid = np.ascontiguousarray(p["valid"], dtype=bool)
        g["codes_shape"] = list(codes.shape)
        g["jump_lengths"] = [int(len(j)) for j in p["jumps"]]
        blobs += [codes.tobytes(), np.packbits(valid, axis=None).tobytes()]
        blobs += [np.ascontiguousarray(j, dtype="<f4").tobytes() for j in p["jumps"]]
    payload = b"".join(blobs)
    header = dict(header, grids=grids, format=2)
    header["payload_sha256"] = sha256_bytes(payload)
    hj = json.dumps(header, sort_keys=True, ensure_ascii=False).encode("utf-8")
    Path(path).write_bytes(MAGIC + struct.pack("<I", len(hj)) + hj + zlib.compress(payload, 9))
    return header


def read_header(path) -> dict:
    with open(path, "rb") as f:
        if f.read(4) != MAGIC:
            raise ValueError(f"{path}: not a gridbound table")
        (n,) = struct.unpack("<I", f.read(4))
        return json.loads(f.read(n).decode("utf-8"))


class _Grid:
    """One grid of a table: its place in PROJ's hierarchy, its window of cells, their rates and flags, and
    the jump of the reference field along its four sides."""

    def __init__(self, h, payload, offset):
        self.name = h["name"]
        self.west, self.south, self.dlon, self.dlat = h["west"], h["south"], h["dlon"], h["dlat"]
        self.NX, self.NY = h["cells_x"], h["cells_y"]                  # cells of the whole grid
        self.east, self.north = self.west + self.NX * self.dlon, self.south + self.NY * self.dlat
        self.eps = (self.dlon + self.dlat) * 1.0e-5                    # PROJ widens an extent by this much
        self.parent, self.children = h["parent"], list(h["children"])
        self.i0, self.j0, self.nx, self.ny = h["window"]
        cy, cx = h["codes_shape"]
        codes = np.frombuffer(payload, dtype=np.uint8, count=cy * cx, offset=offset).reshape(cy, cx)
        offset += cy * cx
        nbits = self.nx * self.ny
        nbytes = (nbits + 7) // 8
        bits = np.frombuffer(payload, dtype=np.uint8, count=nbytes, offset=offset)
        offset += nbytes
        self.valid = np.unpackbits(bits, count=nbits).reshape(self.ny, self.nx).astype(bool)
        rate = decode(codes)
        if h.get("block"):
            kx, ky = h["block"]
            rate = np.repeat(np.repeat(rate, ky, axis=0), kx, axis=1)[:self.ny, :self.nx]
        self.rate = rate.reshape(self.ny, self.nx)
        self.jumps = []
        for n in h["jump_lengths"]:                                    # south, north, west, east
            self.jumps.append(np.frombuffer(payload, dtype="<f4", count=n, offset=offset).astype(float))
            offset += 4 * n
        self.end = offset

    def holds(self, lon, lat):
        e = self.eps
        return (lat + e >= self.south) & (lat - e <= self.north) & (lon + e >= self.west) & (lon - e <= self.east)

    def cell_of(self, lon, lat):
        """Window cell indices of points, and whether they fall in the window."""
        i = np.floor((lon - self.west) / self.dlon)
        j = np.floor((lat - self.south) / self.dlat)
        i = np.clip(i, 0, self.NX - 1) - self.i0
        j = np.clip(j, 0, self.NY - 1) - self.j0
        ok = (i >= 0) & (j >= 0) & (i < self.nx) & (j < self.ny)
        return np.where(ok, i, 0).astype(int), np.where(ok, j, 0).astype(int), ok

    def _ranges(self, lx, hx, ly, hy):
        tx, ty = CELL_TOL, CELL_TOL
        i_lo = np.clip(np.floor((lx - self.west) / self.dlon - tx), 0, self.NX - 1) - self.i0
        i_hi = np.clip(np.floor((hx - self.west) / self.dlon + tx), 0, self.NX - 1) - self.i0
        j_lo = np.clip(np.floor((ly - self.south) / self.dlat - ty), 0, self.NY - 1) - self.j0
        j_hi = np.clip(np.floor((hy - self.south) / self.dlat + ty), 0, self.NY - 1) - self.j0
        return i_lo.astype(int), i_hi.astype(int), j_lo.astype(int), j_hi.astype(int)

    def cell_rate(self, lx, hx, ly, hy):
        """Largest rate of the cells of this grid that a small box touches, and whether the box leaves the
        window (or is larger than two cells)."""
        i_lo, i_hi, j_lo, j_hi = self._ranges(lx, hx, ly, hy)
        out = (i_lo < 0) | (j_lo < 0) | (i_hi >= self.nx) | (j_hi >= self.ny) | (i_hi - i_lo > 1) | (j_hi - j_lo > 1)
        if self.nx == 0 or self.ny == 0:
            return np.zeros(len(lx)), np.ones(len(lx), dtype=bool)
        c = lambda a, hi: np.clip(a, 0, hi)
        a, b_, cc, d = c(i_lo, self.nx - 1), c(i_hi, self.nx - 1), c(j_lo, self.ny - 1), c(j_hi, self.ny - 1)
        r = np.maximum(np.maximum(self.rate[cc, a], self.rate[cc, b_]), np.maximum(self.rate[d, a], self.rate[d, b_]))
        return r, out

    def edge_jump(self, lx, hx, ly, hy):
        """For a small box: the sum, over the sides of this grid that it touches, of the largest charge along
        the part of the side it touches; and the number of sides touched. Infinite where no grid lies beyond
        a side, or where the table does not hold that part of the side."""
        i_lo, i_hi, j_lo, j_hi = self._ranges(lx, hx, ly, hy)
        tx, ty = CELL_TOL * self.dlon, CELL_TOL * self.dlat
        jump, nsides = np.zeros(len(lx)), np.zeros(len(lx), dtype=int)
        sides = ((ly <= self.south + ty, self.jumps[0], i_lo, i_hi), (hy >= self.north - ty, self.jumps[1], i_lo, i_hi),
                 (lx <= self.west + tx, self.jumps[2], j_lo, j_hi), (hx >= self.east - tx, self.jumps[3], j_lo, j_hi))
        for touched, arr, lo, hi in sides:
            if not touched.any():
                continue
            nsides += touched
            n = len(arr)
            if n == 0:
                jump = np.where(touched, np.inf, jump)
                continue
            bad = touched & ((lo < 0) | (hi >= n))
            v = np.maximum(arr[np.clip(lo, 0, n - 1)], arr[np.clip(hi, 0, n - 1)])
            jump = np.where(touched, jump + np.where(bad, np.inf, v), jump)
        return jump, nsides


class Table:
    """One operation against one grid file, between one pair of projected systems."""

    def __init__(self, path):
        self.path = Path(path)
        blob = self.path.read_bytes()
        if blob[:4] != MAGIC:
            raise ValueError(f"{path}: not a gridbound table")
        (n,) = struct.unpack("<I", blob[4:8])
        self.header = h = json.loads(blob[8:8 + n].decode("utf-8"))
        if h.get("format") != 2:
            raise ValueError(f"{path}: table format {h.get('format')}, this version reads format 2")
        check_kind(h, path)
        payload = zlib.decompress(blob[8 + n:])
        if sha256_bytes(payload) != h["payload_sha256"]:
            raise ValueError(f"{path}: the payload does not match its hash")
        self.grids, off = [], 0
        for gh in h["grids"]:
            g = _Grid(gh, payload, off)
            off = g.end
            self.grids.append(g)
        self.top = list(h["top"])
        self.single = len(self.grids) == 1
        self.eps = float(h["eps_fp_m"])
        self.cell_m = float(h["segment"]["cell_m"])
        # A table for the opposite direction takes points in the new system. Their cell is found through the
        # coarse operation run backwards, which is off by at most `locate_slack_m`; every lookup is widened by
        # that much (given in degrees as `slack_deg`).
        self.inverse = bool(h.get("inverse"))
        self.slack = tuple(h.get("slack_deg", (0.0, 0.0)))
        self._to_geo = None
        self._coarse = None

    # -- coordinates
    def coarse(self, x, y):
        """The coarse operation itself, from the pipeline in the header: source to target system. It needs
        no grid. The direction and area bounds use where it puts the points."""
        if self._coarse is None:
            from pyproj import Transformer
            self._coarse = Transformer.from_pipeline(self.header["operation"]["pipeline"])
        if self.inverse:                         # the pipeline is that of the forward operation
            from pyproj.enums import TransformDirection
            e, n = self._coarse.transform(x, y, direction=TransformDirection.INVERSE, errcheck=False)
        else:
            e, n = self._coarse.transform(x, y, errcheck=False)
        return np.asarray(e, dtype=float), np.asarray(n, dtype=float)

    def to_geo(self, x, y):
        """Source projected coordinates to the grid's longitude and latitude, by the same PROJ step the
        table was built with. No grid is needed for this."""
        if self._to_geo is None:
            from pyproj import Transformer
            self._to_geo = Transformer.from_pipeline(self.header["to_geo"])
        if self.inverse:                         # first to the old system, by the coarse operation backwards
            x, y = self.coarse(np.asarray(x, dtype=float), np.asarray(y, dtype=float))
        lon, lat = self._to_geo.transform(x, y, errcheck=False)
        lon, lat = np.asarray(lon, dtype=float), np.asarray(lat, dtype=float)
        wrap = self.header.get("lon_wrap")
        if wrap is not None:                     # a grid across the 180th meridian: longitudes from wrap to wrap + 360
            lon = np.where(lon < wrap, lon + 360.0, np.where(lon >= wrap + 360.0, lon - 360.0, lon))
        return lon, lat

    def from_geo(self, lon, lat):
        """Grid longitude and latitude to the system the table takes points in. For a table of the opposite
        direction this goes through the coarse operation and is only approximate; the validation uses the
        grid operation instead."""
        from pyproj.enums import TransformDirection
        if self._to_geo is None:
            from pyproj import Transformer
            self._to_geo = Transformer.from_pipeline(self.header["to_geo"])
        x, y = self._to_geo.transform(lon, lat, direction=TransformDirection.INVERSE, errcheck=False)
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        if self.inverse:
            if self._coarse is None:
                self.coarse(np.zeros(1), np.zeros(1))
            x, y = self._coarse.transform(x, y, errcheck=False)
            x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        return x, y

    def active(self, lon, lat):
        """The grid PROJ applies at each point: the first top-level grid whose extent holds it, then the
        first of its children that holds it, and so on down. -1 where no grid holds the point."""
        out = np.full(lon.shape, -1)
        with np.errstate(invalid="ignore"):
            todo = np.isfinite(lon) & np.isfinite(lat)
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

    def locate(self, lon, lat):
        """Per point: the grid that applies, the window cell in it, and whether that cell is in the table."""
        a = self.active(lon, lat)
        i, j, ok = np.zeros(lon.shape, dtype=int), np.zeros(lon.shape, dtype=int), np.zeros(lon.shape, dtype=bool)
        for g in np.unique(a[a >= 0]):
            m = a == g
            i[m], j[m], ok[m] = self.grids[g].cell_of(lon[m], lat[m])
        return a, i, j, ok

    def point_status(self, x, y):
        """OK where the point lies in a cell of the validated area, else the reason code."""
        lon, lat = self.to_geo(np.asarray(x, dtype=float), np.asarray(y, dtype=float))
        return self._status_of(lon, lat)

    def _status_of(self, lon, lat):
        if self.slack[0] > 0 or self.slack[1] > 0:
            # the true cell lies within the slack of the one found: every cell that close must be validated.
            # The slack is under a quarter of a cell, so the four corners of the slack box reach them all.
            sx, sy = self.slack
            worst = self._status_exact(lon, lat)
            for dx, dy in ((-sx, -sy), (sx, -sy), (-sx, sy), (sx, sy)):
                worst = np.maximum(worst, self._status_exact(lon + dx, lat + dy))
            return worst
        return self._status_exact(lon, lat)

    def _status_exact(self, lon, lat):
        with np.errstate(invalid="ignore"):
            finite = np.isfinite(lon) & np.isfinite(lat)
        a, i, j, ok = self.locate(lon, lat)
        val = np.zeros(lon.shape, dtype=bool)
        for g in np.unique(a[ok]):
            m = ok & (a == g)
            val[m] = self.grids[g].valid[j[m], i[m]]
        return np.where(~finite, NOT_FINITE, np.where(~ok, OUTSIDE_TABLE, np.where(~val, OUTSIDE_VALIDATED, OK)))

    def rate_at(self, lon, lat):
        """The table rate (ppm) of the cell that applies at each point; nan outside the table."""
        a, i, j, ok = self.locate(lon, lat)
        r = np.full(lon.shape, np.nan)
        for g in np.unique(a[ok]):
            m = ok & (a == g)
            r[m] = self.grids[g].rate[j[m], i[m]]
        return r

    # -- the bound
    def bound(self, xa, ya, xb, yb):
        """For straight segments a-b in the source projected system: the bound in metres (nan where there
        is none), the outcome code, the largest rate along the segment in ppm, and the plane length."""
        b, st, rm, ln, self.last_jump = self.bound_parts(xa, ya, xb, yb)
        return b, st, rm, ln

    def bound_parts(self, xa, ya, xb, yb):
        """As `bound`, and also the part of the bound that comes from jumps at grid edges, in metres."""
        xa, ya, xb, yb = (np.atleast_1d(np.asarray(v, dtype=float)) for v in (xa, ya, xb, yb))
        n = len(xa)
        length = np.hypot(xb - xa, yb - ya)
        sa, sb = self.point_status(xa, ya), self.point_status(xb, yb)
        status = np.where(sa != OK, sa, sb)
        status = np.where(~np.isfinite(length), NOT_FINITE, status)
        bound, rmax, jump = np.full(n, np.nan), np.full(n, np.nan), np.full(n, np.nan)
        todo = np.nonzero(status == OK)[0]
        if len(todo) == 0:
            return bound, status, rmax, length, jump
        piece = self.cell_m / PIECES_PER_CELL
        npieces = np.maximum(1, np.ceil(length[todo] / piece)).astype(np.int64)
        bucket = (2 ** np.ceil(np.log2(npieces))).astype(np.int64)            # few distinct piece counts
        for k in np.unique(bucket):
            sel = todo[bucket == k]
            chunk = max(1, int(1_500_000 // (k + 1)))
            for lo in range(0, len(sel), chunk):
                s = sel[lo:lo + chunk]
                bound[s], status[s], rmax[s], jump[s] = self._sum(xa[s], ya[s], xb[s], yb[s], length[s], int(k))
        return bound, status, rmax, length, jump

    def _sum(self, xa, ya, xb, yb, length, k):
        t = np.linspace(0.0, 1.0, k + 1)
        px = xa[:, None] + (xb - xa)[:, None] * t[None, :]
        py = ya[:, None] + (yb - ya)[:, None] * t[None, :]
        lon, lat = self.to_geo(px.ravel(), py.ravel())
        lon, lat = lon.reshape(px.shape), lat.reshape(px.shape)
        la, lb, pa, pb = lon[:, :-1].ravel(), lon[:, 1:].ravel(), lat[:, :-1].ravel(), lat[:, 1:].ravel()
        with np.errstate(invalid="ignore"):
            lx, hx, ly, hy = np.minimum(la, lb), np.maximum(la, lb), np.minimum(pa, pb), np.maximum(pa, pb)
            if self.slack[0] > 0 or self.slack[1] > 0:
                lx, hx, ly, hy = lx - self.slack[0], hx + self.slack[0], ly - self.slack[1], hy + self.slack[1]
            finite = np.isfinite(lx) & np.isfinite(hx) & np.isfinite(ly) & np.isfinite(hy)
        P = len(lx)
        self._rate, self._jump = np.zeros(P), np.zeros(P)
        self._leave, self._seen = ~finite, np.zeros(P, dtype=bool)
        self._box, self._ends, self._k = (lx, hx, ly, hy), (la, lb, pa, pb), k
        with np.errstate(invalid="ignore"):                  # the box of each whole segment, to skip far grids quickly
            self._pbox = (lx.reshape(-1, k).min(axis=1), hx.reshape(-1, k).max(axis=1),
                          ly.reshape(-1, k).min(axis=1), hy.reshape(-1, k).max(axis=1))
        idx = np.nonzero(finite)[0]
        for g in self.top:
            if len(idx) == 0:
                break
            cont = self._proc(g, idx)
            if len(cont):
                idx = np.delete(idx, cont)      # a piece wholly inside a top-level grid never reaches a later one
        rate, jump = self._rate.reshape(-1, k), self._jump.reshape(-1, k)
        leave = (self._leave | ~self._seen).reshape(-1, k).any(axis=1) | ~np.isfinite(jump).all(axis=1)
        norate = ~leave & ~np.isfinite(rate).all(axis=1)
        r_ok = np.where(np.isfinite(rate), rate, 0.0)
        j_ok = np.where(np.isfinite(jump), jump, 0.0).sum(axis=1)
        total = r_ok.sum(axis=1) * 1e-6 * (length / k) + j_ok + self.eps
        status = np.where(leave, LEAVES_TABLE, np.where(norate, CELL_WITHOUT_RATE, OK))
        good = status == OK
        del self._rate, self._jump, self._leave, self._seen, self._box, self._ends, self._pbox
        return np.where(good, total, np.nan), status, np.where(good, r_ok.max(axis=1), np.nan), np.where(good, j_ok, np.nan)

    def _proc(self, g, idx):
        """Give the pieces `idx` (sorted) the rates and jumps of grid g and of the grids below it that can
        apply to them. Returns the positions in `idx` of the pieces that lie wholly inside g's extent.

        A grid can apply somewhere on a piece only if its extent meets the piece and no grid that PROJ would
        take first holds the whole piece. So: the children of g are asked in PROJ's order; a piece wholly
        inside a child is settled there and neither g nor a later child can apply to it; g's own cells count
        for every piece that is left. A piece that touches a side of g (comes within CELL_TOL of a cell of it,
        ten times the sliver by which PROJ widens a grid) takes the charge of the part of the side it touches."""
        G = self.grids[g]
        tx, ty = CELL_TOL * G.dlon, CELL_TOL * G.dlat
        none = np.zeros(0, dtype=int)
        # the segments whose box meets g, then their pieces among idx
        plx, phx, ply, phy = self._pbox
        with np.errstate(invalid="ignore"):
            seg = np.nonzero((phx >= G.west - tx) & (plx <= G.east + tx) & (phy >= G.south - ty) & (ply <= G.north + ty))[0]
        if len(seg) == 0:
            return none
        k = self._k
        lo, hi = np.searchsorted(idx, seg * k), np.searchsorted(idx, (seg + 1) * k)
        cnt = hi - lo
        tot = int(cnt.sum())
        if tot == 0:
            return none
        pos = np.repeat(lo - np.concatenate(([0], np.cumsum(cnt)[:-1])), cnt) + np.arange(tot)     # positions in idx
        cand = idx[pos]
        lx, hx, ly, hy = (a[cand] for a in self._box)
        inter = (hx >= G.west - tx) & (lx <= G.east + tx) & (hy >= G.south - ty) & (ly <= G.north + ty)
        if not inter.any():
            return none
        pos, sub = pos[inter], cand[inter]
        lx, hx, ly, hy = lx[inter], hx[inter], ly[inter], hy[inter]
        cont = (lx >= G.west + tx) & (hx <= G.east - tx) & (ly >= G.south + ty) & (hy <= G.north - ty)
        self._seen[sub] = True
        alive = np.ones(len(sub), dtype=bool)
        cur, cur_pos = sub, np.arange(len(sub))               # the pieces no child has settled yet
        for c in G.children:
            if len(cur) == 0:
                break
            done = self._proc(c, cur)
            if len(done):
                alive[cur_pos[done]] = False
                cur, cur_pos = np.delete(cur, done), np.delete(cur_pos, done)
        if alive.any():
            r, leaves = G.cell_rate(lx[alive], hx[alive], ly[alive], hy[alive])
            o = sub[alive]
            self._rate[o] = np.maximum(self._rate[o], r)
            self._leave[o] |= leaves
        touch = ~cont
        if touch.any():
            t_ = sub[touch]
            j, nsides = G.edge_jump(lx[touch], hx[touch], ly[touch], hy[touch])
            la, lb, pa, pb = (a[t_] for a in self._ends)
            ins = lambda lo_, la_: (lo_ > G.west + tx) & (lo_ < G.east - tx) & (la_ > G.south + ty) & (la_ < G.north - ty)
            outs = lambda lo_, la_: (lo_ < G.west - tx) | (lo_ > G.east + tx) | (la_ < G.south - ty) | (la_ > G.north + ty)
            once = (ins(la, pa) & outs(lb, pb)) | (ins(lb, pb) & outs(la, pa))
            # PROJ switches grids where the piece crosses the widened line of a side. A piece is short and a
            # side is a curve that bends one way, so the piece crosses one side at most twice: twice the charge
            # of every side touched. If it touches one side only and clearly goes from inside to outside, it
            # crosses once.
            self._jump[t_] += np.where(j > 0, np.where(once & (nsides == 1), 1.0, 2.0) * j, 0.0)
        return pos[cont]

    # -- built on the bound of a segment
    def direction_bound(self, xa, ya, xb, yb):
        """A bound in radians on the difference between the direction from a to b by the coarse operation
        and by the grid operation, both in the target system.

        The coarse operation puts the two points at c_a and c_b; the grid operation at c - d. The segment
        bound B bounds |d_b - d_a|. The grid's vector therefore lies within B of the coarse vector, and the
        angle between them is at most asin(B / |c_b - c_a|); if B is not smaller than that length, pi."""
        return self.direction_from(self.bound(xa, ya, xb, yb), xa, ya, xb, yb)

    def direction_from(self, segment_bound, xa, ya, xb, yb):
        """The direction bound from the segment bound of the same pairs (as returned by `bound`)."""
        bound, status, rmax, length = segment_bound
        xa, ya, xb, yb = (np.atleast_1d(np.asarray(v, dtype=float)) for v in (xa, ya, xb, yb))
        ca, cb = self.coarse(xa, ya), self.coarse(xb, yb)
        clen = np.hypot(cb[0] - ca[0], cb[1] - ca[1])
        with np.errstate(invalid="ignore", divide="ignore"):
            ang = np.where(bound < clen, np.arcsin(np.minimum(1.0, bound / clen)), np.pi)
        status = np.where((status == OK) & ~(np.isfinite(clen)), NOT_FINITE, status)
        status = np.where((status == OK) & ((clen == 0) | (length == 0)), POINTS_COINCIDE, status)
        return np.where(status == OK, ang, np.nan), status, rmax, length

    def area_bounds(self, polygons):
        """For each polygon (an (n, 2) array of vertices in the source system, in order, not closed): a
        bound in square metres on the difference between its area by the coarse operation and by the grid
        operation, both from the transformed vertices in the target system; the outcome code; the largest
        rate met; and the plane area in the source system.

        With e_i the move of vertex i relative to an anchor vertex (coarse minus grid), and c_i the vertex
        as the coarse operation gives it, the two areas differ by exactly
            1/2 sum e_i x (c_(i+1) - c_(i-1))  -  1/2 sum e_i x e_(i+1),
        so by at most 1/2 sum b_i |c_(i+1) - c_(i-1)| + 1/2 sum b_i b_(i+1), where b_i is the segment bound
        from the anchor to vertex i (zero for the anchor). The anchor is the vertex nearest the centroid of
        the vertices."""
        m = len(polygons)
        bound, status, rmax, area = np.full(m, np.nan), np.full(m, OK), np.full(m, np.nan), np.full(m, np.nan)
        owner, xa, ya, xb, yb, slot = [], [], [], [], [], []
        anchors = []
        for k, poly in enumerate(polygons):
            v = np.asarray(poly, dtype=float)
            if v.ndim != 2 or v.shape[1] != 2 or len(v) < 3:
                status[k] = TOO_FEW_VERTICES
                anchors.append(-1)
                continue
            if not np.isfinite(v).all():
                status[k] = NOT_FINITE
                anchors.append(-1)
                continue
            w = v - v[0]
            area[k] = 0.5 * abs(np.sum(w[:, 0] * np.roll(w[:, 1], -1) - np.roll(w[:, 0], -1) * w[:, 1]))
            a = int(np.argmin(np.hypot(*(v - v.mean(axis=0)).T)))
            anchors.append(a)
            n = len(v)
            owner += [k] * n
            slot += list(range(n))
            xa += [v[a, 0]] * n
            ya += [v[a, 1]] * n
            xb += list(v[:, 0])
            yb += list(v[:, 1])
        self.last_jump = np.full(m, np.nan)
        if not owner:
            return bound, status, rmax, area
        owner, slot = np.array(owner), np.array(slot)
        xa, ya, xb, yb = (np.array(q, dtype=float) for q in (xa, ya, xb, yb))
        b, st, rm, _, jp = self.bound_parts(xa, ya, xb, yb)
        pj = np.full(m, np.nan)
        cx, cy = self.coarse(xb, yb)
        for k in np.unique(owner):
            sel = owner == k
            sk = st[sel]
            if (sk != OK).any():
                bad = sk[sk != OK]
                # the most telling reason: a vertex outside before a segment problem
                order = [NOT_FINITE, OUTSIDE_TABLE, OUTSIDE_VALIDATED, LEAVES_TABLE, CELL_WITHOUT_RATE]
                status[k] = next(o for o in order if (bad == o).any())
                continue
            bk = b[sel].copy()
            bk[anchors[k]] = 0.0                      # the anchor does not move relative to itself
            x, y = cx[sel], cy[sel]
            if not (np.isfinite(x).all() and np.isfinite(y).all()):
                status[k] = NOT_FINITE
                continue
            chord = np.hypot(np.roll(x, -1) - np.roll(x, 1), np.roll(y, -1) - np.roll(y, 1))
            bound[k] = 0.5 * np.sum(bk * chord) + 0.5 * np.sum(bk * np.roll(bk, -1))
            rmax[k] = np.nanmax(rm[sel])
            pj[k] = float(np.sum(jp[sel]))            # metres of the segment bounds that come from jumps at grid edges
        self.last_jump = pj
        return bound, status, rmax, area
