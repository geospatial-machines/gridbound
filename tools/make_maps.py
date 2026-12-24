"""Distortion maps: one picture and one data file per shipped operation.

    python tools/make_maps.py [--tables DIR ...] [--out docs/maps] [--only KEY ...]

For every coarse operation (all its tables on one grid file together), the largest local rate per grid cell,
over the validated area:

    docs/maps/NAME.png    the map: rate in parts per million on a fixed scale of eleven classes, so that all
                          maps can be compared; cells of the table outside the validated area in grey
    docs/maps/NAME.json   the same as data a web page can draw: a raster of at most 512 pixels a side in
                          longitude and latitude, one byte per pixel (the table's own rate code), deflated
                          and base64-encoded, with the box, the size and the decoding rule
    docs/maps/index.json  the list of maps

The rate is the table's: an upper bound on how fast the difference between the coarse operation and the grid
changes with position, in millimetres per kilometre. It is relative to the grid, not to the ground.

Needs pillow (the "build" extra).
"""
import argparse
import base64
import json
import math
import re
import sys
import zlib
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

# one hue, light to dark: the sequential blue ramp, steps 100 to 700 in eleven classes
RAMP = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced", "#2370cd", "#1b64be", "#0f4a96", "#0e3d7e"]
EDGES = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]            # ppm; class i is EDGES[i-1] <= rate < EDGES[i]
LABELS = ["under 1", "1 to 2", "2 to 5", "5 to 10", "10 to 20", "20 to 50", "50 to 100", "100 to 200", "200 to 500", "500 to 1,000", "1,000 and over"]
SURFACE, TEXT, TEXT2, GRID = "#ffffff", "#191919", "#666666", "#e3e3e3"
OUTSIDE, NORATE = "#efefef", "#666666"


def rgb(h):
    return tuple(int(h[i:i + 2], 16) for i in (1, 3, 5))


def raster(tables, box, width, height):
    """Per pixel of a longitude-latitude raster (row 0 = north): the largest rate of the validated cells there
    (nan: none), whether a table holds the place at all, and whether a validated cell there has no rate."""
    w, s, e, n = box
    lon = w + (np.arange(width) + 0.5) * (e - w) / width
    lat = n - (np.arange(height) + 0.5) * (n - s) / height
    rate = np.full((height, width), np.nan)
    inside = np.zeros((height, width), dtype=bool)
    norate = np.zeros((height, width), dtype=bool)
    for t in tables:
        order = sorted(range(len(t.grids)), key=lambda k: _depth(t, k))          # parents first, sub-grids over them
        for k in order:
            g = t.grids[k]
            if g.nx == 0 or g.ny == 0:
                continue
            fx = (lon - (g.west + g.i0 * g.dlon)) / g.dlon
            fy = (lat - (g.south + g.j0 * g.dlat)) / g.dlat
            # cells per pixel: take the largest rate of the cells a pixel covers, not the one under its centre
            kx = max(1, int(math.ceil((e - w) / width / g.dlon)))
            ky = max(1, int(math.ceil((n - s) / height / g.dlat)))
            ix0, iy0 = np.floor(fx - (kx - 1) / 2).astype(int), np.floor(fy - (ky - 1) / 2).astype(int)
            r = np.where(g.valid, np.where(np.isfinite(g.rate), g.rate, np.inf), -1.0)   # -1: not validated; inf: validated, no rate
            best = np.full((height, width), -2.0)
            for dy in range(ky):
                iy = iy0 + dy
                oky = (iy >= 0) & (iy < g.ny)
                for dx in range(kx):
                    ix = ix0 + dx
                    okx = (ix >= 0) & (ix < g.nx)
                    v = np.full((height, width), -2.0)
                    v[np.ix_(oky, okx)] = r[np.ix_(iy[oky], ix[okx])]
                    best = np.maximum(best, v)
            inside |= best > -2.0
            val = best >= 0
            norate |= val & np.isinf(best)
            fin = val & np.isfinite(best)
            rate = np.where(fin, np.fmax(rate, best), rate)
    return rate, inside, norate


def _depth(t, k):
    d = 0
    while t.grids[k].parent >= 0:
        k, d = t.grids[k].parent, d + 1
    return d


def draw(name, title, subtitle, box, rate, inside, norate, out_png):
    from PIL import Image, ImageDraw, ImageFont
    H, W = rate.shape
    cls = np.digitize(np.where(np.isfinite(rate), rate, 0.0), EDGES)
    img = np.empty((H, W, 3), dtype=np.uint8)
    img[:] = rgb(SURFACE)
    img[inside] = rgb(OUTSIDE)
    for c, h in enumerate(RAMP):
        img[np.isfinite(rate) & (cls == c)] = rgb(h)
    img[norate & ~np.isfinite(rate)] = rgb(NORATE)
    left, top, right, bottom = 64, 84, 216, 52
    canvas = Image.new("RGB", (W + left + right, H + top + bottom), SURFACE)
    canvas.paste(Image.fromarray(img), (left, top))
    d = ImageDraw.Draw(canvas)
    f = lambda size: ImageFont.load_default(size=size)
    d.text((left, 16), title, fill=TEXT, font=f(18))
    d.text((left, 44), subtitle, fill=TEXT2, font=f(13))
    w, s, e, n = box
    d.rectangle([left - 1, top - 1, left + W, top + H], outline=GRID)
    for val, n_ticks, horizontal in ((e - w, 5, True), (n - s, 5, False)):
        step = _nice(val / n_ticks)
        lo = w if horizontal else s
        first = math.ceil(lo / step) * step
        v = first
        while v <= (e if horizontal else n) + 1e-9:
            if horizontal:
                x = left + (v - w) / (e - w) * W
                d.line([x, top + H, x, top + H + 4], fill=TEXT2)
                d.text((x, top + H + 8), _deg(v, "E", "W", step), fill=TEXT2, font=f(12), anchor="ma")
            else:
                y = top + (n - v) / (n - s) * H
                d.line([left - 5, y, left - 1, y], fill=TEXT2)
                d.text((left - 8, y), _deg(v, "N", "S", step), fill=TEXT2, font=f(12), anchor="rm")
            v += step
    x0, y0 = left + W + 24, top
    d.text((x0, y0), "Largest rate in the cell", fill=TEXT, font=f(13))
    d.text((x0, y0 + 18), "parts per million (mm per km)", fill=TEXT2, font=f(12))
    y = y0 + 44
    for h, lab in zip(reversed(RAMP), reversed(LABELS)):
        d.rectangle([x0, y, x0 + 18, y + 16], fill=h)
        d.text((x0 + 26, y + 8), lab, fill=TEXT, font=f(12), anchor="lm")
        y += 18                                             # swatches touch: one scale, read top to bottom
    y += 12
    for h, lab in ((NORATE, "no rate: no bound here"), (OUTSIDE, "in the table, not validated")):
        d.rectangle([x0, y, x0 + 18, y + 16], fill=h, outline=GRID)
        d.text((x0 + 26, y + 8), lab, fill=TEXT, font=f(12), anchor="lm")
        y += 24
    d.text((left, top + H + 30), "Relative to the grid as PROJ applies it, not to the ground. Longitude and latitude of the grid.", fill=TEXT2, font=f(12))
    canvas.save(out_png, optimize=True)


def _nice(x):
    k = 10 ** math.floor(math.log10(x))
    for m in (1, 2, 5, 10):
        if x <= m * k:
            return m * k
    return 10 * k


def _deg(v, pos, neg, step):
    v = (v + 180.0) % 360.0 - 180.0 if pos == "E" else v
    digits = 0 if step >= 1 else (1 if step >= 0.1 else 2)
    return f"{abs(v):.{digits}f}°{pos if v >= 0 else neg}"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tables", action="append", default=[])
    ap.add_argument("--out", default=str(ROOT / "docs" / "maps"))
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--size", type=int, default=760, help="longer side of the map in pixels")
    a = ap.parse_args(argv)
    from gridbound import _table as T
    folders = [Path(p) for p in a.tables] or [ROOT / "src" / "gridbound" / "tables"]
    groups = {}
    for folder in folders:
        for f in sorted(folder.glob("*.gbt")):
            h = T.read_header(f)
            if h.get("format") != 2 or h["variant"] != "full" or h.get("inverse") or (a.only and h["key"] not in a.only):
                continue
            groups.setdefault((h["operation"]["code"], h["reference"]["grid"]["name"]), []).append(f)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    index = []
    for (code, grid), files in sorted(groups.items()):
        tables = [T.Table(f) for f in files]
        h0 = tables[0].header
        boxes = np.array([t.header["information"]["validated_box"] for t in tables])
        w, s, e, n = boxes[:, 0].min(), boxes[:, 1].min(), boxes[:, 2].max(), boxes[:, 3].max()
        mx, my = 0.04 * (e - w) + 1e-6, 0.04 * (n - s) + 1e-6
        box = (w - mx, s - my, e + mx, n + my)
        aspect = (box[2] - box[0]) * math.cos(math.radians(0.5 * (s + n))) / (box[3] - box[1])
        W, Hh = (a.size, max(120, int(round(a.size / aspect)))) if aspect >= 1 else (max(160, int(round(a.size * aspect))), a.size)
        rate, inside, norate = raster(tables, box, W, Hh)
        name = re.sub(r"[^A-Za-z0-9]+", "-", f"{code.replace('EPSG:', '').replace('ESRI:', 'E')}-{Path(grid).stem}").strip("-")
        op = h0["operation"]["name"]
        regions = sorted({t.header["key"] for t in tables})
        checked = all(t.header["kind"] == T.KIND_INTERVAL for t in tables)
        cells = int(sum(t.header["information"]["validated_cells"] for t in tables))
        fin = rate[np.isfinite(rate)]
        # the figures of the tables themselves (per cell), not of the pixels drawn
        wts = [t.header["information"]["validated_cells"] for t in tables]
        med = float(np.average([t.header["information"]["median_rate_ppm"] for t in tables], weights=wts))
        big = float(max(t.header["information"]["largest_rate_ppm"] for t in tables))
        title = f"{op}  [{code}]"
        sub = (f"against {h0['reference']['name']} ({grid}); {cells:,} validated cells in {len(tables)} table{'s' if len(tables) > 1 else ''}; "
               f"median {med:.3g} ppm, largest {big:.4g} ppm")
        draw(name, title, sub, box, rate, inside, norate, out / f"{name}.png")
        # the data: at most 512 pixels a side, the table's own codes (rate = q_min * q_step ** code, rounded up)
        k = max(1, int(math.ceil(max(W, Hh) / 512)))
        W2, H2 = int(math.ceil(W / k)), int(math.ceil(Hh / k))
        r2, in2, nr2 = raster(tables, box, W2, H2)
        codes = np.where(np.isfinite(r2), T.quantise(np.where(np.isfinite(r2), r2, 1.0)), 255).astype(np.uint8)
        state = np.where(np.isfinite(r2), 0, np.where(nr2, 2, np.where(in2, 1, 3))).astype(np.uint8)
        data = dict(name=name, operation=op, operation_code=code, reference=h0["reference"]["name"], grid=grid,
                    grid_sha256=h0["reference"]["grid"]["sha256"], regions=regions, margin="interval-checked" if checked else "estimated",
                    tables=[t.header["table_version"] for t in tables], unit="ppm", relative_to="the grid as PROJ applies it, not the ground",
                    box=dict(west=float(box[0]), south=float(box[1]), east=float(box[2]), north=float(box[3])), width=W2, height=H2,
                    rows="north to south", quantisation=dict(q_min_ppm=T.Q_MIN_PPM, q_step=T.Q_STEP, rule="rate_ppm = q_min_ppm * q_step ** code"),
                    encoding="base64 of zlib-deflated bytes, one per pixel, row by row",
                    codes=base64.b64encode(zlib.compress(codes.tobytes(), 9)).decode("ascii"),
                    state=base64.b64encode(zlib.compress(state.tobytes(), 9)).decode("ascii"),
                    state_values={"0": "validated, code holds the rate", "1": "in the table, not validated", "2": "validated, no rate: no bound here",
                                  "3": "outside the table"},
                    classes=dict(edges_ppm=EDGES, colours=RAMP, labels=LABELS),
                    summary=dict(validated_cells=cells, median_rate_ppm=med, largest_rate_ppm=big,
                                 note="median: of the tables' own medians, weighted by their validated cells"))
        (out / f"{name}.json").write_text(json.dumps(data, separators=(",", ":")), encoding="utf-8", newline="\n")
        index.append(dict(name=name, operation=op, operation_code=code, grid=grid, regions=regions, margin=data["margin"], png=f"{name}.png",
                          data=f"{name}.json", median_rate_ppm=data["summary"]["median_rate_ppm"], largest_rate_ppm=data["summary"]["largest_rate_ppm"]))
        print(f"{name}: {W} x {Hh}, {len(tables)} table(s), {cells:,} cells")
    (out / "index.json").write_text(json.dumps(index, indent=1), encoding="utf-8", newline="\n")
    print(f"{len(index)} maps in {out}")


if __name__ == "__main__":
    main()
