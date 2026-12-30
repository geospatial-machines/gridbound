"""check: which operation pyproj uses, whether a grid is missing or not used, what to do, and how many metres it makes.

The outcomes for the table ROWS were written down before the code, from a separate look at pyproj; the cases after it
from the registered operations in PROJ's database, before check was run on them. Where a first expectation did not hold,
the test says what holds and why. Every test chooses the grid files PROJ can see; most see none and run everywhere."""
import ast
import dataclasses
import hashlib
import json
import math
import os
import re
import sqlite3
import subprocess
import sys
import threading
import warnings
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

import numpy as np
import pyproj
import pytest
from pyproj import CRS, Geod, Transformer
from pyproj.crs import CoordinateOperation
from pyproj.transformer import AreaOfInterest, TransformerGroup  # noqa: F401 (AreaOfInterest is in the ways that are run here)

from gridbound import GridRead, RelativeTo, _check, check
from gridbound.cli import main

from conftest import GRID_DIR, have_grid, proj_path

ROOT = Path(__file__).resolve().parent.parent
# Before PROJ 9.8 a small area of interest does not make PROJ look for a system in between where an operation between the
# two systems exists elsewhere. Seen on 9.5.1 and 9.8.1, the only two that pip installs with the versions tested.
BEFORE_9_8 = tuple(int(v) for v in pyproj.proj_version_str.split(".")[:2]) < (9, 8)

BE, NL, UK = "be_ign_bd72lb72_etrs89lb08.tif", "nl_nsgi_rdtrans2018.tif", "uk_os_OSTN15_NTv2_OSGBtoETRS.tif"
A66, CONUS, CANADA = "au_icsm_A66_National_13_09_01.tif", "us_noaa_conus.tif", "ca_nrc_ntv2_0.tif"
BW, GERMANY = "de_lgl_bw_BWTA2017.tif", "de_adv_BETA2007.tif"
FR, CH, AT, PT = "fr_ign_ntf_r93.tif", "ch_swisstopo_CHENyx06_ETRS.tif", "at_bev_AT_GIS_GRID_2021_09_28.tif", "pt_dgt_D73_ETRS89_geo.tif"
G2020 = "au_icsm_GDA94_GDA2020_conformal_and_distortion.tif"

# longitude, latitude; the pair; status without a grid file; status with the files named after it
ROWS = {
    1: (4.4, 50.9, 31370, 3812, "grid_missing", "grid_used", [BE]),
    2: (4.4, 50.9, 31370, 4258, "grid_missing", "grid_used", [BE]),
    3: (4.4, 50.9, 31370, 4326, "grid_to_related_system", "grid_to_related_system", [BE]),
    4: (4.4, 50.9, 31370, 3857, "grid_to_related_system", "grid_to_related_system", [BE]),
    5: (5.1, 52.1, 28992, 25831, "grid_missing", "grid_used", [NL]),
    6: (5.1, 52.1, 28992, 4326, "grid_to_related_system", "grid_to_related_system", [NL]),
    7: (2.3, 48.8, 27572, 2154, "grid_missing", "grid_used", ["fr_ign_ntf_r93.tif"]),
    8: (2.3, 48.8, 27572, 4326, "grid_to_related_system", "grid_to_related_system", ["fr_ign_ntf_r93.tif"]),
    9: (7.4, 46.9, 21781, 2056, "grid_missing", "grid_used", ["ch_swisstopo_CHENyx06a.tif"]),
    10: (7.4, 46.9, 21781, 4326, "grid_alternative", "grid_alternative", ["ch_swisstopo_CHENyx06_ETRS.tif"]),
    11: (14.0, 47.8, 31287, 4326, "grid_to_related_system", "grid_to_related_system", ["at_bev_AT_GIS_GRID_2021_09_28.tif"]),
    12: (-8.0, 39.7, 27493, 4326, "grid_to_related_system", "grid_to_related_system", ["pt_dgt_D73_ETRS89_geo.tif"]),
    13: (-0.1, 51.5, 27700, 4326, "grid_missing", "grid_used", [UK]),
    14: (9.1, 48.7, 31467, 25832, "grid_missing", "grid_used", [BW]),
    15: (8.7, 50.6, 31467, 25832, "grid_missing", "grid_missing", [GERMANY]),                  # Hesse's own grid is not there
    16: (-74.5, 40.2, 26718, 26918, "grid_missing", "grid_used", [CONUS]),
    17: (144.96, -37.81, 20255, 7855, "grid_missing", "better_installed", [A66]),
    18: (151.2, -33.87, 20256, 7856, "grid_missing", "grid_used", [A66]),
    19: (144.96, -37.81, 28355, 7855, "grid_alternative", "grid_alternative", ["au_icsm_GDA94_GDA2020_conformal_and_distortion.tif"]),
    20: (4.4, 50.9, 3812, 25831, "no_datum_change", "no_datum_change", []),
    21: (12.0, 42.0, 31370, 3812, "no_grid_known", "no_grid_known", [BE]),
    22: (4.4, 50.9, 4258, 4326, "no_grid_known", "no_grid_known", []),
}
BALLPARK, OUTSIDE = {17}, {21}
if BEFORE_9_8:
    for _k in (17, 18):
        ROWS[_k] = ROWS[_k][:4] + ("no_grid_known", "no_grid_known", [A66])
    BALLPARK = {17, 18}
ADVICE = {"no_datum_change": "none", "better_installed": "name_the_operation", "grid_missing": "install_grid", "grid_used": "none",
          "grid_alternative": "choose_by_scope", "grid_to_related_system": "use_related_system", "no_grid_known": "none"}


def at(code, lon, lat):
    """A place in degrees from Greenwich as coordinates of a system, on its own datum."""
    geo = {27572: 4275}.get(code) or CRS(code).geodetic_crs          # 27572 counts from Paris, in grads
    return Transformer.from_crs(geo, code, always_xy=True).transform(lon, lat)


def one(source, target, lon, lat):
    r = check(source, target, at(source, lon, lat))
    assert len(r.groups) == 1 and r.groups[0].points == (0,) and r.status == r.groups[0].status and r.points_asked == 1
    return r.groups[0]


def run_way(group, x, y, **date):
    """The way a group suggests, run as it is written, with `tt` if a date is given: where it leads, and the operations it used."""
    ops = []
    for code in group.way:
        t = eval(code, {"Transformer": Transformer, "AreaOfInterest": AreaOfInterest})
        x, y = t.transform(x, y, **date)[:2]
        try:
            ops.append(t.get_last_used_operation())
        except pyproj.exceptions.ProjError:                   # a step that does nothing to the coordinates: pyproj does not call PROJ
            ops.append(t)
    return (x, y), ops


def steps(op):
    """The transformation steps of an operation: name and code, straight from pyproj."""
    out = []
    for s in op.operations:
        if s.type_name != "Conversion":
            i = s.to_json_dict().get("id") or {}
            out.append((s.name, i.get("code"), s.has_ballpark_transformation))
    return out


# ----------------------------------------------------------------------------------------------------- the 22 rows
@pytest.mark.parametrize("k", ROWS)
def test_row_without_grid_files(k, only_grids):
    only_grids()
    lon, lat, a, b, status, _, files = ROWS[k]
    g = one(a, b, lon, lat)
    assert (g.status, g.ballpark, g.outside_area) == (status, k in BALLPARK, k in OUTSIDE)
    assert g.advice == ("avoid_ballpark" if g.ballpark else "check_points" if g.outside_area else ADVICE[status])
    assert g.message and not g.operation.uses_grid
    alt = g.alternative
    assert (alt is None) == (status in ("no_datum_change", "no_grid_known"))
    if alt is not None:                                       # nothing is installed: the file, that it is missing, and its address
        assert alt.uses_grid and all(not f.installed and not f.read_by_proj and f.url == "https://cdn.proj.org/" + f.name for f in alt.grids)
        assert all(f"`pyproj sync --file {f.name}`" in g.message for f in alt.grids)
        assert (alt.target_crs, alt.source_crs) == (("EPSG:4258", None) if status == "grid_to_related_system" else (None, None))


@pytest.mark.parametrize("k", ROWS)
def test_row_with_grid_files(k, only_grids):
    lon, lat, a, b, _, status, files = ROWS[k]
    only_grids(*files)
    g = one(a, b, lon, lat)
    assert (g.status, g.ballpark, g.outside_area) == (status, k in BALLPARK, k in OUTSIDE)
    assert g.advice == ("avoid_ballpark" if g.ballpark else "check_points" if g.outside_area else ADVICE[status])
    if status == "grid_used":
        assert g.operation.uses_grid and [f.name for f in g.operation.grids] == files and all(f.installed for f in g.operation.grids)
    if status in ("grid_to_related_system", "grid_alternative", "better_installed"):
        assert [f.name for f in g.alternative.grids] == files and all(f.installed for f in g.alternative.grids) and "pyproj sync" not in g.message
    if k == 15:                                               # the operation in use uses a grid itself, and a better one is missing
        assert [f.name for f in g.operation.grids] == [GERMANY] and [f.name for f in g.alternative.grids] == ["de_hvbg_hessen_HeTA2010.tif"]


def test_the_stated_accuracy_is_epsgs(only_grids):
    """As it stands in the dataset PROJ has: 0 m for the Dutch grid in the newer ones, 0.001 m in older ones. A chain that EPSG
    registers has a figure of its own, 1.5 m, and not the sum of its steps, 0.15 m and 2 m."""
    only_grids()
    assert one(28992, 25831, 5.1, 52.1).alternative.accuracy_m == CoordinateOperation.from_epsg(9282).accuracy
    asker = _check._Asker(CRS(4267), CRS(4326), np.array([[-122.9, 46.5]]))
    chain = next(c.op for c in asker.listed((-122.901, 46.499, -122.899, 46.501)) if c.op.codes == ("EPSG:1241", "EPSG:1737"))
    assert chain.accuracy == 1.5 == CoordinateOperation.from_epsg(8621).accuracy


def test_what_is_reported_is_what_pyproj_did(only_grids):
    """The operation in use, read here from pyproj without the code under test."""
    only_grids()
    for k, (lon, lat, a, b, *_) in ROWS.items():
        x, y = at(a, lon, lat)
        t = Transformer.from_crs(a, b, always_xy=True)
        t.transform(x, y)
        try:
            u = t.get_last_used_operation()
        except pyproj.exceptions.ProjError:                   # 4258 to 4326 does nothing to the coordinates, and pyproj does not call PROJ
            u = t
            assert k == 22
        op = check(a, b, (x, y)).groups[0].operation
        assert op.accuracy_m == (None if u.accuracy < 0 else pytest.approx(u.accuracy)), k
        real = steps(u)
        assert op.codes == tuple(f"EPSG:{c}" for _, c, _ in real if c), k
        assert op.name == " + ".join(n for n, _, _ in real) or not real, k


# --------------------------------------------------------------------------------------------- a way that holds
TRAP = {"Melbourne": (144.96, -37.81, 20255, 7855), "Hobart": (147.33, -42.88, 20255, 7855), "Sydney": (151.2, -33.87, 20256, 7856),
        "Brisbane": (153.03, -27.47, 20256, 7856), "Canberra": (149.13, -35.28, 20255, 7855)}


@pytest.mark.parametrize("files", [[], [A66]], ids=["without", "with"])
@pytest.mark.parametrize("place", TRAP)
def test_the_way_check_suggests_gives_the_operation_it_names(place, files, only_grids):
    """AGD66 to GDA2020: the only operation between the two is for the Australian Capital Territory. Elsewhere PROJ's default
    is a ballpark operation (on 9.5.1 at all four other places), or a route through GDA94."""
    only_grids(*files)
    lon, lat, a, b = TRAP[place]
    x, y = at(a, lon, lat)
    g = one(a, b, lon, lat)
    via = Transformer.from_crs(4283, b, always_xy=True).transform(*Transformer.from_crs(a, 4283, always_xy=True).transform(x, y))
    default = Transformer.from_crs(a, b, always_xy=True).transform(x, y)
    assert g.ballpark == (place in ("Melbourne", "Hobart") or (BEFORE_9_8 and place != "Canberra"))
    if not g.ballpark:
        assert g.way is None and math.dist(default, via) < 0.1
        if place == "Canberra":
            assert g.operation.codes == ("EPSG:9185",) and not g.outside_area and g.status == "no_grid_known"
        return
    assert g.advice == "avoid_ballpark" and math.dist(default, via) > 190
    assert len(g.way) == (2 if BEFORE_9_8 else 1) and all(code in g.message for code in g.way)
    there, ops = run_way(g, x, y)
    real = [s for op in ops for s in steps(op)]
    assert [n for n, _, _ in real] == g.way_gives.name.split(" + ") and tuple(f"EPSG:{c}" for _, c, _ in real) == g.way_gives.codes
    assert g.way_gives.name in g.message and not any(ballpark for _, _, ballpark in real)
    assert all(o.area_of_use.west <= lon <= o.area_of_use.east and o.area_of_use.south <= lat <= o.area_of_use.north for o in ops)
    assert math.dist(there, via) < 0.01
    assert g.way_gives.uses_grid == bool(files) and "allow_ballpark" not in g.message


def test_allow_ballpark_by_itself_is_not_a_way(only_grids):
    """At Melbourne it leads to the operation of the Capital Territory, whose area of use does not hold the place."""
    only_grids()
    x, y = at(20255, 144.96, -37.81)
    t = Transformer.from_crs(20255, 7855, always_xy=True, allow_ballpark=False)
    t.transform(x, y)
    op = _check._Op(t.get_last_used_operation())
    assert op.codes == ("EPSG:9185",) and op.accuracy == 0.05 and not op.ballpark
    assert not op.holds(144.96, -37.81) and op.holds(149.13, -35.28)
    asker = _check._Asker(CRS(20255), CRS(7855), np.array([[x, y]]))
    assert _check._passes(asker, t, (asker.source, asker.target), np.array([0]), asker.xy) is None
    assert _check._Op(_default(20255, 7855, x, y)).box == (-180.0, -90.0, 180.0, 90.0)       # the ballpark one: only its flag tells


def _default(a, b, x, y):
    t = Transformer.from_crs(a, b, always_xy=True)
    t.transform(x, y)
    return t.get_last_used_operation()


def test_at_sea_in_two_steps_or_one(only_grids):
    """ED50 to ETRS89 in the North Sea: operations between the two exist for the countries around, none for this place."""
    only_grids()
    x, y = at(23031, 3.0, 56.0)
    g = one(23031, 25831, 3.0, 56.0)
    assert (g.status, g.ballpark, g.outside_area, g.advice) == ("no_grid_known", True, False, "avoid_ballpark")
    _, ops = run_way(g, x, y)
    assert g.way_gives.codes == tuple(f"EPSG:{c}" for op in ops for _, c, _ in steps(op)) and g.way_gives.codes[-1] == "EPSG:1149"
    # PROJ sets operations for offshore areas behind others, so in two steps it takes one stated at 6 m, not the one stated at 1 m
    assert g.way_gives.accuracy_m == (7.0 if BEFORE_9_8 else 2.0)


def test_off_angola(only_grids):
    """The one place of 1,168 where PROJ takes a ballpark operation and lists a proper one, for an offshore area."""
    only_grids()
    g = one(4220, 4326, 11.93, -9.4)
    _, ops = run_way(g, 11.93, -9.4)
    assert g.ballpark and len(g.way) == (2 if BEFORE_9_8 else 1)
    assert g.way_gives.name == "Camacupa 1948 to RSAO13 (1) + RSAO13 to WGS 84 (1)" == " + ".join(n for op in ops for n, _, _ in steps(op))


def test_the_second_way_is_tried_before_two_steps(only_grids, monkeypatch):
    """A small area together with allow_ballpark=False. In 5,284 checks it never was the first that passed, so the first is taken
    away here: with an area alone, the default Transformer is given. On PROJ 9.5.1 the two options together make no Transformer
    at this place, and two steps follow."""
    only_grids()
    real, asked = Transformer.from_crs, []

    def without_the_first(a, b, *args, **options):
        asked.append(sorted(options))
        return real(a, b, always_xy=True) if set(options) == {"always_xy", "area_of_interest"} else real(a, b, *args, **options)

    monkeypatch.setattr(pyproj.Transformer, "from_crs", staticmethod(without_the_first))
    x, y = at(20255, 144.96, -37.81)
    asked.clear()
    g = check(20255, 7855, (x, y)).groups[0]
    monkeypatch.undo()
    only_grids()
    assert [o for o in asked if "area_of_interest" in o] == [["always_xy", "area_of_interest"], ["allow_ballpark", "always_xy", "area_of_interest"]]
    if BEFORE_9_8:
        assert len(g.way) == 2 and "allow_ballpark" not in g.message
    else:
        assert len(g.way) == 1 and "area_of_interest=AreaOfInterest(" in g.way[0] and g.way[0].endswith(", allow_ballpark=False)") and g.way[0] in g.message
    _, ops = run_way(g, x, y)
    assert g.way_gives.name == "AGD66 to GDA94 (4) + GDA94 to GDA2020 (1)" == " + ".join(n for op in ops for n, _, _ in steps(op))


def test_where_a_missing_grid_is_the_way_out(only_grids):
    """WGS 84 to ATS77 in New Brunswick: the operation PROJ would take by default needs a file, and nothing else is found. PROJ is
    left with an operation that does nothing, among several; pyproj then does not describe it, and the group does."""
    only_grids()
    g = one(4326, 4122, -66.375, 46.315)
    assert (g.status, g.ballpark, g.advice, g.way) == ("grid_missing", True, "avoid_ballpark", None)
    assert g.operation.name == "Ballpark geographic offset from WGS 84 to ATS77"
    assert "among the operations it takes by default" in g.message and g.message.endswith("Without that file check found no other way in this version of PROJ.")
    assert f"`pyproj sync --file {g.alternative.grids[0].name}`" in g.message


def test_a_better_operation_that_is_installed_is_named_with_a_way(only_grids, monkeypatch):
    """Among PROJ's own choices I found no such case but with a ballpark operation. Here one is put together: the default
    Transformer is given the coarse Belgian operation, with the grid installed."""
    only_grids(BE)
    real = Transformer.from_crs

    def coarse(a, b, *args, **options):
        if options == {"always_xy": True} and (CRS(a).to_epsg(), CRS(b).to_epsg()) == (31370, 3812):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                return next(t for t in TransformerGroup(a, b, always_xy=True).transformers if t.accuracy == 0.2)
        return real(a, b, *args, **options)

    monkeypatch.setattr(pyproj.Transformer, "from_crs", staticmethod(coarse))
    g = one(31370, 3812, 4.4, 50.9)
    assert (g.status, g.advice, g.ballpark) == ("better_installed", "name_the_operation", False)
    assert g.operation.codes == ("EPSG:15928",) and g.alternative.codes == ("EPSG:8369",) == g.way_gives.codes
    assert len(g.way) == 1 and g.way[0] in g.message and f"the grid {BE} is at hand" in g.message
    assert g.kind == "computed with the grid" and f"The results of the operation in use and of BD72 to ETRS89 (3), with the grid {BE}, lie " in g.message


# ------------------------------------------------------------------------------------------------- my own cases
def test_the_other_direction(only_grids):
    only_grids()
    g = one(4326, 31370, 4.4, 50.9)
    assert (g.status, g.advice) == ("grid_to_related_system", "use_related_system")
    assert g.operation.codes == ("EPSG:15929",) and g.operation.name == "Inverse of BD72 to WGS 84 (3)"
    assert g.alternative.codes == ("EPSG:8369",) and (g.alternative.source_crs, g.alternative.target_crs) == ("EPSG:4258", None)
    assert "To use the grid, transform from EPSG:4258." in g.message


def test_two_places_two_operations(only_grids):
    """ED50 to ETRS89 at Madrid and Paris. Of the two Spanish grid operations stated at 0.2 m, PROJ gives an address for the
    file of one: that one is named."""
    only_grids()
    r = check(4230, 4258, [(-3.7, 40.4), (2.35, 48.86)])
    madrid, paris = r.groups
    assert r.status == "mixed" and (madrid.points, paris.points) == ((0,), (1,))
    assert (madrid.status, madrid.operation.codes, madrid.alternative.codes) == ("grid_missing", ("EPSG:1632",), ("EPSG:15932",))
    assert (paris.status, paris.operation.codes, paris.alternative, paris.advice) == ("no_grid_known", ("EPSG:1650",), None, "none")


def test_an_area_of_use_across_the_180th_meridian(only_grids):
    only_grids()
    g = one(3460, 4326, 178.44, -18.14)                       # Fiji: 176.81 E to 178.15 W
    assert (g.status, g.outside_area, g.operation.codes) == ("no_grid_known", False, ("EPSG:15876",))
    assert not one(3460, 4326, -179.5, -17.0).outside_area and one(3460, 4326, 170.0, -18.0).outside_area
    g = one(4272, 4167, 174.78, -41.29)                       # Wellington
    assert (g.status, g.operation.codes, g.alternative.codes) == ("grid_missing", ("EPSG:1701",), ("EPSG:1568",))


def test_latitude_and_longitude_exchanged(only_grids):
    only_grids()
    g = check(4326, 31370, (50.9, 4.4)).groups[0]
    assert (g.status, g.outside_area, g.advice) == ("no_grid_known", True, "check_points")
    assert "longitude 50.9, latitude 4.4" in g.message and "(Belgium - onshore)" in g.message


def test_a_grid_without_an_address(only_grids):
    """Monte Mario to RDN2008 at Rome: PROJ does not have the file in its collection."""
    only_grids()
    g = one(3004, 7792, 12.5, 41.9)
    assert (g.status, g.advice, g.alternative.codes) == ("grid_missing", "install_grid", ("EPSG:9734",))
    assert [f.url for f in g.alternative.grids] == [None] and "gives no address" in g.message and "pyproj sync" not in g.message


def test_the_list_of_related_systems_is_as_short_as_it_says(only_grids):
    """WGS 84 in any spelling is in it, and every projected system based on it; other systems with that name are not."""
    only_grids()
    for target in (4326, "OGC:CRS84", "WGS84", CRS(4326).to_wkt("WKT1_ESRI"), 3857, "ESRI:102100", 32631, "+proj=utm +zone=31 +datum=WGS84", CRS(32631).to_wkt("WKT1_ESRI")):
        assert one(31370, target, 4.4, 50.9).status == "grid_to_related_system", target
    for target in (9057, "+proj=utm +zone=31 +ellps=WGS84"):                    # one realisation of WGS 84; its ellipsoid without a datum
        assert one(31370, target, 4.4, 50.9).status != "grid_to_related_system", target
    for a, b in ((4326, 3857), (32631, 4326), (32631, 32632)):                  # both of them on it
        assert one(a, b, 4.4, 50.9).status == "no_datum_change"


def test_every_projected_system_on_wgs_84_is_found_by_its_base():
    """By the base system, not by a list of codes: EPSG alone has 362 of them, 122 of them for UTM, in the dataset of PROJ 9.8.1."""
    with sqlite3.connect((Path(pyproj.datadir.get_data_dir().split(os.pathsep)[0]) / "proj.db").as_uri() + "?mode=ro", uri=True) as db:
        rows = db.execute("SELECT auth_name || ':' || code, geodetic_crs_auth_name || ':' || geodetic_crs_code FROM projected_crs WHERE auth_name = 'EPSG' AND deprecated = 0").fetchall()
    on_it, others = [a for a, base in rows if base == "EPSG:4326"], [a for a, base in rows if base != "EPSG:4326"]
    assert len(on_it) == (361 if BEFORE_9_8 else 362) and len(others) > 4000
    assert all(_check._is_based_on(CRS(a), "EPSG:4326") for a in on_it)
    assert not any(_check._is_based_on(CRS(a), "EPSG:4326") for a in others[::20])


# the pair; the place; the operation in use, which is the one to 4326 as well; the operation with a grid
ON_WGS_84 = {(31370, 32631): (4.4, 50.9, "EPSG:15929", "EPSG:8369"), (28992, 32631): (5.1, 52.1, "EPSG:4833", "EPSG:9282"),
             (31287, 32633): (14.0, 47.8, "EPSG:1194", "EPSG:9910"), (27493, 32629): (-8.0, 39.7, "EPSG:1987", "EPSG:6189")}


@pytest.mark.parametrize("a, b", ON_WGS_84)
def test_a_utm_zone_on_wgs_84_gets_the_advice_4326_gets(a, b, only_grids):
    only_grids()
    lon, lat, used, grid = ON_WGS_84[a, b]
    g, h = one(a, b, lon, lat), one(a, 4326, lon, lat)
    assert (g.status, g.advice, g.outside_area, g.ballpark) == (h.status, h.advice, False, False) == ("grid_to_related_system", "use_related_system", False, False)
    assert g.operation.codes == h.operation.codes == (used,) and g.alternative.codes == h.alternative.codes == (grid,)
    zone = CRS(b)
    assert f"no operation with a grid to WGS 84, on which {zone.name} (EPSG:{b}) is based." in g.message
    assert "To use the grid, transform to EPSG:4258, or to a projected system based on it. The file of" in g.message
    assert "projected system" not in h.message and "is based" not in h.message


def test_from_a_projected_system_on_wgs_84(only_grids):
    only_grids()
    g = one(32631, 31370, 4.4, 50.9)
    assert (g.status, g.alternative.source_crs) == ("grid_to_related_system", "EPSG:4258")
    assert "from WGS 84, on which WGS 84 / UTM zone 31N (EPSG:32631) is based." in g.message
    assert "To use the grid, transform from EPSG:4258, or from a projected system based on it." in g.message
    assert "on which the projected system asked for is based" in one(31370, "+proj=utm +zone=31 +datum=WGS84", 4.4, 50.9).message      # it has no name


def test_from_a_projected_system_on_wgs_84_with_the_grid(only_grids):
    """The operation of the related system starts from longitude and latitude, whatever the points are in: from a UTM zone it was once
    given the easting and northing, had no value there, and the status was no_grid_known."""
    only_grids(BE)
    first = check(4326, 31370, (4.4, 50.9))
    for source in (32631, 3857, "+proj=utm +zone=31 +datum=WGS84 +units=us-ft"):
        r = check(source, 31370, Transformer.from_crs(4326, source, always_xy=True).transform(4.4, 50.9))
        g = r.groups[0]
        assert (g.status, g.advice) == ("grid_to_related_system", "use_related_system") and g.operation == first.groups[0].operation and g.alternative == first.groups[0].alternative
        assert r.position_difference_m == pytest.approx(first.position_difference_m, abs=1e-6) and first.position_difference_m[0] == pytest.approx(0.1417, abs=1e-4)


def test_no_datum_transformation_between_two_datums(only_grids):
    """The message says what PROJ does. ETRS89-NOR [EUREF89] and the ETRS89 ensemble are two datums, and PROJ applies a null offset
    between them; the dataset of PROJ 9.5.1 does not have the first."""
    only_grids()
    pairs = [(3812, 25831, 4.4, 50.9)] + ([] if BEFORE_9_8 else [(11025, 4258, 26.4, 80.3)])
    for a, b, lon, lat in pairs:
        g = one(a, b, lon, lat)
        assert (g.status, g.advice) == ("no_datum_change", "none") and g.operation.accuracy_m in (0.0, None)
        assert g.message == "PROJ applies no datum transformation between these two systems, only what changes the projection, the units or the order of the axes; so no grid plays a part."


def test_the_ground_of_the_related_systems_is_in_epsgs_own_data():
    for entry in _check.RELATED:
        op = CoordinateOperation.from_authority(*entry["ground"].split(":"))
        j = op.to_json_dict()
        assert op.name == entry["ground_name"] and op.accuracy == entry["coincide_m"] == 1.0 and all(p.value == 0 for p in op.params)
        assert (j["source_crs"]["name"], j["target_crs"]["name"]) == (entry["related_name"], entry["asked_name"])
        assert CRS(entry["related"]).name == entry["related_name"] and CRS(entry["asked"]).name == entry["asked_name"]


GERMAN = {"Stuttgart": (9.18, 48.78), "Freiburg": (7.85, 48.00), "Frankfurt": (8.68, 50.11), "Wuerzburg": (9.93, 49.79), "Kassel": (9.49, 51.31),
          "Hanover": (9.73, 52.37), "Hamburg": (9.99, 53.55)}


def test_a_cloud_over_several_states(only_grids):
    """One operation in use can have two different better ones, so a group is an operation and a diagnosis. Hanover is 3 km
    north of the area of use of the operation PROJ takes there: PROJ compares with a box in projected coordinates."""
    only_grids()
    points = [at(31467, *p) for p in GERMAN.values()]
    r = check(31467, 25832, points)
    got = [([list(GERMAN)[i] for i in g.points], g.operation.codes[0], g.alternative.codes[0], g.outside_area) for g in r.groups]
    assert got == [(["Stuttgart", "Freiburg"], "EPSG:1778", "EPSG:9338", False), (["Frankfurt", "Wuerzburg"], "EPSG:1778", "EPSG:9940", False),
                   (["Kassel"], "EPSG:1779", "EPSG:9940", False), (["Hanover"], "EPSG:1779", "EPSG:15948", True),
                   (["Hamburg"], "EPSG:1780", "EPSG:15948", False)]
    assert r.status == "grid_missing" and all(g.advice == "install_grid" for g in r.groups)
    assert "for Germany - Hessen" in r.groups[1].message       # a box holds places beyond the border: the name says whose grid it is


@pytest.mark.parametrize("a, b, box, files", [(31467, 25832, (7.6, 47.6, 10.4, 54.8), [BW, GERMANY]), (31467, 4326, (7.6, 47.6, 10.4, 54.8), []),
                                              (20255, 7855, (144.0, -43.0, 150.0, -34.0), []), (4230, 4326, (-9.0, 36.0, 5.0, 52.0), [])])
def test_a_cloud_is_answered_as_every_point_by_itself(a, b, box, files, only_grids, monkeypatch):
    only_grids(*files)
    monkeypatch.setattr(_check, "_find_way", lambda asker, idx, wanted: [(idx, None)])          # slow, and tested above
    rng = np.random.default_rng(20)
    p = np.column_stack(at(a, rng.uniform(box[0], box[2], 60), rng.uniform(box[1], box[3], 60)))
    say = lambda g: (g.status, g.operation, g.alternative, g.ballpark, g.outside_area)
    cloud = {i: say(g) for g in check(a, b, p).groups for i in g.points}
    assert sorted(cloud) == list(range(60)) and all(cloud[i] == say(check(a, b, p[i]).groups[0]) for i in range(60))


def test_a_file_with_a_gap_is_not_better(only_grids):
    """NAD27 to NAD83 in Montana with the Canadian file alone: the box of its operation reaches south to 40 N, the file does
    not. PROJ is then left with a ballpark operation, and the installed grid is no help here. Without any file PROJ goes
    through WGS 84."""
    only_grids()
    g = one(26712, 26912, -111.5, 45.26)
    assert (g.status, g.ballpark, g.operation.codes) == ("grid_missing", False, ("EPSG:1175", "EPSG:1188"))
    only_grids(CANADA)
    g = one(26712, 26912, -111.5, 45.26)
    assert (g.status, g.ballpark, g.advice) == ("grid_missing", True, "avoid_ballpark")
    assert CANADA not in [f.name for f in g.alternative.grids] and g.alternative.accuracy_m == 0.15


# --------------------------------------------------------------------------- a grid file without a value at the point
# The Austrian file is a box with zero in every node well outside the country, and EPSG's area of use is the same box. PROJ takes zero
# for a shift of zero, uses the grid, and gives the coordinates back as they were, 60 to 84 m from the other operation.
EMPTY = {"Rosenheim": (12.13, 47.856), "Bolzano": (11.35, 46.50), "Maribor": (15.645, 46.557)}
FILLED = {"Innsbruck": (11.40, 47.27), "Berchtesgaden": (13.0, 47.60)}                       # the second lies in Germany, and has a value
BAND = (12.14847, 47.78819)                                                                  # in a cell of the file with two empty and two filled nodes


@pytest.mark.parametrize("a, b", [(4312, 4258), (4258, 4312), (31287, 3416)])
@pytest.mark.parametrize("place", EMPTY)
def test_the_grid_in_use_has_no_value_at_the_point(place, a, b, only_grids):
    only_grids(AT)
    p = at(a, *EMPTY[place])
    r = check(a, b, p, tolerance=100.0)
    g = r.groups[0]
    there = Transformer.from_crs(b, CRS(b).geodetic_crs, always_xy=True).transform(*Transformer.from_crs(a, b, always_xy=True).transform(*p))
    assert there == pytest.approx(EMPTY[place], abs=1e-9)      # PROJ left longitude and latitude as they were
    assert (g.status, g.no_grid_value, g.outside_area, g.ballpark, g.advice) == ("grid_used", True, False, False, "check_points")
    assert g.operation.codes == ("EPSG:9910",) and g.alternative.codes == ("EPSG:1619",) and not g.alternative.uses_grid
    assert "The file has no value at this point: PROJ takes that for a shift of zero, and left longitude and latitude as they were." in g.message
    assert (r.position_difference_m, r.position_reason, r.position_verdict) == ((None,), (f"The grid {AT} gives no value here.",), "not shown") and g.kind is None


def test_the_message_where_the_grid_has_no_value(only_grids):
    """Word for word, at Rosenheim. Without another operation the last sentence says so."""
    only_grids(AT)
    r = check(4312, 4258, EMPTY["Rosenheim"])
    assert r.groups[0].message == (
        f"PROJ uses MGI to ETRS89 (8), stated at 0.14 m, with the grid {AT}. The file has no value at this point: PROJ takes that for a shift of zero, and left "
        "longitude and latitude as they were. This point probably lies outside the country the grid is for (Austria). For this place PROJ also lists MGI to ETRS89 (1), "
        "stated at 1.5 m, which does without this grid.")
    assert str(r).startswith("grid_used (no value in its grid); advice: check_points\n")
    many = check(4312, 4258, list(EMPTY.values())).groups[0].message
    assert "has no value at these points" in many and "These points probably lie outside the country" in many
    assert "lists no operation for this place that does without this grid" in _check.TEXTS["nothing_without_it"]


@pytest.mark.parametrize("place", EMPTY)
def test_a_grid_without_a_value_is_no_alternative(place, only_grids):
    """MGI to WGS 84: the grid of the related system is not advised where it has no value, and there is no number."""
    only_grids(AT)
    r = check(4312, 4326, EMPTY[place])
    g = r.groups[0]
    assert (g.status, g.advice, g.alternative, g.no_grid_value, g.kind) == ("no_grid_known", "none", None, False, None)
    assert g.message == (f"PROJ uses MGI to WGS 84 (3), stated at 1.5 m. A grid operation, MGI to ETRS89 (8), stated at 0.14 m, leads to ETRS89 (EPSG:4258), and the grid {AT} is at hand, "
                         "but the file has no value here.")
    assert (r.position_difference_m, r.position_reason) == ((None,), (f"The grid {AT} gives no value here.",))


@pytest.mark.parametrize("place", FILLED)
def test_a_place_with_a_value_stays_as_it_was(place, only_grids):
    only_grids(AT)
    for a, b in ((4312, 4258), (4258, 4312)):
        g = check(a, b, FILLED[place]).groups[0]
        assert (g.status, g.no_grid_value, g.outside_area, g.advice, g.alternative) == ("grid_used", False, False, "none", None)
    r = check(4312, 4326, FILLED[place])
    assert (r.status, r.groups[0].advice) == ("grid_to_related_system", "use_related_system") and 0.3 < r.position_difference_m[0] < 0.6


def test_where_the_values_of_a_file_end(only_grids):
    """A band one cell wide mixes empty nodes with filled ones: part of the shift of about 100 m is missing. Backwards PROJ does not get to
    an end there and takes the other operation."""
    only_grids(AT)
    r = check(4312, 4258, BAND)
    g = r.groups[0]
    assert (g.status, g.no_grid_value, g.advice) == ("grid_used", True, "check_points") and "The values of the file end at this point: PROJ mixes them with a shift of zero, and part of the shift is missing." in g.message
    assert r.position_reason == (f"The grid {AT} gives no whole value here, because its values end at this place.",)
    moved = Transformer.from_crs(4312, 4258, always_xy=True).transform(*BAND)
    whole = Transformer.from_crs(4312, 4258, always_xy=True).transform(*FILLED["Innsbruck"])
    size = lambda p, q: Geod(GRS80).inv(*p, *q)[2]
    assert 20 < size(BAND, moved) < 60 < size(FILLED["Innsbruck"], whole)
    g = check(4312, 4326, BAND).groups[0]
    assert (g.status, g.alternative) == ("no_grid_known", None) and g.message.endswith("is at hand, but the values of the file end here.")
    g = check(4258, 4312, BAND).groups[0]
    assert (g.status, g.no_grid_value, g.operation.codes) == ("no_grid_known", False, ("EPSG:1619",)) and "but the file has no value here" in g.message
    groups = check(4312, 4258, [EMPTY["Rosenheim"], BAND, FILLED["Innsbruck"]]).groups
    assert [(g.points, g.no_grid_value) for g in groups] == [((0,), True), ((1,), True), ((2,), False)]


def test_only_the_step_of_the_grid_is_asked(only_grids):
    """Not the whole chain, and neither a jump between two grids of one file nor a small shift is taken for a gap."""
    only_grids(AT, "au_icsm_National_84_02_07_01.tif", "ch_swisstopo_CHENyx06a.tif")

    def lacking(name, lon, lat, before="proj=unitconvert xy_in=deg xy_out=rad"):
        op = type("Op", (), dict(grid_steps=(((before,), f"proj=hgridshift grids={name}", name),)))
        return _check._Asker(CRS(4326), CRS(4326), np.array([[lon, lat]])).lacking(op, [lon], [lat])

    assert lacking(AT, *EMPTY["Maribor"]) == [(AT, False)] and lacking(AT, *BAND) == [(AT, True)] and lacking(AT, *FILLED["Berchtesgaden"]) == [None]
    # 0.4 m from the edge of a grid: the shift changes by 1.2 m on one side of the point, and hardly on the other
    au, lon, lat = "au_icsm_National_84_02_07_01.tif", 122.749996, -18.041843
    t = Transformer.from_pipeline(f"+proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad +step +proj=hgridshift +grids={au} +step +proj=unitconvert +xy_in=rad +xy_out=deg")
    here, beyond = (np.subtract(t.transform(x, lat), (x, lat)) * (106e3, 111e3) for x in (lon, lon + 1e-5))
    assert math.dist(here, beyond) > 1.0 and lacking(au, lon, lat) == [None]
    bern = Transformer.from_crs(21781, 4149, always_xy=True).transform(600000, 200000)
    assert lacking("ch_swisstopo_CHENyx06a.tif", *bern) == [None]                             # a shift of 0.08 m
    assert lacking(AT, 4500000.0, 5300000.0, before="proj=noop") == [None]                    # not longitude and latitude: nothing is said
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert lacking(AT, 0.0, 90.0) == [None]                                                 # outside the file, and at the pole


def test_a_null_grid_is_no_file(only_grids):
    """The old way to say "no shift". By itself it is no grid; at the end of a list it gives a shift of zero where no file has a value."""
    only_grids(CONUS)
    r = check("+proj=merc +a=6378137 +b=6378137 +nadgrids=@null +no_defs", 4326, (490000.0, 6600000.0))
    assert not r.groups[0].no_grid_value and not (r.groups[0].operation and r.groups[0].operation.uses_grid)
    nad27 = f"+proj=longlat +ellps=clrk66 +nadgrids=@{CONUS},@null +no_defs"
    here, elsewhere = (check(nad27, 4326, p).groups[0] for p in ((-100.0, 40.0), (11.4, 47.27)))
    assert [g.name.lstrip("@") for g in here.operation.grids] == [CONUS] and not here.no_grid_value
    assert elsewhere.no_grid_value and elsewhere.advice == "check_points" and elsewhere.alternative is None and "has no value at this point" in elsewhere.message
    assert elsewhere.message.endswith("This point probably lies outside the country the grid is for. PROJ lists no operation for this place that does without this grid.")


def test_a_way_goes_through_no_file_without_a_value(only_grids):
    only_grids(AT)
    t = Transformer.from_crs(4312, 4258, always_xy=True)
    for p, passes in ((EMPTY["Bolzano"], False), (BAND, False), (FILLED["Innsbruck"], True)):
        asker = _check._Asker(CRS(4312), CRS(4258), np.array([p]))
        assert (_check._passes(asker, t, (asker.source, asker.target), np.array([0]), asker.xy) is not None) == passes


# ----------------------------------------------------------------------------------- NADCON 5: there a zero is a value
def noaa(folder, lon, lat, shifts):
    """Small files in the form of NOAA's for NADCON 5, for PROJ to find: in each the same shift all around a place, north and east in arc-seconds."""
    import tifffile
    folder.mkdir()
    about = "".join(f'<Item name="{name}"{more}>{value}</Item>' for name, more, value in (
        ("TYPE", "", "HORIZONTAL_OFFSET"), ("interpolation_method", "", "biquadratic"),
        *((k, f' sample="{i}" role="{k.lower()}"', v) for i in (0, 1) for k, v in (("DESCRIPTION", ("latitude_offset", "longitude_offset")[i]), ("UNITTYPE", "arc-second"))),
        ("positive_value", ' sample="1"', "east")))
    keys = (1, 1, 0, 2, 1024, 0, 1, 2, 1025, 0, 1, 2)        # longitude and latitude, and a value belongs to a node
    for name, shift in shifts.items():
        tifffile.imwrite(folder / name, np.zeros((9, 9, 2), dtype=np.float32) + np.float32(shift), photometric="minisblack", planarconfig="contig", metadata=None, extratags=[
            (33550, "d", 3, (0.25, 0.25, 0.0), True), (33922, "d", 6, (0.0, 0.0, 0.0, round(lon) - 1.0, round(lat) + 1.0, 0.0), True),
            (34735, "H", len(keys), keys, True), (42112, "s", 0, f"<GDALMetadata>{about}</GDALMetadata>", True)])
    pyproj.datadir.append_data_dir(str(folder))              # only_grids() takes it away again


NADCON5 = tuple(f"us_noaa_nadcon5_{k}_conus.tif" for k in ("nad27_nad83_1986", "nad83_1986_nad83_harn", "nad83_harn_nad83_fbn", "nad83_fbn_nad83_2007", "nad83_2007_nad83_2011"))
TO_FBN, TO_2007 = NADCON5[2:4]
MISSOURI, COLORADO = (-92.18, 40.11), (2357172, 1490667)     # the second in feet, EPSG:2878: 107.731 W, 37.993 N


def test_a_zero_of_nadcon_5_is_a_value(only_grids, tmp_path):
    """From NAD83(HARN) to NAD83(FBN) nothing moved in two thirds of the conterminous USA, state by state, and NOAA's file says zero there. That is no gap, as it is in the Austrian file.
    NOAA's five files are 95 MB together, so these here are small and have its shifts at the place."""
    only_grids()
    noaa(tmp_path / "noaa", *MISSOURI, dict(zip(NADCON5, ((0.140872, -0.658274), (-0.005768, 0.010814), (0.0, 0.0), (-0.000642, 0.000258), (-0.000005, 0.000785)))))
    g = one(4267, 6318, *MISSOURI)                           # NAD27 to NAD83(2011)
    assert (g.status, g.no_grid_value, g.advice, g.outside_area) == ("grid_used", False, "none", False)
    assert tuple(f.name for f in g.operation.grids) == NADCON5 and "no value" not in g.message
    moved = np.subtract(Transformer.from_crs(4267, 6318, always_xy=True).transform(*MISSOURI), MISSOURI) * 3600
    assert moved == pytest.approx((-0.646417, 0.134457), abs=2e-6)       # the sum of the five
    back = check(6318, 4267, MISSOURI).groups[0]
    assert (back.status, back.no_grid_value, back.advice) == ("grid_used", False, "none")
    asks, way = one(4152, 8990, *MISSOURI), check(4152, 8990, MISSOURI, epoch=2027).groups[0]     # NAD83(HARN) to ITRF90: a ballpark operation, and the way around it goes through that file; the next one is stated at 3 m
    assert asks.way_gives == way.way_gives and asks.kind is None                                 # ITRF90 moves, so the way has a number only with a date
    assert way.ballpark and way.way_gives.name.startswith("NAD83(HARN) to NAD83(FBN) (1) + ") and way.way_gives.accuracy_m < 0.2 and way.kind == "computed with the grid"


def test_a_route_with_a_zero_of_nadcon_5_is_an_alternative(only_grids, tmp_path):
    """NAD83(HARN) to NAD83(NSRS2007): PROJ uses an operation without a grid. The route through NAD83(FBN) is stated as well as that one, and lies 21 mm from it."""
    only_grids()
    asked = check(2878, 3505, COLORADO).groups[0]
    assert (asked.status, asked.advice) == ("grid_alternative", "choose_by_scope") and not any(f.installed for f in asked.alternative.grids)
    noaa(tmp_path / "noaa", -107.731, 37.993, {TO_FBN: (0.0, 0.0), TO_2007: (0.000631, -0.000354)})
    r = check(2878, 3505, COLORADO)
    [g] = r.groups
    assert (g.status, g.no_grid_value, g.advice, g.kind) == ("grid_alternative", False, "choose_by_scope", "computed with the grid")
    assert r.position_difference_m == (pytest.approx(0.021, abs=0.0005),) and [f.name for f in g.relative_to.grids] == [TO_FBN, TO_2007] and "no value" not in g.message


# ------------------------------------------------------------------------------- a file to fetch, and more than one file
AGAIN, AGAIN_FOR_MORE = (f"Run check again once {they} there: a file can be without a value in part of its area." for they in ("it is", "they are"))


def test_a_message_that_says_to_fetch_a_file_says_to_run_check_again(only_grids):
    """Once, right behind the sentence with the command, whatever the reason to fetch it. A message without a command does not say it."""
    only_grids()
    asked = {k: check(a, b, at(a, lon, lat)).groups[0] for k, (lon, lat, a, b, *_) in ROWS.items()}
    asked.update(the_way_out=one(4326, 4122, -66.375, 46.315), five_files=one(4267, 6318, *MISSOURI), two_files=check(2878, 3505, COLORADO).groups[0], no_address=one(3004, 7792, 12.5, 41.9))
    for name, g in asked.items():
        commands = g.message.count("`pyproj sync --file ")
        assert g.message.count("un check again") == (commands > 0), (name, g.message)
        if commands:
            before, after = g.message.split(AGAIN if commands == 1 else AGAIN_FOR_MORE)
            assert before.endswith(("and PROJ reads the parts it needs by itself. ", " (start Python again after that). ", " does not change the operation PROJ takes by default. ")), (name, before)
            assert "pyproj sync" not in after, (name, after)
    said = lambda *names: {asked[name].status for name in names}
    assert said(1, "five_files") == {"grid_missing"} and said(19, "two_files") == {"grid_alternative"} and said(3) == {"grid_to_related_system"}
    assert asked[17].ballpark and asked["the_way_out"].message.endswith(f" {AGAIN} Without that file check found no other way in this version of PROJ.")
    assert "pyproj sync" not in asked["no_address"].message and "`pyproj sync --file" in asked["five_files"].message


def test_with_the_network_on_it_is_said_as_well(only_grids, monkeypatch):
    """PROJ's network is on, and the file was not read over it: then the message says how to fetch it."""
    only_grids()
    monkeypatch.setattr(pyproj.network, "is_network_enabled", lambda: True)
    g = one(31370, 3812, 4.4, 50.9)
    assert g.status == "grid_missing" and f"and start Python again; PROJ's network is on, and gave PROJ no values of it here. {AGAIN}" in g.message
    g = one(4267, 6318, *MISSOURI)
    assert f"and start Python again; PROJ's network is on, and gave PROJ no values of them here. {AGAIN_FOR_MORE}" in g.message


def test_where_the_file_changes_nothing_by_default(only_grids, monkeypatch):
    """The message then says so, and to run check again, also where it has no other sentence that does."""
    only_grids()
    listed = _check._Asker.listed
    monkeypatch.setattr(_check._Asker, "listed", lambda self, box: () if box is None else listed(self, box))          # as if PROJ had it not among its own choices
    nothing = "Installing it does not by itself change the operation PROJ takes by default"
    assert one(31370, 3812, 4.4, 50.9).message.endswith(f" {AGAIN} {nothing}.")
    assert one(3004, 7792, 12.5, 41.9).message.endswith(f": it has to come from the authority that issues it. {nothing}: run check again afterwards.")


def test_a_file_outside_the_collection_pyproj_fetches_from(only_grids, monkeypatch):
    """The message has its address and no command, so it does not say to run check again either."""
    only_grids()
    real = _check._Op.__init__

    def elsewhere_in_the_world(self, o):
        real(self, o)
        self.elsewhere = True

    monkeypatch.setattr(_check._Op, "__init__", elsewhere_in_the_world)
    g = one(31370, 3812, 4.4, 50.9)
    assert g.status == "grid_missing" and g.message.endswith(f" It is at https://cdn.proj.org/{BE}, outside the collection `pyproj sync` fetches from.")
    assert one(31370, 4326, 4.4, 50.9).message.endswith(f", is not installed here; it is at https://cdn.proj.org/{BE}, outside the collection `pyproj sync` fetches from.")
    two = f"https://cdn.proj.org/{TO_FBN} and https://cdn.proj.org/{TO_2007}, outside the collection `pyproj sync` fetches from."
    assert check(2878, 3505, COLORADO).groups[0].message.endswith(f", are not installed here; they are at {two}")


IN_THE_PLURAL = {                                            # what stands otherwise in a sentence about more than one file
    "gap": ("{files} is at hand", "{files} are at hand"), "gap_related_to": ("{files} is at hand", "{files} are at hand"), "gap_related_from": ("{files} is at hand", "{files} are at hand"),
    "better_is_here": ("{files} is at hand", "{files} are at hand"), "lacks_all": ("the file has", "one of the files has"), "lacks_part": ("the file end", "one of the files end"),
    "reads_itself": ("the file it", "the files it"), "fetch": ("fetch it", "fetch them"), "fetch_network_on": ("it from {urls}|of it", "them from {urls}|of them"), "once_there": ("it is", "they are"),
    "no_address": ("it has|issues it", "they have|issues them"), "other_address": ("It is", "They are"), "not_by_default": ("Installing it", "Installing them"), "without_it": ("that file", "those files"),
    "missing_as_well": ("A grid is", "Grids are"), "how_to_fetch": ("fetches it", "fetch them"), "how_without_address": ("gives no address for it", "does not give an address for each of them"),
    "how_elsewhere": ("it is", "they are"), "and_not_by_default": ("installing it", "installing them"), "its_file": ("The file|is not", "The files|are not"), "none_no_value": ("{files} gives", "one of {files} gives"),
    "none_part_value": ("{files} gives", "one of {files} gives"), "how_fetch_or_network": ("it with", "them with"), "how_fetch_network_on": ("of it|fetches it", "of them|fetch them")}


def test_more_than_one_file_is_said_in_the_plural():
    """Every text that is about the files of an operation, for one file and for two. The others are the same for both."""
    for name, text in _check.TEXTS.items():
        want = text
        for one_file, more in zip(*(words.split("|") for words in IN_THE_PLURAL.get(name, ("", "")))):
            assert not one_file or want.count(one_file) == 1, (name, one_file)
            want = want.replace(one_file, more) if one_file else want
        assert _check._them(["a"], text) == text and _check._them(["a", "b"], text) == want, name
    assert all(any(words in text for text in _check.TEXTS.values()) for words, _ in _check.FOR_MORE_FILES)          # and none of the pairs is there for nothing


def test_two_files_in_a_message(only_grids, tmp_path):
    """The route through NAD83(FBN) reads two files: both to be fetched, and then both at hand, the second without a value at this place."""
    only_grids()
    say = lambda: check(2878, 3505, COLORADO)
    r, commands = say(), f"`pyproj sync --file {TO_FBN}` and `pyproj sync --file {TO_2007}`"
    assert r.groups[0].message.endswith(f" The files of NAD83(HARN) to NAD83(FBN) (1) + NAD83(FBN) to NAD83(NSRS2007) (1), {TO_FBN} and {TO_2007}, are not installed here; {commands} "
                                        f"fetch them (start Python again after that). {AGAIN_FOR_MORE}")
    assert r.position_reason == (f"No number without the grids {TO_FBN} and {TO_2007}: fetch them with {commands}, or switch on PROJ's network (PROJ_NETWORK=ON).",)
    five = one(4267, 6318, *MISSOURI)
    assert " To fetch them from https://cdn.proj.org/us_noaa_nadcon5_nad27_nad83_1986_conus.tif and " in five.message and five.message.endswith(AGAIN_FOR_MORE)
    noaa(tmp_path / "noaa", -107.731, 37.993, {TO_FBN: (0.0, 0.0)})
    noaa(tmp_path / "far", *MISSOURI, {TO_2007: (-0.000642, 0.000258)})
    r = say()
    assert (r.status, r.groups[0].advice) == ("no_grid_known", "none")
    assert r.groups[0].message.endswith(f", stated at 0.1 m in total, is registered for this place and the grids {TO_FBN} and {TO_2007} are at hand, but one of the files has no value here.")
    assert r.position_reason == (f"One of the grids {TO_FBN} and {TO_2007} gives no value here.",)


# ------------------------------------------------------------------------------------------------ points and systems
def test_no_points_and_points_that_are_none(only_grids):
    only_grids()
    r = check(31370, 3812, [])
    assert (r.status, r.groups, r.points_given, r.reason) == ("undetermined", (), 0, "no points were given")
    good, nan = at(31370, 4.4, 50.9), float("nan")
    r = check(31370, 3812, [good, (nan, 176568.0), (152287.0, float("inf"))])
    assert r.status == "mixed" and [(g.points, g.status) for g in r.groups] == [((0,), "grid_missing"), ((1, 2), "undetermined")]
    assert (r.groups[1].message, r.groups[1].advice, r.groups[1].operation) == ("A coordinate is not finite.", "check_points", None)
    r = check(31370, 3812, [(nan, nan)])
    assert r.status == "undetermined" and "not finite" in r.reason
    mixed = [(1.0, 2.0), (1.0, 2.0, 3.0)]                    # points with two numbers and with three in one call
    rows = np.empty(2, dtype=object)
    rows[:] = mixed
    for wrong in ((1.0, 2.0, 3.0, 4.0), [(1.0, 2.0, 3.0, 4.0)], [1.0], [[[1.0, 2.0]]], mixed, rows, [np.array(p) for p in mixed], [(1.0, 2.0), 3.0]):
        with pytest.raises(ValueError, match="^points must be .* with heights x, y and height, for every point$"):
            check(31370, 3812, wrong)
    with pytest.raises(ValueError, match="could not convert string to float"):                # what else numpy has to say stays as it is
        check(31370, 3812, ("152287", "176568 m"))


def test_a_large_input_is_sampled_and_the_result_says_so(only_grids):
    only_grids()
    rng = np.random.default_rng(3)
    p = np.column_stack(at(31370, rng.uniform(3.0, 5.6, 5000), rng.uniform(50.2, 51.2, 5000)))
    far = at(31370, 12.0, 42.0)
    p[4321] = far                                             # one point far away does not get lost in a sample that is spread out
    r = check(31370, 3812, p)
    assert (r.points_given, r.points_asked) == (5000, 1000) and "1,000 of the 5,000 points were asked" in r.note and r.note in str(r)
    assert sorted((len(g.points), g.outside_area) for g in r.groups) == [(1, True), (999, False)] and (4321,) in [g.points for g in r.groups]
    chosen = np.array(sorted(i for g in r.groups for i in g.points))
    assert {int(np.argmin(p[:, 0])), int(np.argmax(p[:, 0])), int(np.argmin(p[:, 1])), int(np.argmax(p[:, 1]))} <= set(chosen.tolist())
    assert check(31370, 3812, p[:1000]).note is None
    same = check(31370, 3812, np.tile(p[0], (3000, 1)))        # all at one place
    assert same.points_asked == 1000 and len(same.groups) == 1


def test_a_system_in_every_form_pyproj_takes(only_grids):
    only_grids()
    p = at(31370, 4.4, 50.9)
    first = check(31370, 3812, p)
    assert (first.source_crs, first.target_crs) == ("EPSG:31370", "EPSG:3812")
    for source in ("31370", " EPSG:31370 ", "epsg:31370", CRS(31370), np.int64(31370)):
        assert check(source, "3812", p).groups == first.groups
    r = check(CRS(31370).to_wkt(), 3812, p)                    # no code: the way and the name have to do without
    assert r.groups[0].operation == first.groups[0].operation and r.source_crs == "BD72 / Belgian Lambert 72"
    x, y = at(20255, 144.96, -37.81)
    assert "Transformer.from_crs(source_crs, \"EPSG:7855\"" in " ".join(check(CRS(20255).to_wkt(), 7855, (x, y)).groups[0].way) or BEFORE_9_8


@pytest.mark.parametrize("a, b, why", [(31370, 99999, "pyproj does not know the system EPSG:99999"), ("nonsense", 3812, "does not know the system nonsense"),
                                       (4326, "IAU_2015:30100", "do not belong to the same celestial body (Earth vs Moon)"),
                                       (4326, 5709, "EPSG:5709 is a height system alone"), (4978, 4326, "geocentric system")])
def test_what_cannot_be_settled_is_said(a, b, why, only_grids):
    only_grids()
    r = check(a, b, [(4.4, 50.9), (4.5, 50.9)])
    assert r.status == "undetermined" and why in r.reason and [g.points for g in r.groups] == [(0, 1)] and r.points_asked == 0
    assert r.groups[0].advice == "none" and why in r.groups[0].message and r.groups[0].operation is None


def test_a_step_that_changes_nothing_is_no_datum_change(only_grids):
    """PROJ writes a step of the type of a transformation between a system and its 3D form, with every parameter zero."""
    only_grids()
    for a, b in ((4326, 4979), (4326, 4326), (4258, 4937)):
        assert one(a, b, 4.4, 50.9).status == "no_datum_change"
    assert one(4326, 9057, 4.4, 50.9).status == "no_grid_known"                 # zero parameters too, but registered, and stated at 2 m
    assert one("+proj=longlat +ellps=intl", 4326, 4.4, 50.9).ballpark
    g = one("+proj=longlat +ellps=intl +towgs84=-106.8686,52.2978,-103.7239,-0.3366,0.457,-1.8422,-1.2747", 4326, 4.4, 50.9)
    assert (g.status, g.operation.accuracy_m, g.operation.codes, g.outside_area) == ("no_grid_known", None, (), False)
    assert g.operation.area in (None, "World") and "without a stated accuracy" in g.message       # PROJ 9.8.1 gives no area, 9.5.1 the world


# -------------------------------------------------------------------------------------- what check leaves as it was
def test_nothing_is_changed_and_no_table_is_read(only_grids, monkeypatch):
    from gridbound import _query, _table
    only_grids()
    forbidden = lambda *a, **k: pytest.fail("check reads a table")
    for module, name in ((_table, "read_header"), (_table, "Table"), (_query, "_get_index")):
        monkeypatch.setattr(module, name, forbidden)
    monkeypatch.setattr(pyproj.network, "set_network_enabled", lambda *a: pytest.fail("check switches the network"))
    before = pyproj.network.is_network_enabled(), pyproj.datadir.get_data_dir(), list(warnings.filters)
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        for k in (1, 3, 16, 17):                               # the last gives metres without a grid
            lon, lat, a, b, *_ = ROWS[k]
            check(a, b, [at(a, lon, lat)] * 2, tolerance=1.0)
    assert not seen and before == (pyproj.network.is_network_enabled(), pyproj.datadir.get_data_dir(), list(warnings.filters))


def test_a_new_file_is_seen_after_a_new_start(only_grids):
    """The messages say to start Python again once a file is fetched: a running session does not look for it a second time.
    Pointing pyproj at its data folder again has the effect of a new start."""
    only_grids(BE)
    path = pyproj.datadir.get_data_dir()
    folder = Path(path.split(os.pathsep)[-1])
    os.rename(folder / BE, folder / "aside")
    assert one(31370, 3812, 4.4, 50.9).status == "grid_missing"
    os.rename(folder / "aside", folder / BE)
    g = one(31370, 3812, 4.4, 50.9)
    assert g.status == "grid_missing" and "start Python again" in g.message
    pyproj.datadir.set_data_dir(path)
    assert one(31370, 3812, 4.4, 50.9).status == "grid_used"


# ------------------------------------------------------------------------------------------ PROJ's network switched on
def elsewhere(tmp_path, endpoint, grids=(), pairs=((31370, 3812, 4.4, 50.9), (31370, 4326, 4.4, 50.9)), **more):
    """check in a process of its own, with PROJ's network on and its server at an address on this machine. Of the two pairs asked if no
    others are given, the second has a number, where the grid can be read."""
    path = proj_path(tmp_path / "proj", grids)
    code = ("import json, sys, pyproj; from pyproj import Transformer, CRS; pyproj.datadir.set_data_dir(sys.argv[1]); from gridbound import check\n"
            "out = {}\n"
            "for a, b, lon, lat in json.loads(sys.argv[2]):\n"
            "    r = check(a, b, Transformer.from_crs(CRS(a).geodetic_crs, a, always_xy=True).transform(lon, lat))\n"
            "    out[f'{a} {b}'] = r.as_dict()\n"
            "print(json.dumps(out))")
    env = {**os.environ, "PROJ_NETWORK_ENDPOINT": endpoint, "PROJ_USER_WRITABLE_DIRECTORY": str(tmp_path / "user"), "PYTHONPATH": str(ROOT / "src"), **more}
    (tmp_path / "user").mkdir()
    done = subprocess.run([sys.executable, "-c", code, path, json.dumps(pairs)], capture_output=True, text=True, timeout=120, env=env)
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def test_network_on_and_no_answer(tmp_path):
    """The server is a closed port on this machine. PROJ then gives no coordinates by the grid operation it chose; a grid it
    cannot read is not taken for one with a gap."""
    out = elsewhere(tmp_path, "http://127.0.0.1:9", PROJ_NETWORK="ON")
    r = out["31370 3812"]
    assert r["network_on"] and r["status"] == "undetermined" and "network is on, and it got no answer" in r["reason"]
    g = out["31370 4326"]["groups"][0]
    assert g["status"] == "grid_to_related_system" and g["alternative"]["grids"][0]["installed"] is False and "pyproj sync" in g["message"]
    assert out["31370 4326"]["position_difference_m"] == [None] and g["kind"] is None
    assert out["31370 4326"]["position_reason"] == [f"No number without the grid {BE}: PROJ's network is on, and gave PROJ no values of it here; `pyproj sync --file {BE}` fetches it."]


def test_network_on_and_a_server_with_the_grid(tmp_path):
    """The grid is not on this machine's PROJ path, and PROJ reads parts of it from a server: here, one in this process."""
    if not have_grid(BE):
        pytest.skip("grid file not present")
    data = (GRID_DIR / BE).read_bytes()

    class Server(BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def do_GET(self):
            m = re.fullmatch(r"bytes=(\d+)-(\d+)", self.headers.get("Range", ""))
            found = self.path == "/" + BE and m is not None
            lo, hi = (int(m[1]), min(int(m[2]), len(data) - 1)) if found else (0, -1)
            self.send_response(206 if found else 404)
            self.send_header("Content-Length", str(hi - lo + 1))
            self.send_header("Content-Range", f"bytes {lo}-{hi}/{len(data)}")
            self.end_headers()
            self.wfile.write(data[lo:hi + 1])

        def log_message(self, *args):
            pass

    server = HTTPServer(("127.0.0.1", 0), Server)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        out = elsewhere(tmp_path, f"http://127.0.0.1:{server.server_port}", PROJ_NETWORK="ON")
    finally:
        server.shutdown()
        server.server_close()
    g = out["31370 3812"]["groups"][0]
    assert g["status"] == "grid_used" and g["operation"]["codes"] == ["EPSG:8369"] and g["advice"] == "none"
    assert [(f["name"], f["installed"], f["read_by_proj"]) for f in g["operation"]["grids"]] == [(BE, False, True)]
    assert "PROJ reads the parts of the file it needs by itself" in g["message"]
    r = out["31370 4326"]                                     # the number is that of the local file; its hash is not known, its address is
    g = r["groups"][0]
    assert r["position_difference_m"] == [pytest.approx(METRES[3][0], abs=2e-6)] and g["kind"] == "computed with the grid"
    assert g["relative_to"] == dict(operation="BD72 to ETRS89 (3)", accuracy_m=0.01, grids=[dict(name=BE, sha256=None, url=f"http://127.0.0.1:{server.server_port}/{BE}")])


def test_only_the_best_operation(tmp_path):
    """PROJ_ONLY_BEST_DEFAULT asks PROJ for its best operation or nothing. PROJ 9.5.1 as pyproj 3.7 uses it does not act on it."""
    r = elsewhere(tmp_path, "https://cdn.proj.org", PROJ_NETWORK="OFF", PROJ_ONLY_BEST_DEFAULT="ON")["31370 3812"]
    assert not r["network_on"]
    if BEFORE_9_8:
        assert r["status"] == "grid_missing"
    else:
        assert r["status"] == "undetermined" and "only_best" in r["reason"] and BE in r["reason"]


@pytest.mark.parametrize("words, more", [("its network is on, and it got no answer", {"PROJ_NETWORK": "ON"}), ("(only_best)", {"PROJ_NETWORK": "OFF", "PROJ_ONLY_BEST_DEFAULT": "ON"})],
                         ids=["the network", "only_best"])
def test_a_setting_is_the_reason_or_the_point_is(words, more, tmp_path):
    """In Brussels PROJ gives no coordinates because of the setting, and the advice is none. Outside the area of use of the source system
    it gives no coordinates with any setting, and the advice is to look at the point."""
    out = elsewhere(tmp_path, "http://127.0.0.1:9", pairs=[(31370, 3812, 4.4, 50.9), (4267, 3857, 40, -100)], **more)
    inside, outside = (out[k]["groups"][0] for k in ("31370 3812", "4267 3857"))
    if not (BEFORE_9_8 and "PROJ_ONLY_BEST_DEFAULT" in more):              # not acted on, see above
        assert (inside["status"], inside["advice"]) == ("undetermined", "none") and words in inside["message"] and LOOK not in inside["message"]
    assert (outside["status"], outside["advice"]) == ("undetermined", "check_points") and words not in outside["message"] and outside["message"].endswith(LOOK)


# ------------------------------------------------------------------------------------------------------ the metres
def geodetic(code):
    return {27572: CRS(4275)}.get(code) or CRS(code).geodetic_crs


def east(code, lon, lat, metres=1000.0):
    """The place that far to the east, on the datum of a system."""
    return geodetic(code).get_geod().fwd(lon, lat, 90.0, metres)[:2]


def shift(a, b, parameters):
    return f"+step +proj=push +v_3 +step +proj=cart {a} +step +proj=helmert {parameters} +step +inv +proj=cart {b} +step +proj=pop +v_3 "


INTL, BESSEL, NTF, GRS80, WGS84 = "+ellps=intl", "+ellps=bessel", "+a=6378249.2 +b=6356515", "+ellps=GRS80", "+ellps=WGS84"
FRAME = "+convention=coordinate_frame"
GDA94_TO_GDA2020 = shift(GRS80, GRS80, f"+x=0.06155 +y=-0.01087 +z=-0.04019 +rx=-0.0394924 +ry=-0.0327221 +rz=-0.0328979 +s=-0.009994 {FRAME}")
# the row: the position difference at its point, and the difference of the distance to a point 1 km to the east, in metres; then both
# operations as text, written out from the parameters EPSG registers, and the ellipsoid of the target system
METRES = {
    3: (0.142509, -0.015003, shift(INTL, WGS84, f"+x=-106.8686 +y=52.2978 +z=-103.7239 +rx=-0.3366 +ry=0.457 +rz=-1.8422 +s=-1.2747 {FRAME}"), BE, WGS84),
    6: (0.020465, 0.003887, shift(BESSEL, WGS84, "+x=565.4171 +y=50.3319 +z=465.5524 +rx=0.398957388 +ry=-0.343987817 +rz=1.877401640 +s=4.0725 " + FRAME), NL, WGS84),
    8: (1.357966, -0.008435, shift(NTF, WGS84, "+x=-168 +y=-60 +z=320"), FR, WGS84),
    10: (0.054876, -0.000115, shift(BESSEL, WGS84, "+x=674.374 +y=15.056 +z=405.346"), CH, WGS84),
    11: (0.123935, -0.014684, shift(BESSEL, WGS84, f"+x=601.705 +y=84.263 +z=485.227 +rx=-4.7354 +ry=-1.3145 +rz=-5.393 +s=-2.3887 {FRAME}"), AT, WGS84),
    12: (0.436941, 0.002674, shift(INTL, WGS84, f"+x=-239.749 +y=88.181 +z=30.488 +rx=-0.263 +ry=-0.082 +rz=-1.211 +s=2.229 {FRAME}"), PT, WGS84),
    17: (204.379135, -0.010966, "", A66, GRS80),               # a ballpark operation leaves longitude and latitude as they are
    19: (0.002214, 0.000230, GDA94_TO_GDA2020, G2020, GRS80),
}
METRES[4] = METRES[3]                                         # to Web Mercator


def by_hand(steps, places):
    t = Transformer.from_pipeline(f"+proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad {steps} +step +proj=unitconvert +xy_in=rad +xy_out=deg")
    return [t.transform(*p) for p in places]


@pytest.mark.parametrize("k", METRES)
def test_the_metres_of_a_row(k, only_grids):
    """The operation in use against the one with the grid: as check gives them, and by hand from the text of both operations, without
    a detour through the target system."""
    position, distance, coarse, file, ellipsoid = METRES[k]
    lon, lat, a, b, *_ = ROWS[k]
    only_grids(file)
    places = [(lon, lat), east(a, lon, lat)]
    r = check(a, b, [at(a, *p) for p in places], tolerance=0.01)
    assert r.position_difference_m[0] == pytest.approx(position, abs=2e-6) and r.distance_difference_m == (pytest.approx(distance, abs=2e-6),)
    first = by_hand(coarse, places)
    second = by_hand(f"+step +proj=hgridshift +grids={file} " + (GDA94_TO_GDA2020 if k == 17 else ""), places)
    geod = Geod(ellipsoid)
    assert r.position_difference_m == tuple(pytest.approx(geod.inv(*p, *q)[2], abs=2e-6) for p, q in zip(first, second))
    assert r.distance_difference_m[0] == pytest.approx(geod.inv(*first[0], *first[1])[2] - geod.inv(*second[0], *second[1])[2], abs=2e-6)
    g = r.groups[0]
    assert (len(r.groups), g.kind, g.allowance_m, r.position_reason, r.distance_reason) == (1, "computed with the grid", 0.00005, (None, None), (None,))
    sha = hashlib.sha256((GRID_DIR / file).read_bytes()).hexdigest()
    assert g.relative_to.grids == (GridRead(file, sha),) and g.relative_to.operation in {o.name for o in (g.alternative, g.way_gives) if o}


@pytest.mark.parametrize("target", ["OGC:CRS84", 3857, 32631, 32632, "+proj=utm +zone=31 +datum=WGS84 +units=us-ft", "+proj=utm +zone=31 +datum=WGS84 +units=km", "ESRI:54034"])
def test_the_metres_do_not_depend_on_the_units_of_the_target(target, only_grids):
    """One metre is 1.58 units of Web Mercator in Belgium, and 3.28 of a system in feet. The difference is the same in all of them."""
    only_grids(BE)
    r = check(31370, target, [at(31370, 4.4, 50.9), at(31370, *east(31370, 4.4, 50.9))])
    assert (r.position_difference_m[0], *r.distance_difference_m) == pytest.approx(METRES[3][:2], abs=2e-6)


def test_a_target_in_grads_from_paris(only_grids):
    only_grids(FR)
    r, s = (check(4326, target, [(2.3, 48.8), east(4326, 2.3, 48.8)]) for target in (4807, 27572))
    assert r.status == s.status == "grid_to_related_system" and 1.3 < r.position_difference_m[0] < 1.4
    assert (*r.position_difference_m, *r.distance_difference_m) == pytest.approx((*s.position_difference_m, *s.distance_difference_m), abs=2e-6)


def test_across_the_180th_meridian(only_grids, monkeypatch):
    """The Aleutians. The default is made a coarse operation here, so that there is something to compare; the two results lie on
    different sides of the meridian for some of the points, and metres apart all the same."""
    only_grids("us_noaa_alaska.tif")
    real = Transformer.from_crs
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        coarse = [t for t in TransformerGroup(4267, 4326, always_xy=True, area_of_interest=AreaOfInterest(178.0, 51.0, 179.0, 52.0)).transformers
                  if not any(s.grids for s in t.operations or ()) and not any(s.has_ballpark_transformation for s in t.operations or ())][0]
    monkeypatch.setattr(pyproj.Transformer, "from_crs", staticmethod(lambda a, b, *args, **options: coarse if options == {"always_xy": True} and CRS(b).to_epsg() == 4326
                                                                     and CRS(a).to_epsg() == 4267 else real(a, b, *args, **options)))
    lon = np.linspace(179.995, 180.005, 41)
    points = np.column_stack([(lon + 180) % 360 - 180, np.full(41, 51.9)])
    r = check(4267, 4326, points)
    x = np.array([coarse.transform(*p)[0] for p in points])
    assert r.status == "better_installed" and (x > 0).any() and (x < 0).any()
    assert all(1.0 < v < 60.0 for v in r.position_difference_m) and np.ptp(r.position_difference_m) < 0.1 and all(abs(v) < 0.1 for v in r.distance_difference_m)


def test_a_ballpark_operation_against_a_way_without_a_grid(only_grids):
    """The only number without a grid file. At Melbourne it is 204.86 m."""
    only_grids()
    x, y = at(20255, 144.96, -37.81)
    r = check(20255, 7855, (x, y), tolerance=5)
    g = r.groups[0]
    assert g.ballpark and g.kind == "computed without a grid" and g.relative_to == RelativeTo("AGD66 to GDA94 (4) + GDA94 to GDA2020 (1)", 1.01, ())
    via = Transformer.from_crs(4283, 7855, always_xy=True).transform(*Transformer.from_crs(20255, 4283, always_xy=True).transform(x, y))
    back = Transformer.from_crs(7855, 7844, always_xy=True)
    apart = Geod(GRS80).inv(*back.transform(*Transformer.from_crs(20255, 7855, always_xy=True).transform(x, y)), *back.transform(*via))[2]
    assert r.position_difference_m == (pytest.approx(apart, abs=2e-6),) == (pytest.approx(204.859, abs=1e-3),)
    assert (r.position_verdict, r.distance_verdict, r.distance_difference_m) == ("beyond", "not shown", ())
    assert "The results of the operation in use and of the way above lie 204.859 m apart at this point. For the tolerance of 5 m: position beyond; distance not shown, because it takes two neighbouring points of one group." in g.message


def test_a_ballpark_operation_against_a_way_with_a_grid_that_is_here(only_grids):
    """NAD83(CSRS)v4 to NAD27 in British Columbia. The grid for the pair is missing; the way goes through another one, which is here, and through ITRF2000: it has a number only with a date."""
    only_grids(CANADA)
    asks, r = (check(8246, 4267, [(-122.0, 54.0), (-122.0, 54.01)], epoch=epoch) for epoch in (None, 2027))
    g = r.groups[0]
    assert asks.groups[0].way_gives == g.way_gives and asks.groups[0].kind is None and asks.position_difference_m == (None, None)
    assert g.ballpark and len(g.way) == 2 and g.kind == "computed with the grid" and [f.name for f in g.relative_to.grids] == [CANADA] == [f.name for f in g.way_gives.grids]
    (a, b), out = [(-122.0, 54.0), (-122.0, 54.01)], []
    for p in (a, b):
        q = run_way(g, *p, tt=2027)[0]
        out.append(Geod("+ellps=clrk66").inv(*p, *q)[2])         # ballpark: longitude and latitude stay as they are
    assert r.position_difference_m == tuple(pytest.approx(v, abs=2e-6) for v in out) and 50 < out[0] < 150


def test_where_there_is_no_number_there_is_a_reason(only_grids):
    only_grids()
    fetch = lambda name: f"No number without the grid {name}: fetch it with `pyproj sync --file {name}`, or switch on PROJ's network (PROJ_NETWORK=ON)."
    nothing = "For this place PROJ lists no operation with a grid to compare with."
    want = {1: fetch(BE), 3: fetch(BE), 10: fetch(CH), 19: fetch(G2020), 21: nothing, 22: nothing,
            20: "PROJ applies no datum transformation between these two systems, so there is no other route to compare with."}
    for k, why in want.items():
        lon, lat, a, b, *_ = ROWS[k]
        r = check(a, b, [at(a, lon, lat)] * 2, tolerance=0.05)
        g = r.groups[0]
        assert (r.position_difference_m, r.distance_difference_m, r.position_reason, r.distance_reason) == ((None, None), (None,), (why, why), (why,)), k
        assert (g.kind, g.relative_to, g.allowance_m) == (None, None, None), k
        assert {r.position_verdict, r.distance_verdict, g.position_verdict, g.distance_verdict} == {"not shown"}, k
        assert "For the tolerance of 0.05 m: " in g.message and "no number in metres here" not in g.message, k
    r = check(3004, 7792, at(3004, 12.5, 41.9))                  # a file without an address: the network is no second way to it
    assert r.position_reason[0].startswith("No number without the grid ") and r.position_reason[0].endswith(": PROJ gives no address for it.")


def test_a_grid_in_use_is_not_a_difference_of_zero(only_grids):
    only_grids(BE)
    r = check(31370, 3812, [at(31370, 4.4, 50.9)] * 2, tolerance=0.05)
    assert r.status == "grid_used" and r.position_difference_m == (None, None) and r.distance_difference_m == (None,) and r.groups[0].kind is None
    assert set(r.position_reason + r.distance_reason) == {"The operation in use already uses the grid, so there is nothing to compare it with."}
    assert (r.position_verdict, r.distance_verdict) == ("not shown", "not shown")


def test_where_the_file_has_no_value_that_is_the_reason(only_grids):
    """NAD27 to NAD83 in Montana: the box of the Canadian operation reaches south to 40 N, its file does not."""
    only_grids(CANADA)
    asker = _check._Asker(CRS(4267), CRS(4269), np.array([[-111.5, 45.26]]))
    gap = next(c for c in asker.listed((-111.501, 45.259, -111.499, 45.261)) if [f.name for f in c.op.grids] == [CANADA] and c.op.usable)
    route = _check._route(asker, gap.op, _check._Verdict("no_grid_known", gap=gap), None, False)
    assert route.none == f"The grid {CANADA} gives no value here."


def test_neighbours_in_different_groups_have_no_distance(only_grids):
    only_grids(BE)
    points = [at(31370, 4.4, 50.9), at(31370, 5.0, 50.5), at(31370, 12.0, 42.0), at(31370, 3.2, 51.1), at(31370, 3.3, 51.1), (float("nan"), 1.0)]
    r = check(31370, 4326, points, tolerance=0.2)
    assert [g.points for g in r.groups] == [(0, 1, 3, 4), (2,), (5,)] and r.groups[0].kind and not r.groups[1].kind and not r.groups[2].kind
    assert [v is not None for v in r.position_difference_m] == [True, True, False, True, True, False] == [why is None for why in r.position_reason]
    assert [v is not None for v in r.distance_difference_m] == [True, False, False, True, False] == [why is None for why in r.distance_reason]
    assert set(r.distance_reason[1:3] + r.distance_reason[4:]) == {"The two points are in different groups: the operations compared are not the same at both."}
    assert r.position_reason[5] == "A coordinate is not finite."
    assert (r.position_verdict, r.distance_verdict, r.groups[0].distance_verdict) == ("not shown", "not shown", "within")      # a number is missing among those asked
    assert "4 points" not in str(r) and "point 1 to 2: none. The two points are in different groups" in str(r)


def test_where_projs_inverse_does_not_hold_there_is_no_number(only_grids, monkeypatch):
    """A map projection made for Costa Rica, asked for a place off Angola: there its inverse breaks down. Then the two signs, tried with
    a way back that is spoilt at one of three points: by 0.03 mm for one of the two results, and by 20 km for both. And a projection
    for which PROJ has no way back at all."""
    only_grids()
    r = check(4220, "ESRI:102223", (11.93, -9.4))
    assert r.groups[0].way and r.position_difference_m == (None,) and "does not keep to 0.05 mm here" in r.position_reason[0]
    assert check(4220, 3857, (11.93, -9.4)).position_difference_m == (pytest.approx(354.3164, abs=1e-4),)
    only_grids(BE)
    points = [at(31370, 4.4 + i / 100, 50.9) for i in range(3)]
    good, real = check(31370, 3857, points), _check._Ruler.run
    for spoil in ((3e-5 / 111320, 0.0), (0.18, 0.18)):
        calls = []

        def run(transformer, xy):
            out = real(transformer, xy)
            if "Inverse of Popular Visualisation" in transformer.description:
                out[1, 1] += spoil[len(calls)]
                calls.append(1)
            return out

        monkeypatch.setattr(_check._Ruler, "run", staticmethod(run))
        r = check(31370, 3857, points, tolerance=2.0)
        monkeypatch.undo()
        only_grids(BE)
        assert len(calls) == 2 and r.position_difference_m == (good.position_difference_m[0], None, good.position_difference_m[2]) and r.distance_difference_m == (None, None)
        assert r.position_reason[1] == "PROJ's way from the coordinates of the target system to longitude and latitude and back does not keep to 0.05 mm here."
        assert set(r.distance_reason) == {"There is no number at one of the two points, or at both."}
        assert r.position_verdict == "not shown" and "2 of these 3 points" in r.groups[0].message and "position not shown, because a number is missing" in r.groups[0].message
    r = check(31370, "ESRI:54076", points)
    assert r.status == "grid_to_related_system" and r.position_difference_m == (None,) * 3 and r.groups[0].kind is None
    assert set(r.position_reason) == {"PROJ has no way back from the coordinates of the target system to longitude and latitude."}


def test_above_a_thousand_points(only_grids):
    only_grids(BE)
    rng = np.random.default_rng(4)
    p = np.column_stack(at(31370, rng.uniform(3.4, 5.6, 1200), rng.uniform(50.5, 51.0, 1200)))
    r = check(31370, 4326, p, tolerance=2.0)
    asked = {i for g in r.groups for i in g.points}
    assert len(asked) == 1000 and [v is not None for v in r.position_difference_m] == [i in asked for i in range(1200)]
    assert {r.position_reason[i] for i in set(range(1200)) - asked} == {"This point was not asked: check asks at most 1,000 points."}
    assert r.distance_difference_m == (None,) * 1199 and set(r.distance_reason) == {"No distances for more than 1,000 points: the points asked are then not neighbours. Ask at most 1,000."}
    assert (r.position_verdict, r.distance_verdict) == ("within", "not shown") and r.note.endswith("the result says nothing about the others, and has no number for them.")
    assert "For the tolerance of 2 m: position within, at every point asked; distance not shown, because there are no distances for more than 1,000 points." in r.groups[0].message
    assert "for the 1,000 points asked: position within, distance not shown" in str(r)
    few = sorted(asked)[:5]
    assert check(31370, 4326, p[few]).position_difference_m == tuple(r.position_difference_m[i] for i in few)
    whole = check(31370, 4326, p[:1000])
    assert None not in whole.position_difference_m and None not in whole.distance_difference_m and len(whole.distance_difference_m) == 999


# ------------------------------------------------------------------------------------------------------ the verdicts
def test_the_edges_of_the_verdicts(only_grids):
    """The allowance is added for "within" and taken off for "beyond"; between the two nothing is shown."""
    only_grids(G2020)
    points = [at(28355, 144.96, -37.81), at(28355, *east(28355, 144.96, -37.81))]
    r = check(28355, 7855, points)
    assert (r.tolerance_m, r.position_verdict, r.distance_verdict, r.groups[0].position_verdict) == (None, None, None, None)
    a, tiny = 0.00005, 1e-7
    d, e = r.position_difference_m[0], abs(r.distance_difference_m[0])
    for value, ask in ((d, lambda t: check(28355, 7855, points[0], tolerance=t).position_verdict), (e, lambda t: check(28355, 7855, points, tolerance=t).distance_verdict)):
        assert [ask(t) for t in (value + a + tiny, value + a - tiny, value - a + tiny, value - a - tiny)] == ["within", "not shown", "not shown", "beyond"]
    assert "position not shown, because a difference is closer to it than the allowance" in check(28355, 7855, points[0], tolerance=d).groups[0].message


def test_one_verdict_for_several_points(only_grids):
    """"beyond" as soon as it holds for one of them, "within" only if it holds for all."""
    only_grids(BE)
    points = [at(31370, 4.4, 50.9), at(31370, 5.0, 50.5), at(31370, 3.2, 51.1)]
    size = np.abs(check(31370, 4326, points).distance_difference_m)
    r = check(31370, 4326, points, tolerance=float(size.mean()))
    assert r.distance_verdict == "beyond" == r.groups[0].distance_verdict and "distance beyond, for 1 of the 2 pairs of neighbours" in r.groups[0].message
    r = check(31370, 4326, points, tolerance=float(size.max()) + 0.05)
    assert r.distance_verdict == "within" and "distance within, for every pair of neighbours" in r.groups[0].message
    judge = _check._judge
    nan, none = float("nan"), np.zeros(3)
    assert judge(np.array([0.1, nan, 0.3]), none, 0.2) == "beyond" and judge(np.array([0.1, nan, 0.1]), none, 0.2) == "not shown" and judge(np.array([0.1, 0.0, -0.1]), none, 0.2) == "within"
    assert judge(np.array([]), np.array([]), 0.2) == "not shown" and judge(np.array([nan]), np.zeros(1), 0.2) == "not shown" and judge(np.array([0.1]), np.zeros(1), None) is None


def test_the_verdicts_between_wgs_84_and_etrs89(only_grids):
    """How much the two systems can differ is added to the allowance: 1.3 m for a position, 0.1 mm per km for a distance. The number and
    the allowance beside it stay as they are."""
    only_grids(FR)
    paris = at(27572, 2.3, 48.8)
    r = check(27572, 4326, paris)
    d, more = r.position_difference_m[0], 1.3 + 0.00005
    assert 1.357 < d < 1.359 and r.groups[0].allowance_m == 0.00005
    verdict = lambda t: check(27572, 4326, paris, tolerance=t).position_verdict
    assert [verdict(t) for t in (d + more + 1e-6, d + more - 1e-6, 1.4, 1.0, 0.5, d - more + 1e-6, d - more - 1e-6)] == ["within"] + ["not shown"] * 5 + ["beyond"]
    message = check(27572, 4326, paris, tolerance=1.0).groups[0].message
    assert "position not shown, because a difference is closer to it than the two systems can differ;" in message
    assert message.count("The verdicts allow for how much the two systems can differ: up to 1.3 m in a position, and 0.1 mm per km in a distance.") == 1
    assert "how much the two systems can differ" not in check(27572, 4326, paris).groups[0].message                       # no tolerance, no verdict
    far = [at(27572, 0.0, 47.0), at(27572, 5.0, 47.0)]
    d = abs(check(27572, 4326, far).distance_difference_m[0])
    length = Geod(NTF).inv(0.0, 47.0, 5.0, 47.0)[2]
    more = 0.00005 + 1e-7 * length
    assert 370_000 < length < 390_000 and d > 1.5 * more
    verdict = lambda t: check(27572, 4326, far, tolerance=t).distance_verdict
    assert [verdict(t) for t in (d + 1.01 * more, d + 0.99 * more, d - 0.99 * more, d - 1.01 * more)] == ["within", "not shown", "not shown", "beyond"]


@pytest.mark.parametrize("tolerance", [0, -0.1, float("nan"), float("inf")])
def test_a_tolerance_that_is_none(tolerance):
    with pytest.raises(ValueError, match="tolerance must be a positive number of metres"):
        check(31370, 4326, (152287, 176569), tolerance=tolerance)


# ------------------------------------------------------------------ the tolerance, where there is no number in metres
UNSTATED = "+proj=longlat +ellps=intl +towgs84=-106.8686,52.2978,-103.7239,-0.3366,0.457,-1.8422,-1.2747"
ESTIMATE = " A stated accuracy is an estimate, not a bound."


def last(r):
    """The last line about the tolerance, as the command line prints it."""
    [line] = [line for line in str(r).splitlines() if line.startswith("tolerance ")]
    return line.split(" asked: ")[1]


@pytest.mark.parametrize("a, b, lon, lat, files, tolerance, message, line", [
    (3812, 25831, 4.4, 50.9, [], 0.05, "a change of projection alone is exact by definition, apart from rounding.", "a change of projection alone, exact apart from rounding"),
    (3812, 25831, 12.0, 42.0, [], 0.05, "a change of projection alone is exact by definition, apart from rounding.", "a change of projection alone, exact apart from rounding"),
    (UNSTATED, 4326, 4.4, 50.9, [], 2, "the operation in use has no stated accuracy to set against it.", "the operation in use has no stated accuracy"),
    (31370, 3812, 12.0, 42.0, [], 0.5, "the stated accuracy does not hold at this point.", "the stated accuracy does not hold there"),
    (4312, 4258, *EMPTY["Rosenheim"], [AT], 0.5, "the stated accuracy does not hold at this point.", "the stated accuracy does not hold there"),
    (31370, 3812, 4.4, 50.9, [], 0.05, "the operation in use is stated at 0.2 m, which is more. The one with the missing grid is stated at 0.01 m, which is within it." + ESTIMATE,
     "the operation in use is stated at 0.2 m, more than that; the one with the missing grid at 0.01 m, within it; an estimate, not a bound"),
    (31370, 3812, 4.4, 50.9, [], 0.005, "the operation in use is stated at 0.2 m, which is more. The one with the missing grid is stated at 0.01 m, which is more." + ESTIMATE,
     "the operation in use is stated at 0.2 m, more than that; the one with the missing grid at 0.01 m, more than that; an estimate, not a bound"),
    (31370, 3812, 4.4, 50.9, [BE], 0.05, "the operation in use is stated at 0.01 m, which is within it." + ESTIMATE, "the operation in use is stated at 0.01 m, within it; an estimate, not a bound"),
    (31370, 4326, 4.4, 50.9, [], 0.05, "the operation in use is stated at 1 m, which is more." + ESTIMATE, "the operation in use is stated at 1 m, more than that; an estimate, not a bound"),
    (28355, 7855, 144.96, -37.81, [], 0.05, "the operation in use is stated at 0.01 m, which is within it." + ESTIMATE, "the operation in use is stated at 0.01 m, within it; an estimate, not a bound")],
    ids=["projection", "projection, outside the area", "nothing stated", "outside the area", "no value in the grid", "grid missing", "grid missing, neither within", "grid used", "related system", "other scope"])
def test_the_stated_accuracy_against_the_tolerance(a, b, lon, lat, files, tolerance, message, line, only_grids):
    """Where a group has no number in metres. The verdicts stay "not shown"; a grid is spoken of only where it is missing, not where it leads to another
    system or has another scope."""
    only_grids(*files)
    p = at(a, lon, lat)
    r, plain = check(a, b, p, tolerance), check(a, b, p)
    assert r.groups[0].message == f"{plain.groups[0].message} For the tolerance of {tolerance:g} m: {message}"
    assert (r.position_verdict, r.distance_verdict) == ("not shown", "not shown") and last(r) == line
    many = check(a, b, [p] * 3, tolerance)                       # and for more points than one
    assert many.groups[0].message.endswith(message.replace("this point", "these points")) and last(many) == line


def test_equal_counts_as_within(only_grids):
    """The stated accuracy is 0.2 m; a tolerance that comes out of a sum is taken with six decimals, as a stated accuracy is."""
    only_grids()
    p = at(31370, 4.4, 50.9)
    say = lambda t: check(31370, 3812, p, t).groups[0].message.partition("the operation in use is stated at 0.2 m, which is ")[2].split(".")[0]
    assert 0.3 - 0.1 < 0.2 and [say(t) for t in (0.2, 0.3 - 0.1, 0.200001, 0.199999, 0.1)] == ["within it", "within it", "within it", "more", "more"]


def test_the_way_against_the_tolerance(only_grids):
    """Near Melbourne the default is 205 m off, and beyond any such tolerance. The way check names is stated at 1.01 m: that is said as well."""
    only_grids()
    p, estimate = at(20255, 144.96, -37.81), "; that is an estimate, not a bound."
    for tolerance, size, short in ((2, "within the tolerance", "within it"), (1.01, "within the tolerance", "within it"), (1, "more than the tolerance", "more than that")):
        r = check(20255, 7855, p, tolerance)
        assert r.groups[0].message.endswith(f" and not whether coordinates are right on the ground. The way above is stated at 1.01 m, which is {size}{estimate}")
        assert last(r) == f"position beyond, distance not shown; the way above is stated at 1.01 m, {short}; an estimate, not a bound"
    # where PROJ's inverse does not hold there is no number, and a way all the same
    r = check(4220, "ESRI:102223", (11.93, -9.4), 100)
    [g] = r.groups
    assert g.kind is None and f" For the tolerance of 100 m: the operation in use has no stated accuracy to set against it. The way above is stated at {g.way_gives.accuracy_m:g} m, which is within the tolerance{estimate}" in g.message
    assert last(r) == f"the operation in use has no stated accuracy; the way above is stated at {g.way_gives.accuracy_m:g} m, within it; an estimate, not a bound"
    # a way through an operation without a stated accuracy, and a better operation that is no ballpark one's way
    unstated = dataclasses.replace(g, way_gives=dataclasses.replace(g.way_gives, accuracy_m=None))
    assert [_check._way_against(unstated, 100, short) for short in ("", "_short")] == [["the way above has no stated accuracy to set against the tolerance"], ["the way above has no stated accuracy"]]
    assert _check._way_against(dataclasses.replace(g, ballpark=False), 100) == []


def test_a_ballpark_operation_has_no_stated_accuracy(only_grids):
    """PROJ 9.5.1 writes 0 m for a few of them, from Makassar (Jakarta) to MGI for one. That is no accuracy to go by."""
    only_grids()
    r = check(4804, 9271, (119.93126, -2.24917), 300)
    said = "For the tolerance of 300 m: the operation in use has no stated accuracy to set against it."
    assert r.groups[0].ballpark and said in r.groups[0].message and last(r) == "the operation in use has no stated accuracy"
    g = dataclasses.replace(r.groups[0], operation=dataclasses.replace(r.groups[0].operation, accuracy_m=0.0))
    assert _check._stated_against(g, 300) == ["the operation in use has no stated accuracy to set against it"]


def test_the_last_line_where_the_groups_differ(only_grids):
    """It points to them. Where all of them say the same, it says that; where one has a verdict other than "not shown", the verdicts for all points come first;
    and a group that is undetermined keeps its old words."""
    only_grids()
    here, there, nan = at(31370, 4.4, 50.9), at(31370, 12.0, 42.0), (math.nan, 1)
    see = "see what each group says of it"
    assert [last(check(31370, 3812, p, 0.05)) for p in ([here, there], [here, nan])] == [see] * 2
    r = check(31370, 3812, [here, nan], 0.05)
    assert r.groups[1].message == "A coordinate is not finite. For the tolerance of 0.05 m: position and distance not shown, because there is no number in metres here."
    assert last(check(31370, 3812, nan, 0.05)) == "position not shown, distance not shown"
    melbourne = [at(20255, 144.96, -37.81), at(20255, 144.97, -37.81)]
    assert last(check(20255, 7855, [*melbourne, nan], 2)) == "position beyond, distance not shown; " + see
    [one, two] = check(20255, 7855, [melbourne[0], at(20255, 147.33, -42.88)], 2).groups     # Hobart: another area of interest, or another operation in between
    assert (one.position_verdict, two.position_verdict) == ("beyond", "beyond") and one.message != two.message


def test_the_document_has_the_sentences_on_the_tolerance(only_grids):
    """Both sentences for Brussels under "How many metres" in docs/USE.md, without the grid and with it, and the figures for Melbourne."""
    use = section((ROOT / "docs" / "USE.md").read_text(encoding="utf-8"), "### How many metres")
    quoted = [line[2:] for line in use.splitlines() if line.startswith("> For the tolerance of")]
    only_grids()
    said = [check(31370, 3812, (152287, 176569), 0.05).groups[0].message]
    if have_grid(BE):
        only_grids(BE)
        said.append(check(31370, 3812, (152287, 176569), 0.05).groups[0].message)
        only_grids()
    assert len(quoted) == 2 and all(s.endswith(" " + q) for s, q in zip(said, quoted))
    r = check(20255, 7855, (320422, 5813290), 2)
    assert r.position_verdict == "beyond" and "The way above is stated at 1.01 m, which is within the tolerance" in r.groups[0].message
    assert 'the position is "beyond" a tolerance of 2 m, while the way `check` names is stated at 1.01 m, which is within it' in use


def test_a_system_without_a_way_back_against_itself(only_grids):
    """PROJ has only the way there for some projections, Wagner VII for one. To another system it then makes no Transformer; to itself it does."""
    only_grids()
    r = check("ESRI:54076", "ESRI:54076", [(1000, 1000), (2000, 1000)])
    assert (r.status, r.reason, r.groups[0].advice) == ("undetermined", "PROJ has no way back from the coordinates of ESRI:54076 to longitude and latitude", "none")
    assert r.groups[0].points == (0, 1) and r.groups[0].message == r.reason + "." == r.position_reason[0]


def test_the_result_as_data(only_grids):
    only_grids(BE)
    r = check(31370, 4326, [at(31370, 4.4 + i / 100, 50.9) for i in range(8)], tolerance=0.02)
    d = json.loads(json.dumps(r.as_dict()))
    assert tuple(d["position_difference_m"]) == r.position_difference_m and tuple(d["distance_difference_m"]) == r.distance_difference_m
    assert len(d["position_reason"]) == 8 and len(d["distance_reason"]) == 7 and d["tolerance_m"] == 0.02
    assert d["groups"][0]["relative_to"]["grids"][0]["sha256"] == r.groups[0].relative_to.grids[0].sha256
    d = r.as_dict(most_points=3)
    assert [len(d[k]) for k in ("position_difference_m", "position_reason", "distance_difference_m", "distance_reason")] == [3] * 4 and d["points_given"] == 8
    text = str(r)
    assert "  difference   " in text and "computed with the grid; allowance 0.05 mm" in text and "SHA-256 " + r.groups[0].relative_to.grids[0].sha256 in text
    assert "distances, the operation in use minus the other route, from each point to the next:" in text
    assert "tolerance 0.02 m, for the 8 points asked: position not shown, distance " + r.distance_verdict in text


def test_the_example_in_the_document(only_grids):
    """The Python under "How many metres" in docs/USE.md is run, and the figures in its comments are compared."""
    only_grids(BE)
    text = section((ROOT / "docs" / "USE.md").read_text(encoding="utf-8"), "## Which operation do I get")
    code = text[text.index("### How many metres"):].split("```python\n")[1].split("```")[0]
    names = {"check": check}
    exec(code, names)
    said = {line.split("#")[0].strip(): line.split("#", 1)[1].strip() for line in code.splitlines() if line.startswith("r.")}
    assert ast.literal_eval(said["r.position_difference_m"].split(":")[0]) == pytest.approx(names["r"].position_difference_m, abs=2e-6)
    assert ast.literal_eval(said["r.distance_difference_m"].split(":")[0]) == pytest.approx(names["r"].distance_difference_m, abs=2e-6)
    assert [ast.literal_eval(said[f"r.{k}_verdict"]) for k in ("position", "distance")] == [names["r"].position_verdict, names["r"].distance_verdict] == ["not shown", "within"]


# ------------------------------------------------------------------------------------------------------- in words
def test_the_message_for_belgium_to_wgs_84(only_grids):
    """Word for word. It names the grid operation and does not call the grid national: check cannot know whether one is. The metres
    compare two routes, and the message says which two, on what ground, and what the number is not."""
    diagnosis = ("PROJ uses BD72 to WGS 84 (3), an operation EPSG registers from BD72 to WGS 84, stated at 1 m. For this place EPSG registers no operation with "
                 "a grid to WGS 84. A grid operation, BD72 to ETRS89 (3), leads to ETRS89 (EPSG:4258), stated at 0.01 m. WGS 84 and ETRS89 are two systems; EPSG "
                 "states that they coincide to within 1 m. To use the grid, transform to EPSG:4258.")
    metres = (" Two routes are compared, with the two systems taken as equal, as EPSG:1149 does at a stated accuracy of 1 m: to WGS 84 with BD72 to WGS 84 (3), "
              "and to ETRS89 with BD72 to ETRS89 (3) and the grid be_ign_bd72lb72_etrs89lb08.tif. Their results lie 0.143 m apart at this point. That is not the "
              "distance to a true WGS 84 position.")
    only_grids()
    assert one(31370, 4326, 4.4, 50.9).message == (diagnosis + " The file of BD72 to ETRS89 (3), be_ign_bd72lb72_etrs89lb08.tif, is not installed here; "
                                                   "`pyproj sync --file be_ign_bd72lb72_etrs89lb08.tif` fetches it (start Python again after that). " + AGAIN)
    only_grids(BE)
    assert one(31370, 4326, 4.4, 50.9).message == diagnosis + metres
    points = [at(31370, 4.4, 50.9), at(31370, *east(4313, 4.4, 50.9))]
    assert check(31370, 4326, points, tolerance=0.05).groups[0].message == diagnosis + metres.replace("0.143 m apart at this point", "0.143 m apart at the first point and 0.155 m at the second") + (
        " The distance between the two points is 15.0 mm shorter by the operation in use. For the tolerance of 0.05 m: position not shown, because a difference is closer to it "
        "than the two systems can differ; distance within. The verdicts allow for how much the two systems can differ: up to 1.3 m in a position, and 0.1 mm per km in a "
        "distance. This says how far two routes lie apart, and not whether coordinates are right on the ground.")


def test_scopes_are_given_and_nothing_is_recommended(only_grids):
    only_grids()
    g = one(28355, 7855, 144.96, -37.81)
    assert g.operation.codes == ("EPSG:8048",) and g.alternative.codes == ("EPSG:8447",)     # of two grid operations at 0.05 m, the one with another scope
    assert g.operation.scope in g.message and g.alternative.scope in g.message and "0.01 m" in g.message and "0.05 m" in g.message
    assert "depends on where the coordinates come from" in g.message
    g = one(21781, 4326, 7.4, 46.9)                            # one scope for both: it does not tell them apart, and the message says so
    assert g.operation.scope == g.alternative.scope and g.message.count(g.operation.scope) == 1 and "Neither the scope nor the stated accuracy" in g.message


def test_the_area_of_use_is_said_to_be_whose_it_is(only_grids):
    """Just west of the box around the Capital Territory PROJ still takes the operation made for it. Two operations are named before."""
    only_grids(A66)
    g = check(20255, 7855, at(20255, 148.7482, -35.3455)).groups[0]
    if not BEFORE_9_8:                                         # PROJ 9.5.1 lists no other operation here
        assert (g.status, g.outside_area, g.operation.codes) == ("grid_alternative", True, ("EPSG:9185",)) and g.kind == "computed with the grid"
        assert "The area of use of AGD66 to GDA2020 (1) (Australia - Australian Capital Territory) does not hold this point." in g.message and " Its area" not in g.message


def test_a_latitude_beyond_the_pole(only_grids, monkeypatch):
    """Longitude and latitude swapped, for a place in the USA. The box check asks PROJ with has to keep its north above its south:
    with another one PROJ's list of systems can end the whole process."""
    import pyproj.database
    from gridbound._check import _box
    boxes, real = [], pyproj.database.query_crs_info

    def spy(*a, area_of_interest, **k):
        boxes.append((area_of_interest.west_lon_degree, area_of_interest.south_lat_degree, area_of_interest.east_lon_degree, area_of_interest.north_lat_degree))
        assert boxes[-1][0] <= boxes[-1][2] and boxes[-1][1] <= boxes[-1][3], boxes[-1]
        return real(*a, area_of_interest=area_of_interest, **k)

    monkeypatch.setattr(pyproj.database, "query_crs_info", spy)
    only_grids()
    for x, y in ((40.0, -100.0), (-37.8, 145.0), (40.0, -90.0005), (40.0, 1e6)):
        r = check(4267, 4269, (x, y))
        assert r.status != "undetermined" and r.groups[0].ballpark and r.groups[0].advice == "avoid_ballpark", (x, y)
    assert len(boxes) == 4
    for lat in ([-100.0], [100.0, 120.0], [-100.0, 40.0], [-1e9, 1e9], [90.0], [-90.0], [89.9999]):
        west, south, east, north = _box([40.0] * len(lat), lat)
        assert west < east and -90 <= south < north <= 90, lat


def test_a_latitude_beyond_the_pole_does_not_end_the_process():
    """Asked in a process of its own, for what counts here is how that process ends: the swapped point, one among good points,
    and a latitude just beyond the pole."""
    for points in ("(40, -100)", "[(-100, 40), (40, -100), (-90, 35)]", "(-100, 91)"):
        r = subprocess.run([sys.executable, "-c", f"from gridbound import check\nprint(check(4267, 4269, {points}).status)"], capture_output=True, text=True)
        assert r.returncode == 0 and r.stdout.strip(), (points, r.returncode, r.stderr[-300:])


LOOK = "The coordinates or the system may not be what you think: look at the order of x and y, the units, and the code of the system."
OFFSET = "PROJ uses a ballpark operation here, Ballpark geographic offset from {} to {}: it treats the two datums as one and has no stated accuracy. check found no other way in this version of PROJ."


def test_a_point_outside_the_area_of_the_source_system(only_grids):
    """Longitude and latitude swapped, or metres for degrees. Where a ballpark operation has no other way, and where PROJ gives no
    coordinates, the message says where the point lies and what to look at. Word for word, but for the long name of an area."""
    only_grids()
    america = r"NAD27 \(North and central America: Antigua and Barbuda - onshore\. .{10,80} \.\.\.\)"
    for a, b, p, before, system, where in (
            (4267, 4269, (40, -100), OFFSET.format("NAD27", "NAD83"), america, "longitude 40, latitude -100"),
            (4267, 4269, (40, -85), OFFSET.format("NAD27", "NAD83"), america, "longitude 40, latitude -85"),
            (4267, 4269, (500000, 4400000), OFFSET.format("NAD27", "NAD83"), america, "longitude 500000, latitude 4400000"),
            (4326, 3857, (40, -100), "PROJ gives no coordinates at this point.", r"WGS 84 \(World\)", "longitude 40, latitude -100"),
            (4267, 4269, (100.25, 0.00002), OFFSET.format("NAD27", "NAD83"), america, "longitude 100\\.25, latitude 0")):
        [g] = check(a, b, p).groups
        assert g.message.startswith(before) and re.fullmatch(rf" This point lies outside the area of use of {system}: it is at {where}\. {re.escape(LOOK)}", g.message[len(before):]), (a, b, p, g.message)
        assert g.advice == ("avoid_ballpark" if g.ballpark else "check_points")
    [g] = check(4313, 4258, (50.85, 4.35)).groups              # here the operation's own area says it already, and says it once
    assert g.advice == "check_points" and g.message.count(LOOK) == 1 and "BD72 (" not in g.message


def test_only_the_points_outside_that_area_are_meant(only_grids):
    """In the unit of the source system: EPSG:4807 counts in grads from Paris, so that a latitude of 54 is in France and 101 beyond the
    pole. A group can hold points on both sides, and a system can have no area at all."""
    only_grids()
    say = lambda a, b, p: check(a, b, p).groups[0].message.partition(" in this version of PROJ.")[2]
    assert say(4807, 4269, (0.5, 54.0)) == say(4807, 4269, [(0.5, 54.0), (0.4, 53.0)]) == ""
    assert say(4807, 4269, (2, 95)) == f" This point lies outside the area of use of NTF (Paris) (France - onshore - mainland and Corsica): it is at longitude 4.1372, latitude 85.5. {LOOK}"
    assert "latitude 90.9. " in say(4807, 4269, (2, 101))
    assert say(4807, 4269, [(0.5, 54.0), (54.0, 0.5), (0.4, 53.0)]).startswith(" 1 of these 3 points lies outside the area of use of NTF (Paris) (France - onshore - mainland and Corsica): it is at longitude 50.937, latitude 0.45. ")
    assert say(4807, 4269, [(0.5, 54.0), (54.0, 0.5), (53.0, 0.4)]).startswith(" 2 of these 3 points lie outside the area of use of NTF (Paris)") and "): the first is at longitude 50.937, " in say(4807, 4269, [(0.5, 54.0), (54.0, 0.5), (53.0, 0.4)])
    assert say(4807, 4269, [(54.0, 0.5), (53.0, 0.4)]).startswith(" These points lie outside the area of use of NTF (Paris)")
    assert say("+proj=longlat +ellps=intl +type=crs", 4326, (40, -100)) == ""
    behind = check(4326, "+proj=ortho +lat_0=50 +lon_0=4 +type=crs", [(-170, -40), (40, -100)]).groups[0]        # the other side of the globe, and a latitude there is not
    assert behind.message.startswith("PROJ gives no coordinates at these points. 1 of these 2 points lies outside the area of use of WGS 84 (World): it is at longitude 40, latitude -100. ")


GLOBE = "+proj=ortho +lat_0=50 +lon_0=4 +type=crs"           # the globe seen from above Belgium: the far side is not on it. No area of use
SITE = 'LOCAL_CS["a site",UNIT["metre",1]]'                 # no geographic system under it


@pytest.mark.parametrize("a, b, points, message", [
    (4326, 3857, (40, -100), "PROJ gives no coordinates at this point. This point lies outside the area of use of WGS 84 (World): it is at longitude 40, latitude -100. " + LOOK),
    (4326, GLOBE, [(-170, -40), (40, -100)], "PROJ gives no coordinates at these points. 1 of these 2 points lies outside the area of use of WGS 84 (World): it is at longitude 40, latitude -100. " + LOOK),
    (32631, 4326, (500000000, 5600000000), "The longitude and latitude of this point cannot be worked out. " + LOOK),
    (GLOBE, 4326, [(1e7, 1e7), (-1e7, 1e7)], "The longitude and latitude of these points cannot be worked out. " + LOOK),
    (31370, 3812, (math.nan, 1), "A coordinate is not finite."), (31370, 3812, [(1, math.inf), (1, -math.inf)], "A coordinate is not finite.")],
    ids=["outside the area", "one of two outside it", "UTM in millimetres", "beside the globe", "not a number", "infinite"])
def test_the_points_are_the_reason(a, b, points, message, only_grids):
    """Where there is no answer because of the points, the advice is to look at them. The field `reason` has the first sentence only."""
    only_grids()
    r = check(a, b, points)
    assert (r.status, [g.advice for g in r.groups], r.groups[0].message) == ("undetermined", ["check_points"], message)
    assert r.reason + "." == message[:len(r.reason) + 1] == r.position_reason[0] and "undetermined; advice: check_points\n" in str(r)


@pytest.mark.parametrize("a, b, reason", [(4326, GLOBE, "PROJ gives no coordinates at this point"), (SITE, SITE, "The longitude and latitude of these points cannot be worked out")],
                         ids=["the far side of the globe", "no geographic system under it"])
def test_the_points_are_not_the_reason(a, b, reason, only_grids):
    """Where the systems or PROJ are, the advice is none. The other such cases are in test_what_cannot_be_settled_is_said, and with the settings of PROJ."""
    only_grids()
    r = check(a, b, (-170, -40))
    if BEFORE_9_8 and a == SITE:
        reason = "pyproj makes no Transformer between these two systems"
    assert (r.status, r.reason, r.groups[0].advice, r.groups[0].message) == ("undetermined", reason, "none", reason + ".") and "advice" not in str(r)


def test_only_the_message_and_the_advice_change_for_such_a_point(only_grids, monkeypatch):
    """Status, flags, reasons, numbers and verdicts are as they would be without that sentence, with a tolerance too. The advice as well,
    except in a group that has no answer: there it was none."""
    questions = [(4267, 4269, (40, -100)), (4326, 3857, (40, -100)), (4326, 3857, [(4, 50), (40, -100), (0, 91)]), (4267, 4269, [(-100, 40), (40, -100), (-90, 35), (41, -100)]),
                 (4807, 4269, [(0.5, 54.0), (54.0, 0.5)]), (4267, 4269, [(math.nan, 1), (40, -100)]), (32631, 4326, [(500000, 5600000), (500000000, 5600000000)])]
    only_grids()
    with_it = [check(a, b, p, tolerance).as_dict() for a, b, p in questions for tolerance in (None, 1)]
    monkeypatch.setattr(_check, "_with_the_place", lambda asker, g, idx: g)
    without = [check(a, b, p, tolerance).as_dict() for a, b, p in questions for tolerance in (None, 1)]
    for x, y in zip(with_it, without):
        changed = [(g, h) for g, h in zip(x["groups"], y["groups"]) if g["message"] != h["message"]]
        for g, h in changed:
            m, n = g.pop("message"), h.pop("message")
            assert m.startswith(n + " ") and m.endswith(LOOK)
            assert (g.pop("advice"), h.pop("advice")) == (("check_points", "none") if g["status"] == "undetermined" else ("avoid_ballpark", "avoid_ballpark"))
        assert changed and x == y
    assert with_it[2]["reason"] == "PROJ gives no coordinates at this point" and with_it[2]["position_reason"] == ["PROJ gives no coordinates at this point."]


def test_the_command_line_says_it_too(only_grids, capsys):
    only_grids()
    code, out = run(capsys, 4326, 3857, 40, -100)
    assert code == 1 and out.startswith("undetermined; advice: check_points\n")
    assert "This point lies outside the area of use of WGS 84 (World): it is at longitude 40, latitude -100." in out and LOOK in out


def test_the_document_says_what_is_not_noticed(only_grids):
    """A swap that stays inside the area of use: x and y of Lambert 72."""
    only_grids()
    use = section((ROOT / "docs" / "USE.md").read_text(encoding="utf-8"), "## Which operation do I get")
    assert "A swap that stays inside the area is not noticed: (195000, 105000) in Lambert 72 is still in Belgium." in use
    assert "| `check_points` where the points are the reason, `none` where the systems or PROJ are |" in use and "`check(32631, 4326, (500000000, 5600000000))`" in use
    assert LOOK not in check(31370, 4326, (195000, 105000)).groups[0].message and LOOK in check(31370, 4326, (4.35, 50.85)).groups[0].message


FORBIDDEN = re.compile(r"\b(error|errors|wrong|wrongly|bug|bugs|fault|faults|faulty|fails|failed|failure|ignores|ignored|overlooks|overlooked|skips|skipped|"
                       r"silently|shortcoming|shortcomings)\b", re.I)


def section(text, heading):
    """One section of a document, from its heading to the next of the same level."""
    level = heading.split(" ")[0]
    start = text.index("\n" + heading) + 1
    end = re.search(rf"\n{level} ", text[start + len(heading):])
    return text[start:start + len(heading) + end.start()] if end else text[start:]


def test_the_words_about_proj_pyproj_and_epsg(only_grids):
    """WGS 84 and ETRS89 are two systems, and PROJ applies an operation that EPSG registers for the pair it is asked for. No
    message, docstring or document calls that a mistake."""
    from gridbound import _listing, mcp_server
    read = dict(_check.TEXTS)
    read.update({"check": check.__doc__, "module": _check.__doc__, "mcp": mcp_server.check_transformation.__doc__, "instructions": mcp_server.INSTRUCTIONS})
    read.update({"list": mcp_server.list_operations.__doc__, "any pair": _listing.ANY_PAIR, "instead": json.dumps([_listing.nothing_found(31370, 4326), _listing.nothing_found(4326, None)])})
    read.update({c.__name__: c.__doc__ for c in (_check.CheckResult, _check.CheckGroup, _check.CheckOperation, _check.GridFile, _check.GridRead, _check.RelativeTo)})
    read["USE.md"] = section((ROOT / "docs" / "USE.md").read_text(encoding="utf-8"), "## Which operation do I get")
    read["USE.md, the server"] = section((ROOT / "docs" / "USE.md").read_text(encoding="utf-8"), "## The tools of the MCP server")
    for heading in ("## 0.6.0", "## 0.5.0", "## 0.4.1", "## 0.4.0", "## 0.3.1", "## 0.3.0"):
        read[f"CHANGELOG.md, {heading}"] = section((ROOT / "CHANGELOG.md").read_text(encoding="utf-8"), heading)
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    read["README.md"] = readme[:readme.index("distance_bound")]
    only_grids()
    for k, (lon, lat, a, b, *_) in ROWS.items():               # and as they come out, with the names EPSG gives
        read[f"row {k}"] = str(check(a, b, [at(a, lon, lat)] * 2, tolerance=0.01))
    if have_grid(BE):
        only_grids(BE)
        read["Belgium with its grid"] = str(check(31370, 4326, [at(31370, 4.4, 50.9), at(31370, 4.5, 50.9)], tolerance=0.01))
    if have_grid(AT):
        only_grids(AT)
        read["where a grid has no value"] = " ".join(str(check(a, b, [EMPTY["Rosenheim"], BAND], tolerance=0.01)) for a, b in ((4312, 4258), (4312, 4326)))
    assert len(read) > 120
    for name, text in read.items():
        assert not FORBIDDEN.search(text), (name, FORBIDDEN.search(text)[0], text[:200])
    assert "check(" in read["README.md"] and "to_crs" in read["USE.md"] and "### How many metres" in read["USE.md"]


# --------------------------------------------------------------------------------------------- the command line
def run(capsys, *argv):
    code = main(["check", *map(str, argv)])
    return code, capsys.readouterr().out


def test_the_command_line(only_grids, capsys):
    only_grids()
    x, y = at(31370, 4.4, 50.9)
    code, out = run(capsys, 31370, 3812, x, y)
    r = check(31370, 3812, (x, y))
    assert code == 0 and out == f"{r}\n" and out.startswith("grid_missing; advice: install_grid\n") and r.groups[0].message in out and "network off" in out
    code, out = run(capsys, "EPSG:31370", "3812", x, y, *at(31370, 12.0, 42.0), "--json")
    d = json.loads(out)
    assert code == 0 and d["status"] == "mixed" and d == json.loads(json.dumps(check(31370, 3812, [(x, y), at(31370, 12.0, 42.0)]).as_dict()))
    assert [g["points_in_group"] for g in d["groups"]] == [1, 1]
    code, out = run(capsys, 20255, 7855, 320422, 5813290, 321422, 5813290, "--tolerance", 5)
    assert code == 0 and "computed without a grid" in out and "tolerance 5 m, for the 2 points asked: position beyond, distance within" in out
    code, out = run(capsys, 20255, 7855, 320422, 5813290, "--tolerance", "0.5", "--json")
    d = json.loads(out)
    assert code == 0 and d["tolerance_m"] == 0.5 and d["position_verdict"] == "beyond" and d == json.loads(json.dumps(check(20255, 7855, (320422, 5813290), tolerance=0.5).as_dict()))
    with pytest.raises(SystemExit) as e:
        main(["check", "31370", "3812", "1", "2", "--tolerance", "0"])
    assert e.value.code == 2 and "tolerance must be a positive number of metres" in capsys.readouterr().err
    code, out = run(capsys, 4267, 4269, -100, 40)               # a negative coordinate is not an option
    assert code == 0 and "NAD27 to NAD83" in out
    code, out = run(capsys, 31370, 99999, 1, 2)
    assert code == 1 and out.startswith("undetermined\n  pyproj does not know the system EPSG:99999.")
    code, out = run(capsys, 31370, 3812, "nan", 2, "--json")
    assert code == 1 and json.loads(out)["status"] == "undetermined"
    with pytest.raises(SystemExit) as e:
        main(["check", "31370", "3812", "1", "2", "3"])
    assert e.value.code == 2 and "x y pairs" in capsys.readouterr().err
