"""check on systems with heights: whether pyproj converts the height at a point, and if not which file is missing, or with which systems to ask.

The table ROWS was written down before the code, from a separate look at pyproj: what comes out for a height of 100, and what check has to
say of it. The rows run here without files, and with the files the tests fetch. The rest are cases for one rule each."""
import json
import math
import re
import threading
import warnings
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import numpy as np
import pyproj
import pytest
from pyproj import CRS, Geod, Transformer
from pyproj.transformer import AreaOfInterest, TransformerGroup

from gridbound import _check, check
from gridbound import mcp_server as ms
from gridbound.cli import main

from conftest import GRID_DIR, have_grid
from test_check import AGAIN, AGAIN_FOR_MORE, AT, BE, BEFORE_9_8, EMPTY, FORBIDDEN, LOOK, NL, ROOT, elsewhere, section

HBG, NAP, GCG, SWEN = "be_ign_hBG18.tif", "nl_nsgi_nlgeo2018.tif", "de_bkg_gcg2016.tif", "se_lantmateriet_SWEN17_RH2000.tif"
LAMBERT, UTM32 = "EPSG:31370+5710", "EPSG:25832+7837"                      # with Ostend height, with DHHN2016 height
GET, LEAVE = ("not_converted", "grid_missing", "install_grid"), ("not_converted", "no_grid_known", "leave_the_height")

# source, target, longitude, latitude; what comes out for 100, in the unit of the target; height, status, advice; the files named; their stated accuracy
ROWS = {
    1: (4979, LAMBERT, 4.35, 50.85, 100, GET, [BE, HBG], 1.03),
    2: (LAMBERT, 4979, 4.35, 50.85, 100, GET, [BE, HBG], 1.03),
    3: (4326, LAMBERT, 4.35, 50.85, 100, ("no_heights", "grid_to_related_system", "ask_with_heights"), None, None),
    4: (4979, 31370, 4.35, 50.85, 100, ("no_heights", "grid_to_related_system", "ask_with_heights"), None, None),
    5: (4326, 31370, 4.35, 50.85, 100, ("no_heights", "grid_to_related_system", "ask_with_heights"), None, None),
    6: (7415, 4979, 5.38, 52.15, 100, GET, [NL, NAP], 1.001),
    7: (4937, UTM32, 9, 50, 100, GET, [GCG], 0.1),
    8: (4937, UTM32, 7, 49, 100, GET, [GCG], 0.1),
    9: (4979, 5555, 9, 50, 100, LEAVE, [], None),
    10: (4979, 5845, 15, 58, 100, GET, [SWEN], None),
    11: (4979, 7405, -1.5, 52.5, 100, GET, ["uk_os_OSTN15_NTv2_OSGBtoETRS.tif", "uk_os_OSGM15_GB.tif"], 1.038),
    12: (4979, 7405, 2.2, 52.5, 100, ("not_converted", "no_grid_known", "avoid_ballpark"), [], None),
    13: (4979, 9932, 6.685, 51.46, 100, GET, [GCG], None),
    14: (4979, "EPSG:2229+6360", -118.24, 34.05, 328.083, GET, ["us_noaa_cshpgn.tif", "us_noaa_g1999u05.tif"], 1.1),
    15: ("EPSG:3857+3855", "EPSG:2229+6360", -118.24, 34.05, 100, GET, ["us_nga_egm08_25.tif", "us_noaa_cshpgn.tif", "us_noaa_g1999u05.tif"], 1.213),
    16: (LAMBERT, "EPSG:28992+5709", 5.3, 51.4, 97.688, ("converted", "grid_missing", "install_grid"), [BE, HBG, NL, NAP], 0.031),
    17: (LAMBERT, "EPSG:3812+5710", 4.35, 50.85, 100, ("same_heights", "grid_missing", "install_grid"), [BE], 0.01),
    18: (4979, 8812, -176.64, 51.88, 100, GET, ["us_noaa_geoid06_ak.tif", "us_noaa_nadcon5_nad83_1986_nad83_1992_alaska.tif"], 2.17),
    19: (4979, 4937, 4.35, 50.85, 100, ("ellipsoid_heights", "no_grid_known", "none"), [], None),
    20: ("EPSG:4326+5773", "EPSG:4326+3855", 4.35, 50.85, 100, GET, ["us_nga_egm96_15.tif", "us_nga_egm08_25.tif"], 1.113),
    21: ("EPSG:2056+5728", "EPSG:2056+5729", 7.44, 46.95, 100, GET, ["ch_swisstopo_chgeo2004_ETRS89_LN02.tif", "ch_swisstopo_chgeo2004_ETRS89_LHN95.tif"], None),
    22: ("EPSG:4269+5703", "EPSG:4269+6360", -118.24, 34.05, 328.083, ("same_heights", "no_datum_change", "none"), [], None),
    23: (4979, 10645, -63.23, 17.63, 142.391, ("converted", "no_grid_known", "none"), [], None),
    24: (7409, 5942, 17.855, 64.57, 100, GET, ["no_kv_href2008a.tif", "no_kv_HREF2018B_NN2000_EUREF89.tif"], 0.14),
}
# with their files: the files, what comes out, height, status, advice, and the change in metres
WITH_FILES = {
    1: ([BE, HBG], 57.152, ("converted", "grid_used", "none"), -42.848),
    2: ([BE, HBG], 142.848, ("converted", "grid_used", "none"), +42.848),
    6: ([NL, NAP], 143.286, ("converted", "grid_used", "none"), +43.286),
    7: ([GCG], 52.126, ("converted", "grid_used", "none"), -47.874),
    8: ([GCG], 100, LEAVE, None),
    10: ([SWEN], 69.029, ("converted", "grid_used", "none"), -30.971),
    13: ([GCG], 54.850, ("converted", "grid_used", "avoid_ballpark"), -45.150),
    16: ([BE, HBG, NL, NAP], 97.646, ("converted", "grid_used", "none"), -2.354),
    17: ([BE], 100, ("same_heights", "grid_used", "none"), None),
}
if BEFORE_9_8:                                              # PROJ 9.5.1 has an older dataset of EPSG: no Saba, and nothing between ETRS89 and German rail heights
    ROWS[13] = ROWS[13][:5] + (LEAVE, [], None)
    WITH_FILES[13] = ([GCG], 100, LEAVE, None)
    del ROWS[23]
    ROWS[15], ROWS[20] = ROWS[15][:7] + (2.1,), ROWS[20][:7] + (2.0,)


def at(system, lon, lat, *height):
    """A place in longitude and latitude, on WGS 84, as coordinates of a system."""
    crs = CRS.from_user_input(system)
    return (*((lon, lat) if crs.is_geographic else Transformer.from_crs(4326, crs.to_2d(), always_xy=True).transform(lon, lat)), *height)


def one(source, target, point, tolerance=None):
    r = check(source, target, point, tolerance)
    assert len(r.groups) == 1 and r.status == r.groups[0].status and r.points_asked == 1 and len(r.height_change_m) == 1
    return r, r.groups[0]


def out(source, target, point):
    return Transformer.from_crs(source, target, always_xy=True).transform(*point)


# --------------------------------------------------------------------------------------------------------- the rows
@pytest.mark.parametrize("k", ROWS)
def test_row_without_files(k, only_grids):
    only_grids()
    a, b, lon, lat, height, want, files, stated = ROWS[k]
    p = at(a, lon, lat, 100.0)
    r, g = one(a, b, p)
    assert out(a, b, p)[2] == pytest.approx(height, abs=0.002)
    assert (g.height, g.status, g.advice) == want
    if g.height == "converted":                              # in metres, whatever the units
        assert r.height_change_m == (pytest.approx(height - 100, abs=0.002),)
    else:
        assert r.height_change_m == (None,)
    if files is not None:
        assert sorted(f.name for f in g.alternative.grids) == sorted(files) if files else g.alternative is None
    if files:
        assert all(not f.installed and f.url == f"https://cdn.proj.org/{f.name}" and f"`pyproj sync --file {f.name}`" in g.message for f in g.alternative.grids)
        assert g.alternative.accuracy_m == (stated and pytest.approx(stated)) and f"To fetch {'them' if len(files) > 1 else 'it'} from " in g.message
        assert g.message.count(f" and PROJ reads the parts it needs by itself. {AGAIN_FOR_MORE if len(files) > 1 else AGAIN}") == g.message.count("un check again") == 1


@pytest.mark.parametrize("k", WITH_FILES)
def test_row_with_its_files(k, only_grids):
    files, height, want, change = WITH_FILES[k]
    only_grids(*files)
    a, b, lon, lat, *_ = ROWS[k]
    p = at(a, lon, lat, 100.0)
    r, g = one(a, b, p)
    assert out(a, b, p)[2] == pytest.approx(height, abs=0.002) and (g.height, g.status, g.advice) == want
    assert r.height_change_m == (change and pytest.approx(change, abs=0.002),)
    if g.height == "converted":                              # the operation in use names the files it reads, also one that pyproj describes without steps
        assert sorted(f.name for f in g.operation.grids) == sorted(files) and all(f.installed for f in g.operation.grids)


@pytest.mark.parametrize("k", [3, 4, 5])
def test_without_heights_on_one_side_no_file_helps(k, only_grids):
    only_grids(BE, HBG)
    a, b, lon, lat, *_ = ROWS[k]
    p = at(a, lon, lat, 100.0)
    r, g = one(a, b, p)
    assert out(a, b, p)[2] == 100 and (g.height, g.status, g.advice) == ROWS[k][5] and r.height_change_m == (None,)


# ------------------------------------------------------------------------------- no heights: with which systems to ask
def test_with_which_systems_to_ask(only_grids):
    """The 3D version of a geographic system, the compound systems of a projected one, both where both have none; and how any other is written."""
    only_grids()
    say = lambda a, b, p: check(a, b, p).groups[0].message
    p, q = (4.35, 50.85, 100), at(31370, 4.35, 50.85, 100)
    m = say(4326, LAMBERT, p)
    assert m.startswith("WGS 84 (EPSG:4326) has no heights, so PROJ hands a height on as it came. To have it converted, ask again from EPSG:4979 (heights above the ellipsoid) to EPSG:31370+5710. ")
    assert "Any height system can be written after a horizontal one, as in EPSG:2056+5728. What follows, the stated accuracy too, is about the position only. PROJ uses " in m
    assert "BD72 / Belgian Lambert 72 (EPSG:31370) has no heights" in say(4979, 31370, p) and "ask again from EPSG:4979 to EPSG:6190 (Ostend height)." in say(4979, 31370, p)
    both = say(4326, 31370, p)
    assert both.startswith("WGS 84 (EPSG:4326) and BD72 / Belgian Lambert 72 (EPSG:31370) have no heights") and "from EPSG:4979 (heights above the ellipsoid) to EPSG:6190 (Ostend height)." in both
    assert "ask again from EPSG:31370+5710 to EPSG:4979 (heights above the ellipsoid)." in say(LAMBERT, 4326, q)
    assert "to EPSG:5555 (DHHN92 height)." in say(4979, 25832, (9, 50, 100)) and "to EPSG:7416 (DVR90 height)." in say(4979, 25832, (9, 56, 100))      # by the area that holds the point
    assert "to EPSG:3857 with a height system." in say(4979, 3857, p)                                       # EPSG registers none with it
    assert "ask again from the source system with a height system to EPSG:31370+5710." in say("+proj=longlat +ellps=intl +type=crs", LAMBERT, p)


def test_where_a_system_with_heights_is_as_good_as_one_without(only_grids):
    """The answer for the position is that for the two horizontal parts, word for word, and in every field."""
    only_grids()
    for a, b in ((4979, 31370), (4326, LAMBERT), (LAMBERT, 4326), (LAMBERT, "EPSG:3812+5710"), ("EPSG:20255+5711", "EPSG:7855+5711"), (4326, 4979)):
        place = (144.96, -37.81) if "20255" in str(a) else (4.4, 50.9)
        p, flat = at(a, *place), [_check._horizontal(CRS.from_user_input(s)).to_epsg() for s in (a, b)]
        for tolerance in (None, 0.05):
            r, plain = check(a, b, [(*p, 35.0)] * 2, tolerance), check(*flat, [p] * 2, tolerance)
            [g], [h] = r.groups, plain.groups
            assert g.message.endswith(" " + h.message) and h.height is None and plain.height_change_m is None and r.height_change_m == (None, None)
            same = lambda g: {k: v for k, v in g.items() if k not in ("message", "advice", "height")}
            d, e = r.as_dict(), plain.as_dict()
            assert [same(g) for g in d.pop("groups")] == [same(g) for g in e.pop("groups")]
            for x in (d, e):
                del x["source_crs"], x["target_crs"], x["height_change_m"]
            assert d == e and (r.source_crs, r.target_crs) == (_check._label(a), _check._label(b))
            assert g.advice == ("ask_with_heights" if g.height == "no_heights" else h.advice)


def test_where_the_pair_is_not_what_its_parts_are(only_grids):
    """PROJ can take another operation where heights are in play. Then the pair itself is asked: check says what pyproj does with the pair it was given.
    Oman: 1.3 m apart. And between two systems of which pyproj makes a Transformer without heights only, or none at all, it says that."""
    only_grids()
    p = (57.0, 21.0, 100.0)
    g = one(7372, 4979, p)[1]
    assert (g.height, g.status) == ("ellipsoid_heights", "no_grid_known") and g.operation.name == "ONGD14 to WGS 84 (1)" and check(7373, 4326, p[:2]).groups[0].operation.name == "ONGD14 to WGS 84 (2)"
    here, parts = out(7372, 4979, p), out(7373, 4326, p[:2])
    assert 1.0 < Geod(ellps="WGS84").inv(*here[:2], *parts)[2] < 1.5
    assert check(4979, 7372, p).groups[0].operation.name == check(4326, 7373, p[:2]).groups[0].operation.name                    # there the two are one
    r = check(8403, 10177, (34.4, 37.68, 100.0))             # ETRF2014 to IGS20
    assert r.status == "undetermined" and "pyproj makes no Transformer between these two systems" in r.reason and r.groups[0].height is None


# --------------------------------------------------------------------------------- the same heights, units and directions
def test_what_a_height_system_counts_from():
    """By the name of its datum. pyproj has no `datum` for one whose datum is an ensemble, nor for one from a geoid file."""
    zero = lambda code: _check._zero(_check._height_system(CRS(code)))
    assert zero("EPSG:4269+5703") == zero("EPSG:4269+6360") == zero("EPSG:4269+6358") == "North American Vertical Datum 1988"
    assert CRS("EPSG:5799").datum is None is CRS("EPSG:9451").datum and zero("EPSG:4258+5799") != zero("EPSG:4258+9451")
    string = "+proj=longlat +datum=WGS84 +geoidgrids={} +vunits=m +type=crs"
    assert zero(string.format("a.gtx")) != zero(string.format("b.gtx")) and "a.gtx" in zero(string.format("a.gtx"))
    kind = lambda a, b, given=True: _check._kind_of_heights([CRS(a), CRS(b)], given)
    assert kind("EPSG:4258+5799", "EPSG:4326+9451") == _check.TWO_KINDS and kind("EPSG:4258+9451", "EPSG:4326+9451") == "same_heights"
    assert (kind(4326, 31370), kind(4326, 31370, False), kind(4326, 4979, False), kind(4979, 4937)) == ("no_heights", None, "no_heights", "ellipsoid_heights")
    assert _check._height_system(CRS(32631).to_3d()) is not None and _check._height_system(CRS(32631)) is None


@pytest.mark.parametrize("a, b, said", [
    ("EPSG:4269+5703", "EPSG:4269+6360", "Both systems have the same heights (North American Vertical Datum 1988), in another unit: 100 m comes back as 328.083 US survey feet."),
    ("EPSG:4326+5714", "EPSG:4326+5715", "Both systems have the same heights (Mean Sea Level), in another direction: 100 m comes back as -100 m."),
    ("EPSG:4326+8050", "EPSG:4326+5715", "Both systems have the same heights (Mean Sea Level), in another unit and direction: 100 feet comes back as -30.48 m."),
    ("EPSG:4326+5714", "EPSG:4258+5714", "Both systems have the same heights (Mean Sea Level), so there is nothing to convert."),
    (4979, "EPSG:2229+6360", "PROJ does not convert the height from the ellipsoid of WGS 84 to NAVD88 height (ftUS) here, apart from the unit: 100 m comes back as 328.083 US survey feet."),
    (4979, 9883, "PROJ does not convert the height from the ellipsoid of WGS 84 to CD Norway depth here, apart from the direction: 100 m comes back as -100 m."),
    ("EPSG:3857+3855", "EPSG:2229+6360", "PROJ does not convert the height from EGM2008 height to NAVD88 height (ftUS) here, and not even the unit: 100 m comes back as 100 US survey feet."),
    (4979, LAMBERT, "PROJ does not convert the height from the ellipsoid of WGS 84 to Ostend height here: it hands it on as it came.")])
def test_what_becomes_of_a_unit(a, b, said, only_grids):
    """It is asked of pyproj with a height of 100, so it is said for a height of 0 as well, and for points without one."""
    only_grids()
    place = (-118.24, 34.05) if "6360" in str(b) else (10.0, 59.0) if b == 9883 else (4.35, 50.85)
    for p in (at(a, *place, 100.0), at(a, *place, 0.0), at(a, *place)):
        assert one(a, b, p)[1].message.startswith(said + " ")


def test_a_height_that_is_changed_on_the_way(only_grids):
    """The operation for the position can change a height that is not to be converted. PROJ 9.5.1 does so for heights above sea level too, by 48 m between
    ETRS89 and ED50 in Belgium; 9.8.1 does not there."""
    only_grids()
    a, b, p = "EPSG:4258+5710", "EPSG:4230+5710", (4.4, 50.9, 100.0)
    r, g = one(a, b, p)
    assert g.height == "same_heights" and r.height_change_m == (None,)
    if BEFORE_9_8:
        assert out(a, b, p)[2] == pytest.approx(52.265, abs=0.001)
        assert g.message.startswith("Both systems have the same heights (Ostend), and still the operation for the position changes them on the way: 100 m comes back as 52.265 m. ")
    else:
        assert out(a, b, p)[2] == 100 and g.message.startswith("Both systems have the same heights (Ostend), so there is nothing to convert. ")
    p = (45.5, 20.8, 100.0)                                  # a system without heights, and an operation in geocentric coordinates: PZ-90.11 to WGS 84
    assert out(7680, 4326, p)[2] == pytest.approx(102.216, abs=0.001)
    assert one(7680, 4326, p)[1].message.startswith("WGS 84 (EPSG:4326) has no heights, so a height is not converted; the operation for the position changes it on the way: 100 comes back as 102.216. ")


def test_the_change_is_in_metres_and_up_is_positive(only_grids):
    """The unit and the direction of either system count: the same change comes out for a height given or asked for in feet."""
    only_grids(BE, HBG)
    change = one(4979, LAMBERT, (4.35, 50.85, 100.0))[0].height_change_m[0]
    assert change == pytest.approx(-42.848, abs=0.002) and type(change) is float
    feet, geoid = "+proj=longlat +ellps=GRS80 +vunits=us-ft +type=crs", f"+proj=longlat +datum=WGS84 +geoidgrids={HBG} +vunits=us-ft +type=crs"
    for a, b, h, back in ((feet, LAMBERT, 328.083333, 57.152), (4979, geoid, 100.0, 187.505), (geoid, 4979, 328.083333, 142.848)):
        r, g = one(a, b, (4.35, 50.85, h))
        assert out(a, b, (4.35, 50.85, h))[2] == pytest.approx(back, abs=0.002)
        assert g.height == "converted" and r.height_change_m[0] == pytest.approx(change if b != 4979 else -change, abs=0.001)
    assert one(4979, LAMBERT, (4.35, 50.85))[0].height_change_m[0] == pytest.approx(change, abs=0.001)          # without the third number the height is 0
    down = [CRS("EPSG:4326+5714"), CRS("EPSG:4326+5715"), CRS("EPSG:4326+8053")]
    assert [round(_check._up(crs), 6) for crs in down] == [1.0, -1.0, -0.304801]


# ------------------------------------------------------------------------------------------ not converted, and converted
def test_where_the_file_has_no_value(only_grids):
    only_grids(GCG)
    g = one(4937, UTM32, (7.0, 49.0, 100.0))[1]
    assert g.message.endswith("ETRS89 to DHHN2016 height (1), stated at 0.1 m, would convert it, with the grid de_bkg_gcg2016.tif at hand, but the file has no value here. Do not use this height as DHHN2016 height.")
    r = check(4937, UTM32, [(9.0, 50.0, 100.0), (7.0, 49.0, 100.0), (9.1, 50.0, 0.0), (math.nan, 50.0, 1.0)])            # a file has edges: side by side in one call
    assert [(g.points, g.height, g.advice) for g in r.groups] == [((0, 2), "converted", "none"), ((1,), "not_converted", "leave_the_height"), ((3,), None, "check_points")]
    assert r.status == "mixed" and [v is None for v in r.height_change_m] == [False, True, False, True] and r.height_change_m[0] == pytest.approx(-47.874, abs=0.002)
    assert "it changes by -" in r.groups[0].message and " m to -" in r.groups[0].message


def test_the_file_for_the_position_has_no_value_and_the_height_is_not_converted(only_grids):
    """Austrian heights at Rosenheim, in Germany. The points are the thing to look at; and the file that is missing for the height is named as well, or it is said that nothing converts it."""
    only_grids(AT)
    p = (*EMPTY["Rosenheim"], 100.0)
    r, g = one("EPSG:4312+5778", 9500, p)
    assert (g.status, g.height, g.advice, g.no_grid_value, g.alternative, r.height_change_m) == ("grid_used", "not_converted", "check_points", True, None, (None,))
    files = ["at_bev_GV_Hoehengrid_V1.tif"] if BEFORE_9_8 else ["at_bev_GEOID_GRS80_Oesterreich.tif", "at_bev_GV_Hoehengrid_V1.tif"]
    commands = " and ".join(f"`pyproj sync --file {f}`" for f in files)
    assert f"{'A grid is' if BEFORE_9_8 else 'Grids are'} missing as well: {' and '.join(files)}, for " in g.message
    assert g.message.endswith(f"; {commands} {'fetches it' if BEFORE_9_8 else 'fetch them'} (start Python again after that). {AGAIN if BEFORE_9_8 else AGAIN_FOR_MORE}")
    r, g = one("EPSG:4312+5778", "EPSG:4258+5613", p)
    assert (g.status, g.height, g.advice, g.no_grid_value, g.alternative, r.height_change_m) == ("grid_used", "not_converted", "check_points", True, None, (None,))
    assert g.message.endswith("PROJ lists no operation for this place that converts the height. Do not use this height as RH2000 height.")


@pytest.mark.parametrize("z", [(), (100.0,)])
def test_where_proj_lists_nothing_at_all(only_grids, z):
    """ITRF97 to ITRF96, asked in Iraq: EPSG has an operation for New Zealand only. pyproj's list of the operations for the place then ends in an IndexError, not in an empty list."""
    only_grids()
    [g] = check(8996, 8995, (46.767, 32.007, *z)).groups
    assert (g.status, g.outside_area, g.height, g.advice) == ("no_grid_known", True, "no_heights" if z else None, "ask_with_heights" if z else "check_points")
    assert "New Zealand" in g.message and g.message.endswith(LOOK)


def test_outside_the_area_of_a_converting_operation(only_grids, monkeypatch):
    """Ostend height to EVRF2000 height, asked in Germany: the advice is to look at the points, as without heights. PROJ calls the area that several operations have
    in common "undefined", and the message leaves that out."""
    only_grids()
    a, b, p = "EPSG:4258+5710", "EPSG:4258+5730", (9.0, 50.0, 100.0)
    g = one(a, b, p)[1]
    assert (g.height, g.outside_area, g.advice) == ("converted", True, "check_points")
    assert f"Its area of use (Belgium - onshore) does not hold this point: it is at longitude 9, latitude 50. {LOOK}" in g.message
    real = _check._Op.__init__

    def nameless(self, o):
        real(self, o)
        self.area = "undefined"

    monkeypatch.setattr(_check._Op, "__init__", nameless)
    assert f"Its area of use does not hold this point: it is at longitude 9, latitude 50. {LOOK}" in one(a, b, p)[1].message


def test_a_name_that_ends_in_a_space(only_grids):
    only_grids()
    g = one("EPSG:25832+10551", "EPSG:25832+5861", (584063.0, 6165803.0, -50.0))[1]
    assert (g.height, "DKMSL depth to LAT depth" in g.message, "  " in g.message) == ("not_converted", True, False)


def test_where_nothing_is_listed(only_grids):
    only_grids()
    g = one(4979, 5555, (9.0, 50.0, 100.0))[1]
    assert g.message.endswith("For this place it lists no operation that converts it. Do not use this height as DHHN92 height.")
    back = one(5555, 4979, at(5555, 9.0, 50.0, 100.0))[1]
    assert back.advice == "leave_the_height" and back.message.endswith("Do not use this height as a height above the ellipsoid of WGS 84.")


def test_a_better_operation_whose_file_cannot_be_had_sets_no_status(only_grids, monkeypatch):
    """PROJ lists a Belgian and a Dutch operation through EVRF2019 between Ostend height and NAP height, and gives no address for their files. Here they are stated better than
    the operation in use: that changes the sentence, and not the status. Where the height is not converted such a file is the last to be named."""
    only_grids(BE, HBG, NL, NAP)
    a, b, lon, lat, *_ = ROWS[16]
    p, real = at(a, lon, lat, 100.0), _check._Op.__init__
    assert one(a, b, p)[1].message.endswith("For this place it lists no operation with a grid that is stated better.")

    def stated_better(self, o):
        real(self, o)
        if self.without_address:
            self.accuracy = 0.001

    monkeypatch.setattr(_check._Op, "__init__", stated_better)
    g = one(a, b, p)[1]
    assert (g.status, g.advice, g.alternative) == ("grid_used", "none", None)
    if not BEFORE_9_8:                                       # PROJ 9.5.1 does not know EVRF2019 of these two
        assert g.message.endswith("For this place it lists no better operation whose files PROJ gives an address for.")
    lost = _check._rank_for_a_height
    c = lambda accuracy, url, ballpark=False: _check._Candidate(type("Op", (), dict(accuracy=accuracy, box=None, scope=None, ballpark=ballpark, grids=(_check.GridFile("f", False, url),),
                                                                missing=(1,), without_address=url is None, elsewhere=False)), None, 0)
    order = [c(None, "u"), c(0.01, None), c(0.02, None), c(0.01, "u", True), c(0.01, None, True)]
    assert sorted(reversed(order), key=lost) == order


def test_a_converting_operation_that_is_at_hand_and_not_in_use(only_grids, monkeypatch):
    """PROJ takes one that is at hand by itself, wherever I looked in Europe. Here the default is given the operation that hands the height on: check names the other and a way to it."""
    only_grids(BE, HBG)
    real = Transformer.from_crs

    def hands_on(a, b, *args, **options):
        if options == {"always_xy": True} and "Ostend height" in CRS(b).name:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                return next(t for t in TransformerGroup(a, b, always_xy=True).transformers if "ballpark vertical" in t.description and "BD72 to WGS 84 (3)" in t.description)
        return real(a, b, *args, **options)

    monkeypatch.setattr(pyproj.Transformer, "from_crs", staticmethod(hands_on))
    p = (4.35, 50.85, 100.0)
    r, g = one(4979, LAMBERT, p)
    assert (g.height, g.status, g.advice, r.height_change_m) == ("not_converted", "better_installed", "name_the_operation", (None,))
    assert f"which converts it, with the grids {BE} and {HBG} at hand. {g.way[0]} gives it at this point." in g.message
    assert f"The positions by the operation in use and by {g.alternative.name}, with the grids {BE} and {HBG}, lie 0.1" in g.message
    t = eval(g.way[0], {"Transformer": pyproj.Transformer, "AreaOfInterest": AreaOfInterest})
    assert t.transform(*p)[2] == pytest.approx(57.152, abs=0.002) and g.way_gives.name == g.alternative.name and 0.05 < r.position_difference_m[0] < 0.2


def test_a_step_for_the_way_back_is_not_asked(only_grids):
    """PROJ reads some geoid files at a shifted place, and shifts back with a step that counts for one direction only: into Hungary, for one. Asked on the way there
    such a step gives a shift of zero, which is no sign that the file has no value."""
    only_grids(BE, HBG)
    there = "+step +proj=push +v_1 +v_2 +step +proj=hgridshift +grids={0} +omit_inv +step +inv +proj=vgridshift +grids={1} +step +inv +proj=hgridshift +grids={0} +omit_fwd +step +proj=pop +v_1 +v_2"
    t = Transformer.from_pipeline(f"+proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad {there.format(BE, HBG)} +step +proj=unitconvert +xy_in=rad +xy_out=deg")
    op = _check._Op(t)
    assert "omit_fwd" in t.definition and [name for _, _, name in op.grid_steps] == [BE] and {g.name for g in op.grids} == {BE, HBG}
    asker = _check._Asker(CRS(4313), CRS(4313), np.array([[4.35, 50.85]]))
    assert asker.lacking(op, [4.35], [50.85]) == [None]


def test_a_shift_of_zero_can_be_a_value(only_grids):
    """The files of NADCON 5 lead from NAD27 to NAD83 and from one realisation of NAD83 to another, and where nothing moved they say zero. PROJ reads them with proj=gridshift. The
    Austrian file stands in for one here: with proj=hgridshift, as PROJ reads that one, its zeros outside Austria are no values. With heights and without."""
    only_grids(AT)
    here, there = (((), f"proj={kind} grids={AT}", AT) for kind in ("gridshift", "hgridshift"))
    op = lambda *steps: type("Op", (), dict(grid_steps=tuple((("proj=unitconvert xy_in=deg xy_out=rad",), step, name) for _, step, name in steps)))
    x, y = ([v] for v in EMPTY["Rosenheim"])
    for asker in (_check._Asker(CRS("EPSG:4312+5778"), CRS(4937), np.array([[*EMPTY["Rosenheim"], 0.0]]), [CRS(4312), CRS(4258)], heights=True),
                  _check._Asker(CRS(4312), CRS(4258), np.array([EMPTY["Rosenheim"]]))):
        assert asker.lacking(op(here), x, y) == [None] and asker.lacking(op(there), x, y) == asker.lacking(op(here, there), x, y) == [(AT, False)]


# --------------------------------------------------------------------------------------------------------- the position
def test_a_ballpark_position_against_the_pair_without_heights(only_grids):
    """German rail: with the geoid file the operation treats DB_REF and ETRS89/DREF91/2016 as one. x and y come from the pair without heights, and the message says so
    before the file is fetched too."""
    a, b, lon, lat, *_ = ROWS[13]
    p = (lon, lat, 100.0)
    only_grids()
    before = one(a, b, p)[1]
    only_grids(GCG)
    r, g = one(a, b, p, tolerance=5)
    if BEFORE_9_8:                                           # PROJ 9.5.1 lists nothing that converts it, so the position stays as it is
        assert "ballpark step" not in before.message and not g.ballpark and before.advice == g.advice == "leave_the_height"
        return
    assert before.message.endswith("The operation that converts it has a ballpark step for the position: it treats two datums as one. Once it is in use, take x and y from EPSG:4326 to EPSG:5682, "
                                   "and only the height from this pair.") and not before.ballpark and before.advice == "install_grid"
    assert g.ballpark and g.way is None and g.kind == "computed without a grid" and g.relative_to.operation == check(4326, 5682, p[:2]).groups[0].operation.name
    assert "For the position this is a ballpark operation: it treats two datums as one. Take x and y from EPSG:4326 to EPSG:5682, and only the height from this pair." in g.message
    assert "The positions by this pair and by the pair without heights lie 154.401 m apart at this point." in g.message
    here, there, back = out(a, b, p), out(4326, 5682, p[:2]), Transformer.from_crs(5682, 5681, always_xy=True)
    apart = Geod(ellps="bessel").inv(*back.transform(*here[:2]), *back.transform(*there))[2]
    assert r.position_difference_m == (pytest.approx(apart, abs=2e-6),) == (pytest.approx(154.4, abs=0.05),) and r.position_verdict == "beyond"


def test_a_ballpark_position_without_another(only_grids):
    """At sea off Great Britain the pair without heights has a ballpark operation as well. And with longitude and latitude swapped its area does not hold the point."""
    only_grids()
    r, g = one(4979, 7405, (2.2, 52.5, 100.0))
    assert g.ballpark and "From EPSG:4326 to EPSG:27700, without heights, PROJ has a ballpark operation here as well." in g.message and g.kind is None
    assert r.position_difference_m == (None,) and r.position_reason == ("The pair without heights has a ballpark operation here as well, so there is no other position to compare with.",)
    r, g = one(4979, LAMBERT, (50.85, 4.35, 100.0))
    assert (g.height, g.ballpark, g.advice, r.position_difference_m) == ("not_converted", True, "avoid_ballpark", (None,)) and "area of use does not hold this point" in r.position_reason[0]
    assert f"PROJ uses the inverse of BD72 to WGS 84 (3), and its area of use (Belgium - onshore) does not hold this point: it is at longitude 50.85, latitude 4.35. {LOOK}" in g.message
    assert g.message.endswith("Do not use this height as Ostend height.")


def test_two_positions_farther_apart_than_both_figures(only_grids, monkeypatch):
    """Met in the west of Alaska, whose files are not here: in Belgium the two lie 0.14 m apart, and both figures are made small. It is asked point by point."""
    only_grids(BE, HBG)
    p = [(4.35, 50.85, 100.0), (4.0, 50.5, 100.0)]
    r = check(4979, LAMBERT, p)
    assert [g.advice for g in r.groups] == ["none"] and r.position_difference_m == (None, None)
    apart = [Geod(ellps="intl").inv(*(v for q in (out(4979, LAMBERT, x)[:2], out(4326, 31370, x[:2])) for v in Transformer.from_crs(31370, 4313, always_xy=True).transform(*q)))[2] for x in p]
    assert 0.02 < min(apart) < max(apart) < 0.5 and abs(apart[0] - apart[1]) > 0.005
    real, between = _check._Op.__init__, (apart[0] + apart[1]) / 2

    def small(self, o):
        real(self, o)
        self.accuracy = self.accuracy and between / 2

    monkeypatch.setattr(_check._Op, "__init__", small)
    r = check(4979, LAMBERT, p)
    far, near = (0, 1) if apart[0] > apart[1] else (1, 0)
    g, h = (next(g for g in r.groups if i in g.points) for i in (far, near))
    assert (g.advice, g.status, g.height, g.ballpark) == ("check_points", "grid_used", "converted", False) and (h.advice, h.kind) == ("none", None)
    assert r.position_difference_m[far] == pytest.approx(apart[far], abs=2e-6) and r.position_difference_m[near] is None and g.relative_to.operation == "Inverse of BD72 to WGS 84 (3)"
    assert "From EPSG:4326 to EPSG:31370, without heights, PROJ uses the inverse of BD72 to WGS 84 (3), stated at " in g.message
    assert "The two positions lie farther apart than both figures together, and check cannot tell which of them holds here." in g.message


# ----------------------------------------------------------------------------------------------- where there is no answer
def test_no_coordinates_because_of_the_height(only_grids):
    """With files at hand PROJ can give none at all, while the position alone is fine: it finds no operation for the heights at the place, or one whose file has no value there."""
    only_grids(BE, HBG, NAP, GCG)
    a, b = "EPSG:4258+5621", "EPSG:4258+5709"                # EVRF2007 height to NAP height: with these files only in Belgium
    r = check(a, b, [(5.4, 52.1, 1.0), (4.4, 50.9, 1.0)])
    assert not math.isfinite(out(a, b, (5.4, 52.1, 1.0))[0]) and r.status == "mixed"
    say = {i: g for g in r.groups for i in g.points}
    assert (say[0].status, say[0].advice, say[0].height, say[1].height) == ("undetermined", "leave_the_height", None, "converted") and r.height_change_m[0] is None
    assert say[0].message.startswith("PROJ gives no coordinates at ") and "it finds no operation for these heights there. From EPSG:4258 to EPSG:4258, without heights, it gives the position." in say[0].message
    assert one(a, b, (500.0, 52.1, 1.0))[1].advice == "check_points"       # the point is nowhere
    if not BEFORE_9_8:
        r, g = one("EPSG:4258+5709", "EPSG:4258+9927", (5.4, 52.1, 1.0))
        assert g.advice == "leave_the_height" and r.reason == ("PROJ gives no coordinates at this point: the operation it takes reads a height from a grid file that has no value there. "
                                                               "From EPSG:4258 to EPSG:4258, without heights, it gives the position")


def test_with_the_network_on(tmp_path):
    """The two Belgian files are at a server in this process: PROJ reads what it needs of them, and the height is converted. Without an answer from the server
    PROJ gives no coordinates, and the reason is the network, not the height."""
    if not (have_grid(BE) and have_grid(HBG)):
        pytest.skip("grid file not present")

    class Server(BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def do_GET(self):
            m = re.fullmatch(r"bytes=(\d+)-(\d+)", self.headers.get("Range", ""))
            data = (GRID_DIR / self.path[1:]).read_bytes() if m and self.path[1:] in (BE, HBG) else b""
            lo, hi = (int(m[1]), min(int(m[2]), len(data) - 1)) if data else (0, -1)
            self.send_response(206 if data else 404)
            for name, value in (("Content-Length", hi - lo + 1), ("Content-Range", f"bytes {lo}-{hi}/{len(data)}")):
                self.send_header(name, str(value))
            self.end_headers()
            self.wfile.write(data[lo:hi + 1])

        def log_message(self, *args):
            pass

    pair, server = [(4979, LAMBERT, 4.35, 50.85)], ThreadingHTTPServer(("127.0.0.1", 0), Server)          # PROJ opens a connection for each file
    threading.Thread(target=server.serve_forever, daemon=True).start()
    for folder in ("here", "not"):
        (tmp_path / folder).mkdir()
    try:
        [r] = elsewhere(tmp_path / "here", f"http://127.0.0.1:{server.server_port}", pairs=pair, PROJ_NETWORK="ON").values()
    finally:
        server.shutdown()
        server.server_close()
    [g] = r["groups"]
    assert (g["height"], g["status"], g["advice"]) == ("converted", "grid_used", "none") and r["height_change_m"] == [pytest.approx(-42.848, abs=0.002)]
    assert {f["name"]: (f["installed"], f["read_by_proj"]) for f in g["operation"]["grids"]} == {BE: (False, True), HBG: (False, True)}
    [r] = elsewhere(tmp_path / "not", "http://127.0.0.1:9", pairs=pair, PROJ_NETWORK="ON").values()
    assert r["status"] == "undetermined" and "network is on, and it got no answer" in r["reason"] and r["groups"][0]["advice"] == "none"


@pytest.mark.parametrize("a, b, why", [
    (4326, 5710, "EPSG:5710 is a height system alone, and check needs the place as well: give it together with a horizontal system, as in EPSG:31370+5710"),
    (5703, 4979, "EPSG:5703 is a height system alone"), (4979, 4978, "EPSG:4978 is a geocentric system"), (4979, "EPSG:31370+99999", "pyproj does not know the system EPSG:31370+99999"),
    (4979, "+proj=longlat +datum=WGS84 +geoidgrids=not_there.gtx +vunits=m +type=crs", "pyproj makes no Transformer between these two systems"),
    ("+proj=utm +zone=31 +datum=WGS84 +geoidgrids=not_there.gtx +vunits=m +type=crs", LAMBERT, None)])
def test_what_is_refused_or_not_settled_is_said(a, b, why, only_grids):
    only_grids()
    r = check(a, b, (4.35, 50.85, 100.0))
    if why is None:                                          # a geoid file that is not there: an answer or a reason, and never an exception
        assert r.groups[0].message and r.groups[0].height in (None, "not_converted")
        return
    assert (r.status, r.groups[0].advice, r.groups[0].height, r.height_change_m) == ("undetermined", "none", None, (None,)) and r.reason.startswith(why)


def test_proj_is_not_asked_where_it_can_end_the_process(only_grids, monkeypatch):
    """From NTF (Paris) with EGM2008 height to a national height, or back: on a Mac pyproj 3.8.0 ends there without a word, over TransformerGroup("EPSG:27572+3855", "EPSG:27572+5720").
    So that list is never asked for, on a Mac or elsewhere; with NTF itself, which counts from Greenwich, it is, and so is every other height with NTF (Paris)."""
    only_grids()
    asked = []

    class Counted(TransformerGroup):
        def __init__(self, a, b, *rest, **more):
            asked.append((a, b))
            super().__init__(a, b, *rest, **more)

    monkeypatch.setattr(pyproj.transformer, "TransformerGroup", Counted)
    paris, height = at(27572, 2.35, 48.85), 100.0
    for a, b, p in (("EPSG:27572+3855", "EPSG:27572+5720", (*paris, height)), ("EPSG:27572+5720", "EPSG:4326+3855", (*paris, height)), ("EPSG:4258+3855", 7421, (2.35, 48.85, height)),
                    ("EPSG:4807+3855", "EPSG:4258+5710", (0.0, 54.0, height)), ("EPSG:4258+5710", "EPSG:27561+3855", (3.0, 50.5, height))):
        r = check(a, b, p)
        assert (r.status, r.height_change_m, r.groups[0].advice, asked) == ("undetermined", (None,), "none", [])
        assert r.reason.startswith("check does not ask PROJ for its list of operations here") and "PROJ was seen on a Mac to end the whole process" in r.reason and "EPSG:4275 (NTF)" in r.groups[0].message
    for a, b, p in (("EPSG:4275+3855", "EPSG:4275+5720", (2.35, 48.85, height)), (4979, 7421, (2.35, 48.85, height)), ("EPSG:27572+3855", 4979, (*paris, height)),
                    ("EPSG:27572+3855", "EPSG:2154+3855", (*paris, height))):
        asked.clear()
        assert one(a, b, p)[1].height in ("not_converted", "same_heights") and asked


def test_points_with_two_numbers_or_three(only_grids):
    only_grids()
    for good in ((4.35, 50.85, 100.0), [(4.35, 50.85, 100.0)], np.array([[4.35, 50.85, 100.0]]), [[4.35, 50.85, 100]]):
        assert check(4979, LAMBERT, good).groups[0].height == "not_converted"
    assert check(4979, LAMBERT, (4.35, 50.85)).groups == check(4979, LAMBERT, (4.35, 50.85, 0.0)).groups
    for wrong in ((4.35, 50.85, 100.0, 2028.0), [(4.35, 50.85), (4.35, 50.85, 100.0)], [[1.0]]):
        with pytest.raises(ValueError, match="points must be one pair of coordinates, or a list of pairs"):
            check(4979, LAMBERT, wrong)
    r = check(4979, LAMBERT, (4.35, 50.85, math.nan))
    assert (r.status, r.groups[0].message, r.groups[0].advice, r.height_change_m) == ("undetermined", "A coordinate is not finite.", "check_points", (None,))
    assert check(31370, 3812, (152287, 176569)).height_change_m is None and check(31370, 3812, (152287, 176569)).groups[0].height is None and check(4979, LAMBERT, []).height_change_m is None


def test_a_way_for_systems_with_heights(only_grids):
    """Where a system with heights stands in for its horizontal part, the Python of a way names that part: by its code, or, where it has none, made from the system given."""
    only_grids()
    p = at(20255, 144.96, -37.81)
    ways = lambda a, b: " ".join(check(a, b, (*p, 10.0)).groups[0].way)
    assert '"EPSG:20255"' in ways("EPSG:20255+5711", 7855) and '"EPSG:7855"' in ways("EPSG:20255+5711", 7855) and "5711" not in ways("EPSG:20255+5711", 7855)
    nameless = CRS("EPSG:20255+5711").to_wkt().replace("AGD66 / AMG zone 55", "a site").replace('ID["EPSG",20255]', 'ID["SITE",1]')
    text = ways(nameless, 7855)
    assert "CRS(source_crs).to_2d()" in text
    x, y = p
    for code in check(nameless, 7855, (*p, 10.0)).groups[0].way:
        x, y = eval(code, dict(Transformer=Transformer, AreaOfInterest=AreaOfInterest, CRS=CRS, source_crs=nameless, target_crs=7855)).transform(x, y)
    via = Transformer.from_crs(4283, 7855, always_xy=True).transform(*Transformer.from_crs(20255, 4283, always_xy=True).transform(*p))
    assert math.dist((x, y), via) < 0.01


# ---------------------------------------------------------------------------------------------- many points, and the forms
def test_a_cloud_with_heights_is_answered_as_every_point_by_itself(only_grids):
    only_grids(GCG, BE, HBG, NL, NAP)
    rng = np.random.default_rng(36)
    for a, b, box in ((4937, UTM32, (5.5, 47.0, 15.5, 55.5)), (LAMBERT, "EPSG:28992+5709", (4.0, 50.7, 6.5, 51.6))):
        p = [at(a, lon, lat, h) for lon, lat, h in zip(rng.uniform(box[0], box[2], 50), rng.uniform(box[1], box[3], 50), rng.uniform(-10, 900, 50))]
        r = check(a, b, p)
        say = lambda g: (g.status, g.height, g.operation, g.alternative, g.ballpark, g.outside_area)
        cloud = {i: say(g) for g in r.groups for i in g.points}
        for i in range(50):
            alone = check(a, b, p[i])
            assert say(alone.groups[0]) == cloud[i]
            assert alone.height_change_m == (r.height_change_m[i] and pytest.approx(r.height_change_m[i], abs=1e-6),)
        assert {g.height for g in r.groups} == {"converted", "not_converted"}


def test_above_a_thousand_points_with_heights(only_grids):
    only_grids(GCG)
    rng = np.random.default_rng(5)
    r = check(4937, UTM32, np.column_stack([rng.uniform(8, 11, 1200), rng.uniform(49, 53, 1200), rng.uniform(0, 500, 1200)]))
    asked = {i for g in r.groups for i in g.points}
    assert len(asked) == 1000 and len(r.height_change_m) == 1200 and [v is not None for v in r.height_change_m] == [i in asked for i in range(1200)]


def test_the_result_in_words_and_as_data(only_grids, capsys):
    only_grids(GCG)
    p = [(9.0, 50.0, 100.0), (7.0, 49.0, 100.0)]
    r = check(4937, UTM32, p)
    text, d = str(r), json.loads(json.dumps(r.as_dict()))
    assert "  height       converted, -47.874 m\n" in text and "  height       not_converted\n" in text and "EPSG:4937 to EPSG:25832+7837; PROJ" in text
    assert d["height_change_m"] == list(r.height_change_m) and [g["height"] for g in d["groups"]] == ["converted", "not_converted"] and r.as_dict(most_points=1)["height_change_m"] == [r.height_change_m[0]]
    assert "height" not in str(check(4326, 31370, (4.35, 50.85))) and check(4326, 31370, (4.35, 50.85)).as_dict()["height_change_m"] is None
    code = main(["check", "4937", UTM32, *(str(v) for q in p for v in q), "--heights"])
    assert code == 0 and capsys.readouterr().out == f"{r}\n"
    assert main(["check", "4937", UTM32, "9", "50", "100", "--heights", "--json"]) == 0
    assert json.loads(capsys.readouterr().out) == json.loads(json.dumps(check(4937, UTM32, p[0]).as_dict()))
    assert main(["check", "4326", UTM32, "9", "50"]) == 0 and capsys.readouterr().out == f"{check(4326, UTM32, (9, 50))}\n"
    for wrong, says in ((["9", "50", "100", "9", "--heights"], "x y height for every point"), (["9", "50", "100"], "add --heights")):
        with pytest.raises(SystemExit) as e:
            main(["check", "4937", UTM32, *wrong])
        assert e.value.code == 2 and says in capsys.readouterr().err


def test_the_server_takes_a_height(only_grids):
    only_grids(GCG)
    d = ms.check_transformation(4937, UTM32, [[9.0, 50.0, 100.0]])
    assert d["groups"][0]["height"] == "converted" and d["height_change_m"] == [pytest.approx(-47.874, abs=0.002)] and d["target_crs"] == UTM32
    d = ms.check_transformation(4326, UTM32, [[9.0, 50.0]])
    assert (d["groups"][0]["height"], d["groups"][0]["advice"], d["height_change_m"]) == ("no_heights", "ask_with_heights", [None])
    assert ms.check_transformation(4326, 31370, [[4.35, 50.85]])["height_change_m"] is None


def test_an_answer_with_heights_stays_short(only_grids):
    """Under 4,000 characters for one group, as without them. Row 15 names the most files, row 13 has the longest names."""
    for files in ([], [GCG], [BE, HBG, NL, NAP]):
        only_grids(*files)
        for k in (1, 3, 5, 9, 12, 13, 14, 15, 16, 17, 24):
            a, b, lon, lat, *_ = ROWS[k]
            x, y = at(a, lon, lat)
            for n in (1, 10, 1200):
                points = np.column_stack([x + (1e-7 if abs(x) <= 180 else 0.01) * np.arange(n), np.full(n, y), np.full(n, 100.0)]).tolist()
                d = ms.check_transformation(a, b, points, tolerance=0.05)
                assert len(d["groups"]) == 1 and len(json.dumps(d, indent=2)) < 4000 and d["groups"][0]["message"], (k, n, files)


# --------------------------------------------------------------------------------------------------------------- the words
def test_the_examples_in_the_documents(only_grids, capsys):
    """The Python and the command under "Heights" in docs/USE.md, the line in the README and that in the change log are run, and the values beside them compared."""
    only_grids()
    use, readme, changes = ((ROOT / name).read_text(encoding="utf-8") for name in ("docs/USE.md", "README.md", "CHANGELOG.md"))
    heights = section(use, "## Which operation do I get")
    code = heights[heights.index("### Heights"):].split("```python\n")[1].split("```")[0]
    names = {"check": check}
    exec(code, names)
    r = names["r"]
    assert (r.groups[0].height, r.groups[0].advice, r.height_change_m) == ("not_converted", "install_grid", (None,)) and all(f'"{v}"' in code for v in ("not_converted", "install_grid"))
    line = next(x for x in readme.splitlines() if "EPSG:31370+5710" in x)
    exec(line, {"check": check, "print": lambda x: names.update(said=str(x))})
    assert "  height       not_converted\n" in names["said"] and line.endswith("# not_converted")
    command = re.search(r"`gridbound (check 4979 [^`]*--heights)`", heights)[1]
    assert main(command.split()) == 0 and capsys.readouterr().out == f"{r}\n"
    only_grids(BE, HBG)
    exec(code, names)
    assert names["r"].groups[0].height == "converted" and f"with the two files {names['r'].height_change_m}" in code and f"r.height_change_m   # {names['r'].height_change_m} with it" in changes
    assert "stays 100 without the Belgian geoid file and becomes 57.152 with it; from EPSG:4326 it stays 100 in both cases" in heights
    if not BEFORE_9_8:
        assert "from EPSG:4979 to EPSG:9932 (German rail) it takes a ballpark operation for the position, 154 m off" in heights and ROWS[13][:2] == (4979, 9932)


def test_the_words_about_heights(only_grids):
    """What check says of PROJ, pyproj and EPSG has none of the words the other sentences do without; and nowhere is there a metre that was not computed."""
    read = {k: v for k, v in _check.TEXTS.items()}
    for files in ([], [BE, HBG], [GCG], [BE, HBG, NAP, GCG]):
        only_grids(*files)
        for k, (a, b, lon, lat, *_) in ROWS.items():
            read[f"row {k} with {len(files)}"] = str(check(a, b, [at(a, lon, lat, 100.0)] * 2, tolerance=0.01))
        read[f"swapped with {len(files)}"] = str(check(4979, LAMBERT, (50.85, 4.35, 100.0)))
        read[f"no operation with {len(files)}"] = str(check("EPSG:4258+5621", "EPSG:4258+5709", (5.4, 52.1, 1.0)))
    for name, text in read.items():
        assert not FORBIDDEN.search(text), (name, FORBIDDEN.search(text)[0], text[:200])
        assert "{" not in text or name in _check.TEXTS, (name, text)
    assert len(read) > 250
