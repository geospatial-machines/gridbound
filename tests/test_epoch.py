"""check on systems that move with the ground: whether the result depends on the date the coordinates hold for, and what pyproj does without one.

The table ROWS was written down before the code, from a separate look at pyproj and a first trial of the rules. The rows run here with the files the
tests fetch. The rest are cases for one rule each. No figure here is a measurement on the ground: each says how far two results of pyproj lie apart."""
import json
import re
from dataclasses import replace

import numpy as np
import pytest
from pyproj import CRS, Geod, Transformer
from pyproj.enums import WktVersion

from gridbound import _check, check
from gridbound import mcp_server as ms
from gridbound.cli import main

from test_check import BE, BEFORE_9_8, FORBIDDEN, ROOT, section
from test_heights import HBG, LAMBERT

NKG, NZ = "eur_nkg_nkgrf17vel.tif", "nz_linz_nzgd2000-20180701.json"
BRUSSELS, SWEDEN, SYDNEY_AND_PERTH = (4.35, 50.85), (15, 60), [(151.2, -33.87), (115.9, -31.9)]
ASK, NONE, AROUND = ("undetermined", "ask_with_epoch"), ("no_grid_known", "none"), ("no_grid_known", "avoid_ballpark")
# EPSG:9000 as the text of the .prj that goes with a Shapefile. Nothing in it says that the system moves.
PRJ = ('GEOGCS["ITRF2014",DATUM["International_Terrestrial_Reference_Frame_2014",SPHEROID["GRS_1980",6378137.0,298.257222101]],'
       'PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]]')

# source, target, points, files; for a tolerance of 0.2 m without a date, and with 2027: status and advice; which route the date counts for, what pyproj takes
# where it gets none ("other": another operation), and the metres that makes (without a date: for 2025); how far the two routes lie apart; the verdict
IN_BRUSSELS = (ASK, "result", "2015", (0.237,), None, "not shown"), (NONE, "result", "2015", (0.285,), None, "not shown")
ROWS = {
    1: (9990, 3812, [BRUSSELS], (), *IN_BRUSSELS),
    2: (3812, 9990, [(649328, 665262)], (), *IN_BRUSSELS),
    3: (PRJ, 3812, [BRUSSELS], (), *IN_BRUSSELS),
    4: (9990, 31370, [BRUSSELS], (), (AROUND, "way", None, None, None, "not shown"), (AROUND, "way", "2015", (0.292,), 107.910, "beyond")),
    5: (9000, 7844, SYDNEY_AND_PERTH, (), (ASK, "result", "2020", (0.287, 0.347), None, "not shown"), (NONE, "result", "2020", (0.402, 0.485), None, "not shown")),
    6: (9990, 10414, [(-75.7, 45.4)], (), (ASK, "result", "2010", (0.283,), None, "not shown"), (NONE, "result", "2010", (0.321,), None, "not shown")),
    7: (9990, 4674, [(-47.9, -15.8)], (), (AROUND, None, None, None, 0.0, "not shown"), (AROUND, None, None, None, 0.0, "not shown")),
    8: (4326, 4258, [BRUSSELS], (), (NONE, None, None, None, None, "not shown"), (NONE, None, None, None, None, "not shown")),
    9: (9000, 7844, [BRUSSELS], (), (("no_grid_known", "check_points"), None, None, None, None, "not shown"), (("no_grid_known", "check_points"), "result", "2020", (0.251,), None, "not shown")),
    10: (9000, 3006, [SWEDEN], (), (("grid_missing", "avoid_ballpark"), "way", None, None, None, "not shown"), (("grid_missing", "avoid_ballpark"), "way", "2015", (0.275,), 0.870, "beyond")),
    11: (9000, 3006, [SWEDEN], (NKG,), (ASK, "result", "other", (0.849,), None, "not shown"), (("grid_used", "none"), "result", "other", (0.894,), None, "not shown")),
    12: (9000, 25832, [(10, 56)], (NKG,), (ASK, "result", "other", (0.273,), None, "not shown"), (("grid_used", "none"), "result", "other", (0.318,), None, "not shown")),
    13: (9989, LAMBERT, [(*BRUSSELS, 100)], (BE, HBG), (ASK, "result", "2015", (0.237,), None, "not shown"), (("grid_used", "none"), "result", "2015", (0.285,), None, "not shown")),
}
STATED = {1: 0.1, 2: 0.1, 3: 0.1, 5: 0.03, 11: 0.02 if BEFORE_9_8 else 0.004, 12: 0.02, 13: 0.13}         # with the date, against the tolerance


def metres(text) -> tuple:
    """The numbers in a sentence of check, in metres."""
    return tuple(float(v.replace(",", "")) / (1000 if unit == "mm" else 1) for v, unit in re.findall(r"([\d.,]+) (mm|m)\b", text))


def said(message) -> tuple:
    """What a message says of the date: the route it counts for, what pyproj takes without one, and the metres that makes."""
    if "The way above depends on the date the coordinates " in message:
        return "way", None, None
    m = re.search(r"Without (?:one|it|a date) pyproj takes (?:another operation, (.+?)|the reference dates? of (?:the operation|its steps), (.+?)), and gives no warning; "
                  r"(?:for 2025, as an example, )?that makes (.+?) at th(?:is|ese) points?", message)
    if not m:
        return None, None, None
    return "way" if "The way above holds for " in message else "result", "other" if m[1] else m[2], metres(m[3])


def by_pyproj(source, target, points, epoch) -> list:
    """How far the result with a date lies from the one without, by pyproj alone: metres along the ellipsoid of the target."""
    t, crs = Transformer.from_crs(source, target, always_xy=True), CRS.from_user_input(target)
    back = Transformer.from_crs(crs.to_2d(), crs.to_2d().geodetic_crs, always_xy=True)
    ends = [back.transform(*out[:2]) for p in points for out in (t.transform(*p), t.transform(*p, tt=epoch))]
    return [Geod(a=crs.ellipsoid.semi_major_metre, rf=crs.ellipsoid.inverse_flattening).inv(*a, *b)[2] for a, b in zip(ends[::2], ends[1::2])]


def one(source, target, point, epoch=None, tolerance=None):
    r = check(source, target, point, tolerance, epoch=epoch)
    assert len(r.groups) == 1 and r.status == r.groups[0].status and r.epoch == epoch
    return r, r.groups[0]


# --------------------------------------------------------------------------------------------------------- the rows
@pytest.mark.parametrize("epoch", [None, 2027])
@pytest.mark.parametrize("k", ROWS)
def test_row(k, epoch, only_grids):
    source, target, points, files, *want = ROWS[k]
    only_grids(*files)
    (status, advice), route, takes, makes, apart, verdict = want[epoch is not None]
    r, g = one(source, target, points if len(points) > 1 else points[0], epoch, 0.2)
    assert (g.status, g.advice) == (status, advice) and r.position_verdict == verdict
    assert r.position_difference_m == ((apart if apart is None else pytest.approx(apart, abs=0.002)),) * len(points)
    of, without, numbers = said(g.message)
    assert (of, without) == (route, takes) and numbers == (makes and pytest.approx(makes, abs=0.002))
    if of == "result":                                       # the figure is pyproj's own
        own = by_pyproj(source, target, points, epoch or 2025)
        assert numbers == pytest.approx((min(own), max(own))[:len(numbers)], abs=0.0006)
    if status == "undetermined":                             # nothing that reads as an answer
        assert g.operation is None and g.alternative is None and g.kind is None and "stated" not in g.message and r.height_change_m in (None, (None,))
    if epoch and k in STATED:
        assert g.operation.accuracy_m == pytest.approx(STATED[k]) and f"the operation in use is stated at {STATED[k]:g} m, which is within it" in g.message
    if epoch and k == 13:
        assert g.height == "converted" and r.height_change_m == (pytest.approx(-42.850, abs=0.002),)


def test_the_sentences_word_for_word(only_grids):
    """The first is the one of row 1. The last sentence before the tolerance says what to do."""
    only_grids()
    ask = ("The result depends on the date the coordinates in ITRF2020 hold for, as a rule the date of the measurement, and none was given. Without one pyproj takes the reference date of the "
           "operation, 2015, and gives no warning; for 2025, as an example, that makes 0.237 m at this point. Ask again with that date as a year with decimals, as in epoch=2026.99.")
    assert one(9990, 3812, BRUSSELS)[1].message == ask == one(3812, 9990, (649328, 665262))[1].message == one(PRJ, 3812, BRUSSELS)[1].message.replace("ITRF2014", "ITRF2020")
    dated = one(9990, 3812, BRUSSELS, 2027)[1].message
    assert dated.endswith(" The result holds for 2027: give pyproj the same date, as in x, y, t = transformer.transform(x, y, tt=2027). Without it pyproj takes the reference date of the "
                          "operation, 2015, and gives no warning; that makes 0.285 m at this point.")
    way = one(9990, 31370, BRUSSELS)
    assert way[1].message.endswith(" The way above depends on the date the coordinates in ITRF2020 hold for, as a rule the date of the measurement, and none was given: ask again with that date "
                                   "as a year with decimals, as in epoch=2026.99.")
    assert way[0].position_reason == ("No number without the date the coordinates hold for: one of the two routes depends on it. Ask again with epoch.",)
    assert " The way above holds for 2027: give pyproj the same date there, in both steps, as in x, y, t = transformer.transform(x, y, tt=2027). " in one(9990, 31370, BRUSSELS, 2027)[1].message


def test_another_operation_is_named(only_grids):
    only_grids(NKG)
    said = "pyproj takes another operation, Ballpark geographic offset from ITRF2014 to SWEREF99, and gives no warning"
    assert f"Without one {said}; for 2025, as an example, " in one(9000, 3006, SWEDEN)[1].message and f"Without it {said}; that makes 0.894 m at this point." in one(9000, 3006, SWEDEN, 2027)[1].message


# --------------------------------------------------------------------------------------------------- the rules, one by one
@pytest.mark.parametrize("value", ["2027", "2026-12-29", True, [2027.0], (2027, 2027), np.array([2027.0, 2027.0]), 1899.99, 2100.01, float("nan"), float("inf"), 20270101, -2027])
def test_what_is_no_date(value, only_grids):
    only_grids()
    for pair in ((9990, 3812), (31370, 3812)):               # also where it would play no part
        with pytest.raises(ValueError, match=r"epoch must be one date for all points, as a year with decimals from 1900 to 2100"):
            check(*pair, BRUSSELS, epoch=value)


@pytest.mark.parametrize("value", [1900, 2100, 2026.99, np.float64(2026.99), np.int64(2027)])
def test_what_is_a_date(value, only_grids):
    only_grids()
    r = check(9990, 3812, BRUSSELS, epoch=value)
    assert type(r.epoch) is float and r.epoch == value and r.as_dict()["epoch"] == value and f"tt={value:g})" in r.groups[0].message


def test_a_system_moves_by_the_name_of_its_datum(only_grids):
    """A .prj, WKT1 and WKT2:2015 lose the word DYNAMIC. PROJ applies the yearly rates all the same, so check does not go by the text."""
    only_grids()
    asked = (9990, 9989, 9000, 7912, 10606, 4326, 4979, 3857, 4258, 3812, 31370, LAMBERT, 7844, 10414, 4674, 2193)          # 10606 is WGS 84 (G2296); EPSG:4326 stands for all realisations
    assert [c for c in asked if _check._moves(CRS.from_user_input(c))] == [9990, 9989, 9000, 7912, 10606]
    plain = check(9000, 3812, BRUSSELS, epoch=2027).groups[0]
    for form in (WktVersion.WKT1_ESRI, WktVersion.WKT1_GDAL, WktVersion.WKT2_2015):
        text = CRS.from_epsg(9000).to_wkt(form)
        assert "DYNAMIC" not in text
        assert one(text, 3812, BRUSSELS)[1].advice == "ask_with_epoch"
        dated = one(text, 3812, BRUSSELS, 2027)[1]
        assert dated.operation == plain.operation and dated.message == plain.message
    own = CRS.from_wkt(PRJ.replace("International_Terrestrial_Reference_Frame_2014", "My frame").replace('"ITRF2014"', '"My system"'))
    assert not _check._moves(own) and check(own, 3812, BRUSSELS).groups[0].advice != "ask_with_epoch"             # a name PROJ does not know


def test_without_yearly_rates_a_date_changes_nothing(only_grids):
    """Between two systems that do not move, with a grid, without one, and by a ballpark operation with a way around it: one sentence more, and the rest is the same."""
    only_grids(BE)
    for pair, points in (((31370, 3812), (152287, 176569)), ((4258, 31370), [BRUSSELS, (4.4, 50.9)]), ((4275, 4171), (2.35, 48.85)), ((4267, 4617), (-75.7, 45.4)), ((4230, 4326), (2.35, 48.85))):
        plain, dated = check(*pair, points, 0.2), check(*pair, points, 0.2, epoch=2027)
        assert plain.epoch is None and dated.epoch == 2027 and len(plain.groups) == len(dated.groups)
        assert {k: v for k, v in dated.as_dict().items() if k not in ("epoch", "groups")} == {k: v for k, v in plain.as_dict().items() if k not in ("epoch", "groups")}
        for g, h in zip(plain.groups, dated.groups):
            assert re.sub(r" The date, 2027, plays no part here\.( EPSG:4326 stands for all realisations of [^.]*\.)?", "", h.message) == g.message != h.message
            assert replace(h, message="") == replace(g, message="")


# source, target, point, files; without a date and with 2027: status and advice; what pyproj takes where it gets none; the name of a system that this PROJ does list as a moving one
BETWEEN = "PROJ lists neither system as one in which coordinates move with the ground, but it applies yearly rates between them."
STILL = {
    "through an ITRF": (9067, 9069, BRUSSELS, (), ASK, NONE, "2000 and 2010", None) if BEFORE_9_8 else (10414, 10959, (-50, 65), (), ASK, NONE, "2010 and 2021.6164", None),
    "and back": (10571, 9063, (10.95, 59), (), ASK, NONE, "1989 and 2015", None if BEFORE_9_8 else "ETRF2020 and ETRF93"),
    "by a file with velocities": (9069, 4619, SWEDEN, (NKG,), ASK, ("grid_used", "none"), "other", None if BEFORE_9_8 else "ETRF2014"),
}


@pytest.mark.parametrize("name", STILL)
def test_yearly_rates_between_two_systems_that_do_not_move(name, only_grids):
    """PROJ can go from one to the other through an ITRF. Without a date it takes each step at its own reference date, and the result lies elsewhere than for any date."""
    source, target, point, files, *want, takes, listed = STILL[name]
    only_grids(*files)
    assert [_check._moves(CRS.from_epsg(c)) for c in (source, target)] == [bool(listed)] * 2 if name != "by a file with velocities" else not _check._moves(CRS.from_epsg(target))
    for epoch, (status, advice) in zip((None, 2027), want):
        r, g = one(source, target, point, epoch, 0.2)
        assert (r.status, g.advice) == (status, advice) and r.position_difference_m == (None,)
        assert said(g.message) == ("result", takes, pytest.approx(by_pyproj(source, target, [point], epoch or 2025), abs=0.0006)) and said(g.message)[2][0] > 0.05
        if epoch is None:
            assert g.operation is None and "stated" not in g.message
            assert (f" the coordinates in {listed} hold for, " if listed else " the coordinates hold for, ") in g.message
            assert (f", and none was given. {BETWEEN} Without a date pyproj takes " in g.message) != bool(listed) and (BETWEEN in g.message) != bool(listed)
    d = ms.check_transformation(source, target, [list(point)] * 2, tolerance=0.05)
    assert len(json.dumps(d, indent=2)) < 4000 and d["groups"][0]["message"] and not FORBIDDEN.search(json.dumps(d))


def test_the_way_between_two_systems_that_do_not_move(only_grids):
    """From NAD83(2011) to NAD83(CSRS)v4 the way around the ballpark operation goes through ITRF96. Without a date it was 0.237 m from the operation in use, with one it is 0.030 or 0.058 m."""
    only_grids()
    point = (-68, 46.5)
    r, g = one(6318, 8246, point, tolerance=0.2)
    assert (r.status, g.advice, r.position_verdict) == ("grid_missing", "avoid_ballpark", "not shown") and r.position_difference_m == (None,) and "The way above is stated at" not in g.message
    assert (" The way above depends on the date the coordinates hold for, as a rule the one that comes with them, such as 2010.0 for NAD83(2011), and none was given: ask again with that date as a year with decimals, "
            f"as in epoch=2026.99. {BETWEEN} ") in g.message and r.position_reason == (_check.TEXTS["none_needs_date"],)
    r, g = one(6318, 8246, point, 2027, 0.2)
    first, second = (eval(code, {"Transformer": Transformer}) for code in g.way)
    direct, places = Transformer.from_crs(6318, 8246, always_xy=True).transform(*point), []
    for date in ({}, dict(tt=2010), dict(tt=2027)):
        x, y, *t = first.transform(*point, **date)
        places.append(second.transform(x, y, **date)[:2])
    apart = [Geod(ellps="GRS80").inv(*p, *q)[2] for p, q in (*((direct, place) for place in places), places[::2])]
    assert apart == pytest.approx([0.237, 0.030, 0.058, 0.220], abs=0.0006)       # the first three stand in the change log
    assert r.position_difference_m == (pytest.approx(apart[2], abs=1e-5),) and r.position_verdict == "within" and said(g.message) == ("way", "1997, 2010 and 2015", (pytest.approx(apart[3], abs=0.0006),))
    d = ms.check_transformation(6318, 8246, [[point[0] + 1e-7 * k, point[1]] for k in range(1200)], tolerance=0.05, epoch=2026.99)          # one of the longest answers there is
    assert len(d["groups"]) == 1 and len(json.dumps(d, indent=2)) < 4000 and d["groups"][0]["relative_to"] == {"operation": "as way_gives"}


def test_the_date_that_comes_with_the_coordinates(only_grids):
    """From NAD83(PA11) to NAD83(2011) in Hawaii. Coordinates in both come with 2010.0, whenever they were measured. For that date pyproj gives what it gives without one, and for the
    date of a measurement another place. So the sentence does not ask for that."""
    only_grids()
    point = (-157.8, 21.3)
    assert by_pyproj(6322, 6318, [point], 2010) == pytest.approx([0], abs=1e-6) and by_pyproj(6322, 6318, [point], 2027) == pytest.approx([1.372], abs=0.0006)
    r, g = one(6322, 6318, point, tolerance=0.2)
    assert (r.status, g.advice) == ASK and "of the measurement" not in g.message and g.message.startswith(
        f"The result depends on the date the coordinates hold for, as a rule the one that comes with them, such as 2010.0 for NAD83(2011), and none was given. {BETWEEN} Without a date ")
    for epoch, makes in ((2010, 0), (2027, 1.372)):
        assert said(one(6322, 6318, point, epoch)[1].message) == ("result", "2010", (pytest.approx(makes, abs=0.0006),))
    assert " for 2010 what it gives without a date, and for 2027 a place 1.372 m away." in (ROOT / "docs/USE.md").read_text(encoding="utf-8")


def test_the_date_can_be_the_reference_date(only_grids):
    """With 2015 the result is the one pyproj gives without a date. It counts all the same: a date ten years earlier gives another."""
    only_grids()
    [value] = by_pyproj(9990, 3812, [BRUSSELS], 2015)
    message = one(9990, 3812, BRUSSELS, 2015)[1].message
    assert value < 1e-6 and " The result holds for 2015: " in message and message.endswith("and gives no warning; that makes 0 mm at this point.")


def test_two_systems_that_both_move(only_grids):
    """ITRF2014 and ITRF2020 drift apart by some tenths of a millimetre a year. That is more than check calls the same place."""
    only_grids()
    r, g = one(9000, 9990, BRUSSELS)
    assert (g.status, g.advice) == ASK and " the coordinates in ITRF2014 and ITRF2020 hold for" in g.message and said(g.message)[2] == pytest.approx((0.0017,), abs=0.0002)
    assert "holds for 2027" in one(9000, 9990, BRUSSELS, 2027)[1].message and one(9990, 9990, BRUSSELS)[0].status == "no_datum_change"
    assert "The date, 2027, plays no part here." in one(9990, 9990, BRUSSELS, 2027)[1].message


def test_where_the_date_plays_no_part(only_grids):
    """Three sentences: that it does not; that the movement is then not in the result; and with WGS 84, which stands for all its realisations, how to ask."""
    only_grids()
    none, left_out = "The date, 2027, plays no part here.", "Coordinates in ITRF2020 move with the ground and those in SIRGAS 2000 do not, so that movement is not in the result."
    assert f" {none} {left_out} " in one(9990, 4674, (-47.9, -15.8), 2027)[1].message
    wgs = "EPSG:4326 stands for all realisations of WGS 84 together; coordinates in an ITRF are asked with that system, for example EPSG:9990 for ITRF2020."
    for pair in ((4326, 4258), (3857, 4258), (4258, 32631)):
        message = one(*pair, BRUSSELS if pair[0] != 3857 else (484239, 6594217), 2027)[1].message
        assert f" {none} {wgs}" in message and "move with the ground" not in message
    message = one(31370, 3812, (152287, 176569), 2027)[1].message
    assert none in message and wgs not in message and "move with the ground" not in message


def test_the_points_come_first(only_grids):
    """Longitude and latitude swapped, or a point far from the area of the operation: without a date the answer is the one about the points. A cloud with both is split."""
    only_grids()
    r = check(9000, 7844, [*SYDNEY_AND_PERTH, BRUSSELS])
    assert [(g.points, g.advice, g.outside_area) for g in r.groups] == [((0, 1), "ask_with_epoch", False), ((2,), "check_points", True)]
    assert "date" not in r.groups[1].message and one(9000, 7844, BRUSSELS)[1].message == r.groups[1].message


def test_a_cloud_is_answered_as_every_point_by_itself(only_grids):
    """In and around the Nordic countries, with the file: where it has a value, where it has none, and beyond the area of SWEREF99."""
    only_grids(NKG)
    rng = np.random.default_rng(39)
    points = np.column_stack([rng.uniform(5, 32, 10), rng.uniform(52, 72, 10)]).tolist()
    say = lambda g: (g.status, g.advice, g.operation, g.alternative, g.ballpark, g.outside_area, g.no_grid_value, g.way_gives)
    for epoch in (None, 2027):
        r = check(9000, 3006, points, epoch=epoch)
        cloud = {i: say(g) for g in r.groups for i in g.points}
        assert len(set(cloud.values())) > 1
        for i, p in enumerate(points):
            alone = check(9000, 3006, p, epoch=epoch)
            assert say(alone.groups[0]) == cloud[i] and alone.position_difference_m == (r.position_difference_m[i] and pytest.approx(r.position_difference_m[i], abs=1e-6),)


def test_a_way_without_a_grid_is_only_as_good_as_it_is_stated(only_grids):
    """Two routes that lie 0 mm apart, and the one that is compared with is stated at 3.01 m, or at 1 m: "within" would say more than there is. With a grid nothing changes."""
    only_grids()
    r, g = one(9990, 4674, (-47.9, -15.8), tolerance=0.2)
    assert r.position_difference_m == (0.0,) and r.position_verdict == "not shown" and g.allowance_m == _check.ALLOWANCE_M
    assert " position not shown, because a difference is closer to it than 3.01 m, at which the way above is itself stated; " in g.message
    assert one(9990, 4674, (-47.9, -15.8), tolerance=3.0)[0].position_verdict == "not shown" and one(9990, 4674, (-47.9, -15.8), tolerance=3.02)[0].position_verdict == "within"
    r, g = one(9990, 31370, BRUSSELS, 2027, tolerance=107.7)
    assert r.position_verdict == "not shown" and "closer to it than 0.3 m, at which the way above is itself stated" in g.message      # 107.910 m apart, and the way at 0.3 m
    assert one(9990, 31370, BRUSSELS, 2027, tolerance=107.5)[0].position_verdict == "beyond" and one(9990, 31370, BRUSSELS, 2027, tolerance=108.3)[0].position_verdict == "within"


def test_the_files_of_new_zealand(only_grids):
    """The .json refers to 32 more files. `pyproj sync --file` takes a part of a name, so one command fetches them all; with the whole name it fetches the .json alone, and PROJ
    cannot use the operation then."""
    only_grids()
    for epoch in (None, 2027):
        r, g = one(9990, 2193, (174.8, -41.3), epoch, 0.2)
        assert (g.status, g.advice, r.position_verdict) == ("grid_missing", "avoid_ballpark", "not shown") and [f.name for f in g.alternative.grids] == [NZ]
        assert (" `pyproj sync --file nz_linz_nzgd2000` fetches it (start Python again after that). That file refers to others, and this command fetches them as well. "
                "Run check again once it is there") in g.message and g.message.count("pyproj sync") == 1
    assert " The date, 2027, plays no part in what pyproj gives here, but it does in the operation with the missing grid. " in g.message
    assert " The operation with the missing grid depends on the date the coordinates in ITRF2020 hold for, " in one(9990, 2193, (174.8, -41.3))[1].message


# ------------------------------------------------------------------------------------------------------ the way to do it
@pytest.mark.parametrize("point, example", [((*BRUSSELS,), "x, y, t = transformer.transform(x, y, tt=2027)"), ([BRUSSELS, (4.4, 50.9)], "x, y, t = transformer.transform(x, y, tt=[2027] * len(x))"),
                                            ((*BRUSSELS, 100.0), "x, y, z, t = transformer.transform(x, y, z, tt=2027)"),
                                            ([(*BRUSSELS, 100.0), (4.4, 50.9, 90.0)], "x, y, z, t = transformer.transform(x, y, z, tt=[2027] * len(x))")])
def test_the_example_in_the_message_runs_as_it_stands(point, example, only_grids):
    """One point, a list of them, and with a height: pyproj wants a list of dates for a list of points, and hands the date back as the last number."""
    only_grids()
    source, target = (9989, 4937) if len(np.ravel(point)) % 3 == 0 and np.shape(point)[-1] == 3 else (9990, 3812)
    message = check(source, target, point, epoch=2027).groups[0].message
    assert f" as in {example}. " in message
    transformer = Transformer.from_crs(source, target, always_xy=True)
    columns = [list(c) for c in np.transpose(point)] if np.ndim(point) == 2 else list(point)
    names = {"transformer": transformer, **dict(zip("xyz", columns))}
    exec(example, names)
    without = transformer.transform(*columns)
    assert np.all(np.asarray(names["t"]) == 2027) and np.hypot(*(np.subtract(names[n], v) for n, v in zip("xy", without))).max() > 1e-6


def test_the_way_in_two_steps_runs_with_the_date(only_grids):
    """The code check names for the way, with the date in both steps, gives the 107.910 m of row 4. With the date in the first step only it would not."""
    only_grids()
    r, g = one(9990, 31370, BRUSSELS, 2027)
    first, second = (eval(code, {"Transformer": Transformer}) for code in g.way)
    x, y, t = first.transform(*BRUSSELS, tt=2027)
    x, y, t = second.transform(x, y, tt=t)
    direct = Transformer.from_crs(9990, 31370, always_xy=True).transform(*BRUSSELS)
    assert np.hypot(x - direct[0], y - direct[1]) == pytest.approx(r.position_difference_m[0], rel=2e-4) == pytest.approx(107.910, abs=0.03)


# ---------------------------------------------------------------------------------------------- the command line and the server
def test_the_command_line_takes_the_date(only_grids, capsys):
    only_grids()
    assert main(["check", "9990", "3812", "4.35", "50.85", "--epoch", "2026.99"]) == 0 and capsys.readouterr().out == f"{check(9990, 3812, BRUSSELS, epoch=2026.99)}\n"
    assert main(["check", "9990", "3812", "4.35", "50.85", "--epoch", "2026.99", "--json"]) == 0 and json.loads(capsys.readouterr().out)["epoch"] == 2026.99
    assert main(["check", "9990", "3812", "4.35", "50.85"]) == 1 and "undetermined; advice: ask_with_epoch\n" in capsys.readouterr().out
    for text, says in (("29-12-2026", "invalid float value"), ("3000", "epoch must be one date for all points")):
        with pytest.raises(SystemExit) as e:
            main(["check", "9990", "3812", "4.35", "50.85", "--epoch", text])
        assert e.value.code == 2 and says in capsys.readouterr().err


def test_the_server_takes_the_date(only_grids):
    only_grids()
    asks = ms.check_transformation(9990, 3812, [list(BRUSSELS)], tolerance=0.2)
    assert asks["groups"][0]["advice"] == "ask_with_epoch" and asks["epoch"] is None and "Ask again with that date" in asks["groups"][0]["message"]
    dated = ms.check_transformation(9990, 3812, [list(BRUSSELS)], tolerance=0.2, epoch=2026.99)
    assert dated["epoch"] == 2026.99 and dated["status"] == "no_grid_known" and "The result holds for 2026.99: " in dated["groups"][0]["message"]
    assert "do not guess" in ms.check_transformation.__doc__


def test_an_answer_with_a_date_stays_short(only_grids):
    """Under 4,000 characters for one group, as without one."""
    for k in (1, 4, 5, 9, 10, 11, 13):
        a, b, [p, *_], files, *_ = ROWS[k]
        only_grids(*files)
        for epoch in (None, 2026.99):
            for n in (1, 1200):
                points = (np.array([p] * n, dtype=float) + np.outer(np.arange(n), [1e-7, *[0] * (len(p) - 1)])).tolist()
                d = ms.check_transformation(a, b, points, tolerance=0.05, epoch=epoch)
                assert len(d["groups"]) == 1 and len(json.dumps(d, indent=2)) < 4000 and d["groups"][0]["message"], (k, n, epoch)


# --------------------------------------------------------------------------------------------------------------- the words
def test_the_words_about_the_date(only_grids):
    """What check says of PROJ, pyproj and EPSG has none of the words the other sentences do without."""
    read = {}
    for k, (a, b, points, files, *_) in {**ROWS, "New Zealand": (9990, 2193, [(174.8, -41.3)], ())}.items():
        only_grids(*files)
        for epoch in (None, 2027):
            read[f"row {k} in {epoch}"] = str(check(a, b, points * 2, tolerance=0.2, epoch=epoch))
    for name, text in read.items():
        assert not FORBIDDEN.search(text), (name, FORBIDDEN.search(text)[0], text[:200])
        assert "{" not in text and "None" not in text, (name, text)
    assert len(read) == 28


def test_the_examples_in_the_documents(only_grids, capsys):
    """The Python and the command under "The date of the measurement" in docs/USE.md, the link in the README and the lines in the change log are run, and the values beside them compared."""
    only_grids()
    use, readme, changes = ((ROOT / name).read_text(encoding="utf-8") for name in ("docs/USE.md", "README.md", "CHANGELOG.md"))
    part = section(use, "## Which operation do I get")
    part = part[part.index("### The date of the measurement"):]
    first, second, two_steps, _ = (block.split("```")[0] for block in part.split("```python\n")[1:])
    names = {"check": check}
    exec(first, names)
    r = names["r"]
    assert (r.status, r.groups[0].operation.accuracy_m, r.epoch) == ("no_grid_known", 0.1, 2026.99) and all(f'# {v}' in first for v in ('"no_grid_known"', "0.1", "2026.99"))
    assert '"ask_with_epoch"' in first and check(9990, 3812, BRUSSELS).groups[0].advice == "ask_with_epoch"
    exec(second, names)
    plain = names["transformer"].transform(*BRUSSELS)
    assert np.hypot(names["x"] - plain[0], names["y"] - plain[1]) == pytest.approx(0.284, abs=0.0006) and names["t"] == 2026.99 and "0.284 m from the result without tt" in second
    exec(two_steps, names)
    way = check(9990, 31370, BRUSSELS, epoch=2026.99).groups[0]
    assert [code.split(", always_xy")[0] for code in way.way] == ['Transformer.from_crs("EPSG:9990", "EPSG:9067"', 'Transformer.from_crs("EPSG:9067", "EPSG:31370"']         # the way in the document is the one check names
    plain = Transformer.from_crs(9990, 31370, always_xy=True).transform(*BRUSSELS)
    assert np.hypot(names["x"] - plain[0], names["y"] - plain[1]) == pytest.approx(107.9, abs=0.1) and names["t"] == 2026.99
    command = re.search(r"`gridbound (check 9990 [^`]*--epoch 2026.99)`", part)[1]
    assert main(command.split()) == 0 and capsys.readouterr().out == f"{r}\n"
    assert "/docs/USE.md#the-date-of-the-measurement" in readme[:readme.index("distance_bound")]
    exec(section(changes, "## 0.6.0").split("```python\n")[1].split("```")[0], names)
    assert names["r"].groups[0].message == r.groups[0].message and " that makes 0.284 m at this point." in r.groups[0].message
    if not BEFORE_9_8:                                       # GR96(2021) is not in the database of PROJ 9.5.1
        assert by_pyproj(10414, 10959, [(-50, 65)], 2027) == pytest.approx([0.29], abs=0.005) and "that makes 0.29 m for a date of 2027 (EPSG:10414 and 10959, " in part
    points = dict(zip(("Brussels", "Sydney", "Perth"), (said(check(9990 if a == 3812 else 9000, a, p).groups[0].message)[2][0] / years for a, p, years in ((3812, BRUSSELS, 10), (7844, SYDNEY_AND_PERTH[0], 5), (7844, SYDNEY_AND_PERTH[1], 5)))))
    assert points["Brussels"] == pytest.approx(0.024, abs=0.0005) and 0.055 < points["Sydney"] < points["Perth"] < 0.075          # "2.4 cm a year in Brussels, and 6 to 7 cm in Perth and Sydney"


def test_the_example_with_geopandas(only_grids):
    """The one under "The date of the measurement" in docs/USE.md, where GeoPandas is installed: `to_crs` takes no date, and the function in the example gives pyproj one."""
    gpd = pytest.importorskip("geopandas", reason="GeoPandas is not installed, and its example not run")
    only_grids()
    use = (ROOT / "docs/USE.md").read_text(encoding="utf-8")
    [code] = [block.split("```")[0] for block in use[use.index("### The date of the measurement"):].split("```python\n")[1:] if "import geopandas" in block]
    names = {}
    exec(code, names)
    want = Transformer.from_crs(9990, 3812, always_xy=True).transform([4.35, 4.4], [50.85, 50.9], tt=[2026.99] * 2)
    assert names["new"].crs == CRS.from_epsg(3812) and np.array([names["new"].x, names["new"].y]) == pytest.approx(np.array(want[:2]), abs=1e-6)
    assert names["points"].to_crs(3812).distance(names["new"]).tolist() == pytest.approx([0.284, 0.284], abs=0.001) and isinstance(names["new"], gpd.GeoSeries)
