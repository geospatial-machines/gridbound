"""The command line: the same answers as the Python functions, no number where there is no bound."""
import json
import os
import subprocess
import sys

import gridbound as gb
from gridbound.cli import main

BE = ["31370", "3812", "BD72 to ETRS89 (2)"]
A, B = (105000.0, 195000.0), (105100.0, 195000.0)


def run(capsys, *argv):
    code = main(list(argv))
    return code, capsys.readouterr().out


def test_bound_matches_the_library(capsys):
    code, out = run(capsys, "bound", *BE, "105000", "195000", "105100", "195000", "--json")
    d = json.loads(out)
    r = gb.distance_bound(31370, 3812, "BD72 to ETRS89 (2)", A, B)
    assert code == 0 and d["bound"] == r.bound and d["unit"] == "m" and d["kind"] == r.kind
    assert d["relative_to"]["sha256"] == r.relative_to.sha256 and d["table_version"] == r.table_version
    assert "not to the ground" in d["bound_is"]


def test_the_operation_can_be_given_by_code_and_the_text_says_what_the_bound_is(capsys):
    code, out = run(capsys, "bound", "EPSG:31370", "EPSG:3812", "15928", "105000", "195000", "105100", "195000", "--tolerance", "0.01")
    assert code == 0 and "bound on the distance error" in out and "not to the ground" in out and "within 0.01 m?" in out and "yes" in out


def test_direction_and_area(capsys):
    code, out = run(capsys, "bound", *BE, "105000", "195000", "105100", "195000", "--direction", "--json")
    assert code == 0 and json.loads(out)["unit"] == "rad"
    code, out = run(capsys, "area", *BE, "105000", "195000", "105100", "195000", "105100", "195100", "105000", "195100", "--json")
    d = json.loads(out)
    r = gb.area_bound(31370, 3812, 15928, [A, B, (105100.0, 195100.0), (105000.0, 195100.0)])
    assert code == 0 and d["unit"] == "m2" and d["bound"] == r.bound and d["area_m2"] == r.area_m2


def test_no_bound_prints_no_number(capsys):
    code, out = run(capsys, "bound", *BE, "105000", "195000", "5000", "195000")           # the second point is far outside
    assert code == 1 and out.startswith("no bound: ") and not any(ch.isdigit() for ch in out)
    code, out = run(capsys, "bound", *BE, "105000", "195000", "5000", "195000", "--json")
    d = json.loads(out)
    assert code == 1 and d["bound"] is None and d["reason"] and d["kind"] is None and d["rate_ppm"] is None
    code, out = run(capsys, "bound", "31370", "4326", "anything", "1", "2", "3", "4")
    assert code == 1 and "no table for this pair of systems" in out


def test_a_name_the_code_page_cannot_write(tmp_path):
    """Côte d'Ivoire, in a pipe that takes ASCII only, as a code page of Windows may lack a letter: a "?" in its place, and no end by it."""
    env = {**os.environ, "PYTHONIOENCODING": "ascii"}
    r = subprocess.run([sys.executable, "-m", "gridbound.cli", "check", "4142", "4326", "7", "-5"], capture_output=True, text=True, env=env)
    assert r.returncode == 0 and "C?te d'Ivoire" in r.stdout and r.stderr == "", r.stderr[-300:]


def test_list(capsys):
    code, out = run(capsys, "list", "--json")
    ops = json.loads(out)
    assert code == 0 and len(ops) == len(gb.available())
    be = [o for o in ops if o["source_crs"] == "EPSG:31370" and o["target_crs"] == "EPSG:3812"]
    assert be and be[0]["operation"] == "BD72 to ETRS89 (2)" and be[0]["kind"] in ("interval-checked", "empirically validated")
    code, out = run(capsys, "list")
    lines = out.strip().splitlines()
    left_aside = sum(not o.same_operation_in_proj for o in gb.available())     # with another PROJ than the build's, some may be
    assert code == 0 and f"{len(ops)} operations" in lines
    assert lines[-1] == f"{len(ops)} operations" if not left_aside else lines[-1].startswith(f"{left_aside} of them give no bound")


def test_list_between_two_systems(capsys):
    _, everything = run(capsys, "list")
    for asked, n in ((["31370"], 1), (["EPSG:26710", "32610"], 4), (["31467", "25832"], 1)):
        code, out = run(capsys, "list", *asked)
        *lines, last = [line for line in out.splitlines() if "give no bound with the PROJ installed here" not in line]
        assert code == 0 and last == f"{n} operation{'s' if n > 1 else ''}" and len(lines) == n and all(line in everything.splitlines() for line in lines), asked
    code, out = run(capsys, "list", "26710", "32610", "--json")
    ops = json.loads(out)
    assert code == 0 and [o["grid_rank"] for o in ops if o["operation_code"] == "EPSG:1175"] == [1, 2] and all(o in json.loads(run(capsys, "list", "--json")[1]) for o in ops)


def test_list_where_there_is_no_table_says_what_there_is(capsys):
    code, out = run(capsys, "list", "31370", "4326")
    assert code == 1 and "no table for this pair of systems" in out and "EPSG:3812" in out and "gridbound check" in out
    code, out = run(capsys, "list", "31370", "4326", "--json")
    assert code == 1 and json.loads(out)["instead"]["targets_with_a_table"] == ["EPSG:3812"]
    code, out = run(capsys, "list", "4326")
    assert code == 1 and "no table from this source_crs" in out and "gridbound check" in out
