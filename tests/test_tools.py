"""The command-line tools: the rebuild reproduces a shipped table, a local build works, and a file is fetched by its hash."""
import platform
from pathlib import Path

import numpy as np
import pytest

import gridbound
from gridbound import build, rebuild

from conftest import GRID_DIR, have_grid

SHIPPED = Path(gridbound.__file__).parent / "tables"
BUILT_ON = ("Darwin", "arm64")           # the processor the tables were built on; their headers do not record it


def assert_the_same_but_for_rounding(folder):
    """On another kind of processor the last digits of PROJ's positions differ, so a rate that lies at the edge of
    a step can be stored one step (6%) up or down. Nothing else may differ. Seen on Intel code: one cell of
    50,980 in the Dutch table. The limit of one cell in a thousand was set after that was seen."""
    from gridbound._table import Table
    built = sorted(folder.glob("*.gbt"))
    assert len(built) == 4
    for f in built:
        cells = other = 0
        for a, b in zip(Table(SHIPPED / f.name).grids, Table(f).grids):
            has = np.isfinite(a.rate)
            assert np.array_equal(a.valid, b.valid) and np.array_equal(has, np.isfinite(b.rate)), f.name
            step = np.abs(np.log(b.rate[has] / a.rate[has]) / np.log(1.06))
            assert step.max(initial=0.0) < 1.001, f.name
            cells, other = cells + has.sum(), other + (step > 0.5).sum()
        assert other <= cells / 1000, (f.name, other, cells)


def test_rebuild_reproduces_the_shipped_tables(tmp_path, cached, capsys):
    """A rebuild takes both Natural Earth files, also for countries that need one of them."""
    folder = cached("nl_nsgi_rdtrans2018.tif", "fr_ign_ntf_r93.tif", "ne_10m_admin_0_map_units.zip", "ne_10m_admin_1_states_provinces.zip")
    code = rebuild.main(["--work", str(tmp_path), "--cache", str(folder), "--only", "NL", "FR"])
    out = capsys.readouterr().out
    assert "none above its bound" in out, out
    if (platform.system(), platform.machine()) != BUILT_ON:
        assert_the_same_but_for_rounding(tmp_path / "tables")
        return
    assert "0 with other rates" in out, out
    import pyproj
    from gridbound import _table as T
    built = T.read_header(next(SHIPPED.glob("NL-*.gbt")))["built_with"]
    here = dict(proj=pyproj.proj_version_str, pyproj=pyproj.__version__, numpy=np.__version__,
                epsg=pyproj.database.get_database_metadata("EPSG.VERSION"))
    if all(built[k] == v for k, v in here.items()):          # the versions of the build: every byte the same
        assert code == 0 and "0 with the same rates but another header" in out, out
    else:                                                     # other versions: the header records them, so it differs; the rates may not
        assert "4 with the same rates but another header" in out, out


def test_the_comparison_sets_aside_the_version_of_gridbound_and_nothing_else(tmp_path, capsys):
    """A header names the version of gridbound that built the table. The shipped tables keep the version that
    built them, so a rebuild by a later version compares every byte but that one entry."""
    import json
    import zlib
    from gridbound._table import sha256_bytes

    def table(name, version, payload=b"rates", level=9, **more):
        header = dict(built_with=dict(gridbound=version, proj="9.8.1"), key="T", payload_sha256=sha256_bytes(payload), table_version=name, **more)
        text = json.dumps(header, sort_keys=True, ensure_ascii=False).encode()
        (tmp_path / f"{name}.gbt").write_bytes(b"GBT1" + len(text).to_bytes(4, "little") + text + zlib.compress(payload, level))
        return rebuild._manifest(tmp_path, [dict(file=f"{name}.gbt", header=header)])

    def compared(**new):
        shipped = table("T-2", "0.2.0rc1", b"rates", 9)
        assert shipped["T-2.gbt"]["gridbound"] == "0.2.0rc1"
        code = rebuild._compare("shipped", table("T-2", **new), shipped, None, tmp_path)
        return code, capsys.readouterr().out

    code, out = compared(version="0.2.0rc1")
    assert code == 0 and "1 identical, 0 with the same rates but another header" in out
    code, out = compared(version="0.9")
    assert code == 0 and "1 identical (1 of them but for the version of gridbound that the header names), 0 with the same rates" in out
    code, out = compared(version="0.9", kind="another entry of the header")
    assert code == 1 and "0 identical, 1 with the same rates but another header" in out
    code, out = compared(version="0.9", level=1)             # the same rates, packed otherwise: not the same file
    assert code == 1 and "0 identical, 1 with the same rates but another header" in out
    code, out = compared(version="0.9", payload=b"other rates")
    assert code == 1 and "1 with other rates" in out


def test_tables_that_are_not_part_of_the_package_are_not_a_difference(tmp_path, monkeypatch, capsys):
    """The tables of Brazil are built and validated, and the package holds no hashes of them. A reader's rebuild
    says so and ends with status 0. Where their manifest is at hand (the maintainer's), they are compared."""
    import json
    import shutil
    from gridbound._table import read_header
    shipped = next(SHIPPED.glob("BE-*-2.gbt"))               # stands in for a table of Brazil

    def make_region(spec, grid, ne, dest, **options):
        assert spec["pending"]
        dest.mkdir(parents=True, exist_ok=True)
        shutil.copy(shipped, dest)
        return [dict(file=shipped.name, header=read_header(shipped))]

    monkeypatch.setattr(rebuild, "fetch", lambda url, *a, **k: Path(url))
    monkeypatch.setattr(rebuild, "make_region", make_region)
    monkeypatch.setattr(rebuild, "PENDING_DIR", tmp_path / "pending")
    run = lambda: (rebuild.main(["--work", str(tmp_path / "work"), "--only", "BR96z25S"]), capsys.readouterr().out)
    code, out = run()
    assert code == 0 and "tables that are not part of the package: 1 built and validated; there are no hashes to compare them with" in out, out
    (tmp_path / "pending").mkdir()
    known = rebuild._manifest(SHIPPED, [dict(file=shipped.name, header=read_header(shipped))])
    known[shipped.name]["key"] = "BR96z25S"
    (tmp_path / "pending" / "manifest.json").write_text(json.dumps(dict(tables=known)), encoding="utf-8")
    code, out = run()
    assert code == 0 and "compared with the pending tables: 1 identical" in out, out
    known[shipped.name]["payload_sha256"] = "0" * 64
    (tmp_path / "pending" / "manifest.json").write_text(json.dumps(dict(tables=known)), encoding="utf-8")
    code, out = run()
    assert code == 1 and "1 with other rates" in out, out


def test_the_rebuild_runs_without_the_module_resource(tmp_path, monkeypatch, capsys):
    """Python on Windows does not have it. The rebuild then says nothing of the peak of its memory, and all else."""
    import sys
    monkeypatch.setitem(sys.modules, "resource", None)
    monkeypatch.setattr(rebuild, "fetch", lambda url, *a, **k: Path(url))
    monkeypatch.setattr(rebuild, "make_region", lambda spec, *a, **k: [])
    assert rebuild.main(["--work", str(tmp_path / "work"), "--only", "BR96z25S"]) == 0
    out = capsys.readouterr().out
    assert "peak memory" not in out and " GB free" in out, out


def test_local_build_of_a_table_that_does_not_ship(tmp_path, grid_dir, ne_zip):
    if not have_grid("de_adv_BETA2007.tif"):
        pytest.skip("grid file not present")
    a, b = (3550000.0, 5800000.0), (3550500.0, 5800000.0)                  # near Hanover: not in the state grids that ship
    ops = ["DHDN to ETRS89 (3)", "DHDN to ETRS89 (4)", "DHDN to ETRS89 (5)"]
    assert all(gridbound.distance_bound(31467, 25832, op, a, b).bound_m is None for op in ops)
    code = build.main(["--key", "DE", "--source-crs", "EPSG:31467", "--target-crs", "EPSG:25832", "--country", "DEU",
                       "--grid", str(GRID_DIR / "de_adv_BETA2007.tif"), "--natural-earth", str(ne_zip),
                       "--out", str(tmp_path), "--pairs", "2000"])
    assert code == 0 and len(list(tmp_path.glob("DE-*.gbt"))) >= 3
    gridbound.use_tables(tmp_path)
    got = [r for r in (gridbound.distance_bound(31467, 25832, op, a, b) for op in ops) if r.bound_m is not None]
    assert got and all(0 < r.bound_m < 0.05 and r.table_version.startswith("DE-") for r in got)
    assert got[0].relative_to.name == "de_adv_BETA2007.tif"
    assert any(o.source_crs == "EPSG:31467" for o in gridbound.available())


def test_a_land_mask_leaves_nothing_in_the_temporary_folder(ne_zip):
    """pyshp, given a zip, unpacks the shapefile into the temporary folder and leaves it there (10 MB a time;
    this filled a disk). The mask reads the parts from the zip in memory."""
    import os
    import tempfile
    pytest.importorskip("shapefile")
    from gridbound._build import LandMask
    sizes = {8878092, 1124400, 2484, 5}                      # the parts of Natural Earth's map units, as unpacked

    def unpacked():
        with os.scandir(tempfile.gettempdir()) as it:
            return sum(1 for e in it if e.name.startswith("tmp") and e.is_file(follow_symlinks=False) and e.stat().st_size in sizes)

    before = unpacked()
    mask = LandMask(ne_zip, dict(field="ADM0_A3", values=["BEL"]), (2.5, 49.4, 6.5, 51.6))
    assert mask.onshore(4.35, 50.85) and not mask.onshore(2.6, 51.5)          # Brussels; the North Sea
    assert unpacked() == before


def test_a_file_is_fetched_by_its_hash(tmp_path, monkeypatch):
    """A file with the right hash is kept; a damaged one is fetched again; one the server gives with another hash
    is refused and does not stay. No network: the server is a function here."""
    import hashlib
    import io
    from gridbound import _fetch
    asked, right = [], b"a grid"
    sha = hashlib.sha256(right).hexdigest()

    def server(request, timeout):
        asked.append(request.full_url)
        return io.BytesIO(right if request.full_url.endswith("good.tif") else b"another edition")

    monkeypatch.setattr(_fetch.urllib.request, "urlopen", server)
    get = lambda name: _fetch.fetch("https://server.invalid/" + name, sha, tmp_path, log=lambda *a: None)
    assert get("good.tif").read_bytes() == right and len(asked) == 1
    assert get("good.tif").read_bytes() == right and len(asked) == 1        # there already
    (tmp_path / "good.tif").write_bytes(b"a gri")
    assert get("good.tif").read_bytes() == right and len(asked) == 2        # damaged: fetched again
    with pytest.raises(RuntimeError, match="is not the expected"):
        get("other.tif")
    assert not (tmp_path / "other.tif").exists()


def test_the_tool_that_fetches_the_grids_asks_for_every_grid_with_its_hash():
    import importlib.util
    from gridbound._table import read_header
    spec = importlib.util.spec_from_file_location("fetch_grids", Path(__file__).resolve().parent.parent / "tools" / "fetch_grids.py")
    fg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fg)
    files = {url.rsplit("/", 1)[-1]: (folder, sha) for folder, url, sha in fg.wanted()}
    assert len(files) == 36                                                 # 27 grids of the release, seven more for the tests, two of Natural Earth
    assert all(len(sha) == 64 for _, sha in files.values())
    for f in SHIPPED.glob("*.gbt"):
        grid = read_header(f)["reference"]["grid"]
        assert files[grid["name"]] == ("proj", grid["sha256"])
