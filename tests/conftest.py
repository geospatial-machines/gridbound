"""Shared fixtures. Tests that compare with PROJ need the grid files, one also the two Natural Earth files; they are skipped
without them. No test reaches the network.

Set GRIDBOUND_GRID_DIR to a folder with PROJ's grids (default: ../data/proj) and
GRIDBOUND_NATURAL_EARTH to ne_10m_admin_0_map_units.zip (default: ../data/naturalearth/...)."""
import os
import shutil
import tempfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
GRID_DIR = Path(os.environ.get("GRIDBOUND_GRID_DIR", ROOT.parent / "data" / "proj"))
NE_ZIP = Path(os.environ.get("GRIDBOUND_NATURAL_EARTH", ROOT.parent / "data" / "naturalearth" / "ne_10m_admin_0_map_units.zip"))

os.environ["PROJ_NETWORK"] = "OFF"
# PROJ also looks for grids in a folder of the user's own. An empty one here, so that no test depends on what is in it.
USER_DIR = tempfile.TemporaryDirectory(prefix="gridbound-tests-", ignore_cleanup_errors=True)        # Windows does not delete a file that is open
os.environ["PROJ_USER_WRITABLE_DIRECTORY"] = USER_DIR.name
import pyproj  # noqa: E402

pyproj.network.set_network_enabled(False)
if GRID_DIR.is_dir():
    pyproj.datadir.append_data_dir(str(GRID_DIR))


def have_grid(name):
    return (GRID_DIR / name).exists()


@pytest.fixture
def grid_dir():
    if not GRID_DIR.is_dir():
        pytest.skip("no grid folder: set GRIDBOUND_GRID_DIR")
    return GRID_DIR


@pytest.fixture
def ne_zip():
    if not NE_ZIP.exists():
        pytest.skip("no Natural Earth file: set GRIDBOUND_NATURAL_EARTH")
    return NE_ZIP


@pytest.fixture
def cached(grid_dir):
    """cached(name, ...) gives the folder a rebuild takes files from, and skips the test where one of these is not in it:
    the rebuild would fetch it. The grids lie in the grid folder, the Natural Earth files in a folder beside it."""
    def folder(*names):
        for n in names:
            if not (grid_dir.parent / n).exists() and not any(grid_dir.parent.glob(f"*/{n}")):
                pytest.skip(f"file not present, and a test does not fetch it: {n}")
        return grid_dir.parent
    return folder


def proj_path(folder, names) -> str:
    """The folders for PROJ to look in: its own, with the database, and a new one with these grid files and no other.
    The database stays where it is: on macOS a process that has opened a second one crashes in every child it starts
    afterwards. Only an installation that keeps grids beside the database gets a copy of that folder without them."""
    folder.mkdir()
    own = Path(pyproj.datadir.get_data_dir().split(os.pathsep)[0])
    grids = {f for f in own.iterdir() if f.suffix.lower() in (".tif", ".gsb", ".gtx")}
    for f in [GRID_DIR / n for n in names] + ([f for f in own.iterdir() if f not in grids] if grids else []):
        try:
            os.symlink(f, folder / f.name)
        except OSError:                                      # a system without links
            shutil.copytree(f, folder / f.name) if f.is_dir() else shutil.copy(f, folder / f.name)
    return str(folder) if grids else os.pathsep.join((str(own), str(folder)))


@pytest.fixture
def only_grids(tmp_path):
    """only_grids(name, ...) leaves PROJ with these grid files and no other, for this test. Without a name it has none, so
    such a test runs everywhere. A file that is not in the grid folder skips the test."""
    before = pyproj.datadir.get_data_dir()

    def give(*names):
        pyproj.datadir.set_data_dir(before)
        for n in names:
            if not have_grid(n):
                pytest.skip(f"grid file not present: {n}")
        pyproj.datadir.set_data_dir(proj_path(tmp_path / f"proj{len(list(tmp_path.iterdir()))}", names))

    yield give
    pyproj.datadir.set_data_dir(before)


@pytest.fixture(autouse=True)
def _nothing_is_fetched(monkeypatch):
    """A file that is not here skips a test. Where one is asked for after all, the test does not fetch it and says so."""
    monkeypatch.setattr("urllib.request.urlopen", lambda *a, **k: pytest.fail("a test asks for a file over the network"))


@pytest.fixture(autouse=True)
def _clean_registry():
    """Tables added by a test with use_tables do not leak into the next test."""
    from gridbound import _query
    before = list(_query._extra_dirs)
    yield
    _query._extra_dirs[:] = before
    _query._index = None
