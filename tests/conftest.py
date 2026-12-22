"""Shared fixtures. Tests that compare with PROJ need the grid files; they are skipped without them.

Set GRIDBOUND_GRID_DIR to a folder with PROJ's grids (default: ../data/proj) and
GRIDBOUND_NATURAL_EARTH to ne_10m_admin_0_map_units.zip (default: ../data/naturalearth/...)."""
import os
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
GRID_DIR = Path(os.environ.get("GRIDBOUND_GRID_DIR", ROOT.parent / "data" / "proj"))
NE_ZIP = Path(os.environ.get("GRIDBOUND_NATURAL_EARTH", ROOT.parent / "data" / "naturalearth" / "ne_10m_admin_0_map_units.zip"))

os.environ["PROJ_NETWORK"] = "OFF"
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


@pytest.fixture(autouse=True)
def _clean_registry():
    """Tables added by a test with use_tables do not leak into the next test."""
    from gridbound import _query
    before = list(_query._extra_dirs)
    yield
    _query._extra_dirs[:] = before
    _query._index = None
