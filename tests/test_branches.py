"""The formulas behind the interval-checked margin are one smooth branch each. A block that reaches a place
where PROJ's formula is another branch is refused (docs/PROOF.md, section 2)."""
import math

import pytest

pytest.importorskip("mpmath")
from gridbound import _proof as PF  # noqa: E402
from gridbound._proof import Jet, iv  # noqa: E402

LCC = "proj=lcc lat_1=49 lat_2=44 lat_0=46.5 lon_0=3 x_0=700000 y_0=6600000 ellps=GRS80"
UTM = "proj=utm zone=31 ellps=GRS80"


def block(step, lon0, lon1, lat0=45.0, lat1=45.25):
    f = PF.make_projection(step)
    r = math.pi / 180
    return f(Jet.var(iv.mpf([lon0 * r, lon1 * r]), 0), Jet.var(iv.mpf([lat0 * r, lat1 * r]), 1))


def test_a_block_near_the_central_meridian_is_accepted():
    for step in (LCC, UTM):
        x, y = block(step, 2.0, 2.25)
        assert math.isfinite(float(x.c[(0, 0, 0)].b)) and math.isfinite(float(y.c[(0, 0, 0)].b))


def test_a_conic_block_beyond_half_a_turn_is_refused():
    with pytest.raises(PF.OffBranch):                       # PROJ would wrap the longitude difference; the formula does not
        block(LCC, 183.5, 183.75)
    with pytest.raises(PF.OffBranch):                       # the block straddles the place where PROJ wraps
        block(LCC, 182.9, 183.1)


def test_a_transverse_mercator_block_a_quarter_turn_away_is_refused():
    with pytest.raises(PF.OffBranch):                       # cos of the longitude difference is not positive there
        block(UTM, 100.0, 100.25)
    x, y = block(UTM, 3.0 + 360.0 - 2.0, 3.0 + 360.0 - 1.75)   # a whole turn away is the same place: periodic, accepted
    assert math.isfinite(float(x.c[(0, 0, 0)].b))


def test_a_refused_block_gives_no_constants():
    PF._worker_init((LCC, ["proj=cart ellps=GRS80", "proj=helmert x=1 y=2 z=3", "inv proj=cart ellps=GRS80"], UTM))
    r = math.pi / 180
    key, k = PF._worker_block(("far", (183.5 * r, 183.75 * r, 45.0 * r, 45.25 * r), 1e-6))
    assert key == "far" and k is None
    key, k = PF._worker_block(("near", (2.0 * r, 2.25 * r, 45.0 * r, 45.25 * r), 1e-6))
    assert k is not None and k["M2_P"] > 0 and k["m_P"] > 0
