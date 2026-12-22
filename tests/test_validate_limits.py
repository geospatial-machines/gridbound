"""A table whose validated area is too small for a pair length: the drawing ends, and says what it found."""
import numpy as np
from gridbound import _validate as V
from gridbound import _table as T


class OneCell:
    """Stands in for a table with one square validated cell of 1 km."""
    header = {"table_version": "T-1"}
    def point_status(self, x, y):
        return np.where((x >= 0) & (x <= 1000) & (y >= 0) & (y <= 1000), T.OK, T.OUTSIDE_VALIDATED)


class Same:
    def apply(self, x, y):
        return np.asarray(x, float), np.asarray(y, float)


def test_drawing_ends(monkeypatch):
    def points(table, rng, n, margin=0.0):
        x, y = rng.uniform(0, 1000, n), rng.uniform(0, 1000, n)
        return x, y, x, y
    monkeypatch.setattr(V, "_points_in_valid_cells", points)
    pairs, counts = V.make_pairs(OneCell(), Same(), Same(), n_per_sep=200, separations=(10.0, 5000.0))
    assert set(np.unique(pairs["sep"])) == {10.0}
    assert (pairs["sep"] == 10.0).sum() == 200
    assert counts["fewer_than_asked"] == {"5000": 0}
    assert counts["drawn"] <= 400 + V.EMPTY_ROUNDS * 400 + 400
