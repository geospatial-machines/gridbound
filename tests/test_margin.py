"""The rate per cell: exact for a bilinear field on a parallelogram, and never below the truth for a smooth one."""
import numpy as np

from gridbound._build import cell_rates


def lattice(ny, nx, f):
    j, i = np.meshgrid(np.arange(2 * ny + 1) / 2.0, np.arange(2 * nx + 1) / 2.0, indexing="ij")
    return f(i, j)


def test_bilinear_field_on_a_parallelogram_has_no_margin():
    ny, nx = 6, 7
    X = lattice(ny, nx, lambda i, j: 400.0 * i + 30.0 * j)          # cells of about 400 m by 700 m, skewed
    Y = lattice(ny, nx, lambda i, j: -20.0 * i + 700.0 * j)
    # D bilinear in each cell and continuous: bilinear in (i, j) globally
    DE = lattice(ny, nx, lambda i, j: 1e-3 * i + 2e-3 * j + 5e-4 * i * j)
    DN = lattice(ny, nx, lambda i, j: -2e-3 * i + 1e-3 * j - 3e-4 * i * j)
    rate, sigma, big, cen = cell_rates(DE, DN, X, Y)
    P = np.array([[400.0, 30.0], [-20.0, 700.0]])
    for cj in range(ny):
        for ci in range(nx):
            worst = 0.0
            for a in (0, 1):
                for b in (0, 1):
                    A = np.array([[1e-3 + 5e-4 * (cj + b), 2e-3 + 5e-4 * (ci + a)], [-2e-3 - 3e-4 * (cj + b), 1e-3 - 3e-4 * (ci + a)]])
                    worst = max(worst, np.linalg.svd(A @ np.linalg.inv(P), compute_uv=False)[0])
            assert np.isclose(rate[cj, ci], worst, rtol=1e-9)
    assert np.allclose(sigma, np.linalg.svd(P, compute_uv=False)[1])


def test_smooth_field_is_never_above_the_cell_rate():
    ny, nx = 12, 12
    X = lattice(ny, nx, lambda i, j: 1000.0 * i + 0.4 * i * i)       # a slightly uneven mesh
    Y = lattice(ny, nx, lambda i, j: 1000.0 * j + 0.3 * i * j)
    fe = lambda x, y: 0.5 * np.sin(x / 9000.0) * np.cos(y / 7000.0)
    fn = lambda x, y: 0.3 * np.cos(x / 8000.0 + y / 11000.0)
    rate, _, _, _ = cell_rates(fe(X, Y), fn(X, Y), X, Y)
    rng = np.random.default_rng(3)
    for _ in range(4000):
        ci, cj = rng.integers(0, nx), rng.integers(0, ny)
        u, v = rng.uniform(0.02, 0.98, 2)
        i, j = ci + u, cj + v
        x, y = 1000.0 * i + 0.4 * i * i, 1000.0 * j + 0.3 * i * j
        h = 0.5
        J = np.array([[(fe(x + h, y) - fe(x - h, y)) / (2 * h), (fe(x, y + h) - fe(x, y - h)) / (2 * h)],
                      [(fn(x + h, y) - fn(x - h, y)) / (2 * h), (fn(x, y + h) - fn(x, y - h)) / (2 * h)]])
        assert np.linalg.svd(J, compute_uv=False)[0] <= rate[cj, ci] * (1 + 1e-9)


def test_a_cell_gets_no_rate_unless_delta_is_at_most_a_half():
    """The argument needs delta < 1; the builder asks for delta <= 1/2, so that 1 - delta is never small.
    One cell whose corner Jacobians differ by a factor k: delta is k."""
    from gridbound import _build as B

    def one_cell(k):
        X = lattice(1, 1, lambda i, j: 400.0 * i * (1.0 + k * j))
        Y = lattice(1, 1, lambda i, j: 700.0 * j)
        DE = lattice(1, 1, lambda i, j: 1e-3 * i)
        DN = lattice(1, 1, lambda i, j: 1e-3 * j)
        info = {}
        rate, sigma, _, _ = B.cell_rates(DE, DN, X, Y, info=info)
        return rate[0, 0], sigma[0, 0], info

    rate, sigma, info = one_cell(0.2)
    assert np.isfinite(rate) and 0.15 < info["delta_max"] <= B.DELTA_MAX and info["refused"] == 0
    corners = [np.array([[400.0 * (1.0 + 0.2 * j), 400.0 * 0.2 * i], [0.0, 700.0]]) for i in (0, 1) for j in (0, 1)]
    least = min(np.linalg.svd(P, compute_uv=False)[1] for P in corners)
    assert np.isclose(sigma, least) and sigma < 400.0        # the smallest singular value over the corners, below the shortest side
    rate, _, info = one_cell(0.7)                            # between the limit and one: a finite number, and no rate
    assert np.isnan(rate) and info["refused"] == 1 and "delta_max" not in info
    rate, _, info = one_cell(3.0)                            # above one the formula would give a negative number
    assert np.isnan(rate) and info["refused"] == 0
