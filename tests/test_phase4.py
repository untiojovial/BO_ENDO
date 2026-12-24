import numpy as np
import pytest

from endogauge import elastic as el, hj, quotient as qt, radiometry as rad, ratio_gauge as rg
from endogauge.reconstruct import Grid, reconstruct


def test_images_match_exact_radiometry():
    """Relative log images of the homogeneous formulation against the direct Lambertian model."""
    g = Grid(18); R = 20.0
    d = R / np.hypot(g.U[:, 0], g.U[:, 1])
    L = rg.staggered_square(0.5) * 3
    rel, com, nu, s, a = g.images(g.from_depth(d), L)
    X = d[:, None] * g.U
    n = -X * [1, 1, 0] / R
    inner = np.hypot((g.X - 1) / .45, g.Y / .45) < 0.8
    for r, l in zip(rel, L):
        D = l - X; q = np.linalg.norm(D, axis=1)
        exact = np.log(np.sum(n * D, 1) / q**3)
        assert np.abs((r + com - exact)[inner]).max() < 1e-4


def test_noise_free_reconstruction_with_staggered_leds():
    g = Grid(16); d = 20 / np.hypot(g.U[:, 0], g.U[:, 1])
    L = rg.staggered_square(0.5) * 3
    rel, com, *_ = g.images(g.from_depth(d), L)
    p, info = reconstruct(g, rel + com, L, 1e-4)
    assert np.median(np.abs(g.depth(p) / d - 1)) < 1e-3


def test_certified_band_reduces_to_axisymmetric_band():
    m = np.radians(60); t = np.linspace(.3, m, 120)
    lo, up = hj.certified_band(np.repeat(hj.q_cyl(t)[:, None], 3, 1), t)
    a, b = hj.ambiguity_band(t, m)
    assert np.abs(lo[:-1] / a[:-1] - 1).max() < 1e-3 and np.abs(up[:, 0] / b - 1).max() < 1e-3


@pytest.mark.parametrize("m", [0, 1])
def test_anchored_tube_radius(m):
    T = el.AnchoredTube(20.0, 40.0, 80.0, 2.0, 1.0, 0.45, m, 30)
    x = T.worst(1.0)
    assert T.energy(x) == pytest.approx(1.0)
    assert np.abs(T.B @ x).max() < 1e-8 * np.abs(x).max()           # invisible
    assert abs(T.pose(x)) == pytest.approx(T.radius(1.0), rel=1e-6)
    rng = np.random.default_rng(0)
    for _ in range(50):
        y = np.linalg.solve(T.S.T, rng.normal(size=T.H.shape[0]))
        assert abs(T.pose(y) - T.minimum_energy_pose(y)) <= T.radius(T.energy(y)) * (1 + 1e-9)


def test_visible_rigid_limit_matches_condensed_stiffness():
    """With a very short visible part the axial radius tends to the end-loaded tube."""
    T = el.AnchoredTube(20.0, 0.0, 160.0, 2.0, 1.0, 0.45, 0, 60)
    K = el.condensed_stiffness(20.0, 160.0, 2.0, 1.0, 0.45, 0, 60)[0, 0]
    assert T.radius(1.0) >= el.pose_radius(K, 1.0) * (1 - 1e-6)     # rotations U', W' stay free here
    assert T.radius(1.0) == pytest.approx(el.pose_radius(K, 1.0), rel=0.05)


def test_budget_distance():
    rng = np.random.default_rng(1)
    X = rng.uniform(-10, 10, (3, 80)); L = qt.gradient_laplacian(X); eig = np.linalg.eigh(L)
    w = np.stack([0.05 * X[2], 0 * X[0], 0.04 * X[1]])
    R, _ = qt.kabsch(rng.normal(size=(3, 9)), rng.normal(size=(3, 9)))
    Y = R @ (X + w) + np.array([[1.0], [2], [3]])
    r = qt.gradient_norm(w, L)
    assert qt.budget_distance(X, Y, eig, r * 1.0001) < 1e-6
    d = [qt.budget_distance(X, Y, eig, q * r) for q in (0, .25, .5, .75)]
    assert all(a > b for a, b in zip(d, d[1:]))
    assert d[0] == pytest.approx(qt.kabsch_rmse(X, Y), rel=1e-9)
    assert d[2] >= d[0] - qt.gradient_gauge_radius(eig, .5 * r, 80) - 1e-9
