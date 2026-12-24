import numpy as np
import pytest

from endogauge import radiometry as rad, ratio_gauge as rg


def test_ratio_cancels_albedo_and_common_gain():
    rng = np.random.default_rng(0)
    X = np.array([[3.0, 4, 25], [-6, 2, 18]]); n = np.array([[-.2, -.3, -.9], [.4, 0, -.8]])
    rho = rng.uniform(0.1, 1, 2)
    a, b = np.array([3.0, 0, 0]), np.array([-1.5, 2.6, 0])
    r = lambda q, g: rad.irradiance(X, n, a, q, g) / rad.irradiance(X, n, b, q, g)
    assert np.allclose(r(rho, 3.3), r(1.0, 1.0), rtol=1e-14)


def nulldim(L, m=9):
    s = np.linalg.svd(rg.gnomonic_operator(m, L)[0], compute_uv=False)
    return int(np.sum(s < 1e-9 * s[0]))


def test_gauge_dimension_classification():
    assert [nulldim(rad.ring(2, 1.0), m) for m in (7, 9, 11)] == [7, 9, 11]  # grows with resolution
    assert [nulldim(rad.ring(K, 1.0)) for K in (3, 4, 5, 6)] == [1, 1, 1, 1]
    L = rad.ring(4, 1.0); L[0, 2] = 0.5
    assert nulldim(L) == 0


def test_three_sources_keep_the_gauge_in_any_position():
    L = np.array([[1.0, 0.2, 0.7], [-0.4, 1.1, -0.3], [0.1, -0.9, 0.4]])
    A, X, Y = rg.gnomonic_operator(13, L, 0.3)
    _, sv, Vt = np.linalg.svd(A)
    m = np.cross(L[1] - L[0], L[2] - L[0])
    g = 1 / (m[0] * X + m[1] * Y + m[2]) ** 2  # predicted gauge field (m.x)^-2
    assert sv[-1] < 1e-11 * sv[0] and sv[-2] > 1e-4 * sv[0]
    assert abs(Vt[-1] @ g) / np.linalg.norm(g) > 1 - 1e-12


@pytest.mark.parametrize("K", [3, 4, 5, 6, 9])
def test_regular_ring_attains_the_design_bound(K):
    assert np.allclose(rg.pixel_information(rad.ring(K, 2.0, 0.3))[:2, :2], 2.0 * np.eye(2), atol=1e-13)


def test_random_designs_do_not_beat_the_bound():
    rng = np.random.default_rng(5)
    for _ in range(2000):
        K = rng.integers(2, 7); r = np.sqrt(rng.uniform(0, 1, K)); a = rng.uniform(0, 2 * np.pi, K)
        M = rg.pixel_information(np.stack([r * np.cos(a), r * np.sin(a), 0 * a], 1), rng.dirichlet(np.ones(K)))
        assert np.linalg.eigvalsh(M[:2, :2])[0] <= 0.5 + 1e-12


def pix():
    u = np.array([np.sin(.8) * np.cos(.4), np.sin(.8) * np.sin(.4), np.cos(.8)]); d = 30.0
    n = -np.array([np.cos(.4), np.sin(.4), 0]) + np.array([.1, .2, -.1])
    return u, d, n / (-(n @ u) * d)


def test_pixel_depth_transition_with_number_of_sources():
    u, d, nu = pix()
    J = {K: np.array([rg.depth_information(u, d, nu, rad.ring(K, 3.0, a)) for a in np.linspace(0, 2 * np.pi / K, 181)]) for K in (3, 4, 5)}
    assert J[3].max() < 1e-20
    assert J[4].min() < 1e-4 * J[4].max()
    assert J[5].min() > 0.4 * J[5].max()


def test_axial_stagger_changes_the_order():
    u, d, nu = pix()
    def f(x, z):
        L = rad.ring(4, x, .3); L[0, 2] = z * x
        return rg.depth_information(u, d, nu, L)
    assert abs(np.log2(f(0.4, 0) / f(0.2, 0)) - 4) < 0.15
    assert abs(np.log2(f(0.4, 0.5) / f(0.2, 0.5)) - 2) < 0.1


def test_surface_jacobian_matches_finite_difference():
    R = 20.0; L = rad.ring(4, 3.0); L[0, 2] = 1.5
    s = lambda U: np.sqrt(U[:, 0]**2 + U[:, 1]**2) / R
    J, S, r2 = rg.surface_jacobian(s, L, m=9, half=0.4, centre=(1.0, 0.0))
    A, X, Y = rg.gnomonic_operator(9, np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1.0]]), 0.4, (1.0, 0.0))
    n = 81; D = [-A[i * n:(i + 1) * n] for i in range(3)]
    U = np.stack([X, Y, np.ones(n)], 1) / np.sqrt(r2)[:, None]
    def logI(S):
        g = np.stack([d @ S for d in D], 1); inv = r2 * S
        nu = -(r2**1.5)[:, None] * g - 3 * (r2 * S)[:, None] * U
        P = U / inv[:, None]
        out = np.stack([np.log(1 + nu @ l) - 1.5 * np.log(np.sum((P - l)**2, 1)) for l in L])
        return (out - out.mean(0)).ravel()
    v = np.cos(X) * 1e-3 * S
    assert np.allclose(J @ v, (logI(S + 1e-3 * v) - logI(S - 1e-3 * v)) / 2e-3, atol=1e-9)
