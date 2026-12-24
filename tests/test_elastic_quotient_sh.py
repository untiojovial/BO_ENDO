import numpy as np

from endogauge import elastic as el, quotient as qu, sh_nullspace as sh


def test_rigid_motions_store_no_energy():
    R, l, ne = 20.0, 100.0, 30
    z = np.linspace(0, l, ne + 1); K = el.shell_stiffness(R, l, 2.0, 1.0, .45, 1, ne)
    v = np.zeros(6 * (ne + 1)); v[2::6] = -1; v[4::6] = 1
    w = np.zeros_like(v); w[0::6] = -R; w[2::6] = -z; w[3::6] = -1; w[4::6] = z; w[5::6] = 1
    s = np.abs(K).max()
    assert abs(v @ K @ v) < 1e-12 * s and abs(w @ K @ w) < 1e-10 * s * R**2


def test_shell_tends_to_beam_for_long_tubes():
    R, h, Y, nu = 20.0, 1.0, 1.0, 0.45
    for m, key in ((0, "axial"), (1, "lateral")):
        e = []
        for l in (100.0, 400.0):
            b = np.atleast_2d(el.beam_stiffness(R, l, h, Y, nu)[key])
            e.append(np.abs(el.condensed_stiffness(R, l, h, Y, nu, m, 160) / b - 1).max())
        assert e[1] < 0.55 * e[0] and e[1] < 0.02


def test_radius_scales_with_square_root_of_budget():
    K = np.array([[2.0, 0.3], [0.3, 1.0]])
    assert np.isclose(el.pose_radius(K, 4.0), 2 * el.pose_radius(K, 1.0))


def scene(seed=0, n=60, p=5):
    r = np.random.default_rng(seed)
    return r, r.normal(size=(3, n)), r.normal(size=(3 * n, p)) / np.sqrt(3 * n), r.uniform(0.5, 3, p)


def test_deformable_distance_budget_triangle():
    r, Z, M, k = scene()
    for _ in range(200):
        A = Z + 0.2 * r.normal(size=Z.shape); B = Z + 0.2 * r.normal(size=Z.shape); a, b = r.uniform(0, 3, 2)
        d = lambda X, Y, q: qu.deformable_distance(X, Y, M, k, q)
        assert d(A, B, a + b) <= d(A, Z, a) + d(Z, B, b) + 1e-10


def test_naive_triangle_with_a_single_budget_fails():
    _, Z, M, k = scene()
    v = (M[:, 0] / np.sqrt(k[0])).reshape(-1, 3).T
    A, B = Z + v, Z - v
    d = lambda X, Y: qu.deformable_distance(X, Y, M, k, 1.0)
    assert d(A, Z) < 1e-7 and d(Z, B) < 1e-7 and d(A, B) > 0.1


def test_gauge_radius_bounds_the_loss():
    r, Z, M, k = scene(3)
    for _ in range(100):
        A = Z + 0.3 * r.normal(size=Z.shape); q = r.uniform(0, 2)
        rigid = qu.deformable_distance(A, Z, M, k, 0.0)
        assert rigid - qu.gauge_radius(M, k, q, Z.shape[1]) <= qu.deformable_distance(A, Z, M, k, q) + 1e-10


def test_real_sh_are_orthonormal():
    x, w = np.polynomial.legendre.leggauss(12); p = 2 * np.pi * np.arange(16) / 16
    T, P = np.meshgrid(np.arccos(x), p, indexing="ij")
    d = np.stack([np.sin(T) * np.cos(P), np.sin(T) * np.sin(P), np.cos(T)], -1).reshape(-1, 3)
    Y = sh.real_sh(d, 3); W = np.repeat(w, 16) * 2 * np.pi / 16
    assert np.allclose((Y * W[:, None]).T @ Y, np.eye(16), atol=1e-12)


def test_degree_one_absorbs_leading_parallax():
    e = {L: [sh.angular_residual(1.0, a, L) for a in (0.1, 0.2)] for L in (0, 1, 2)}
    assert [round(np.log2(e[L][1] / e[L][0])) for L in (0, 1, 2)] == [1, 3, 5]
