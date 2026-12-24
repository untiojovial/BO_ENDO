import numpy as np
import pytest

from endogauge import hj, ratio_gauge as rg, scale_info as si, sh_nullspace as sh


@pytest.mark.parametrize("fov", [40, 60, 80])
def test_closed_form_band_contains_exact_band(fov):
    m = np.radians(fov)
    t = np.linspace(np.radians(5), m, 30)
    lo, up = hj.ambiguity_band(t, m)
    cl, cu = hj.band_closed_form(t, m)
    assert np.all((lo * np.sin(t)) ** 2 >= cl - 1e-9)
    assert np.all((up * np.sin(t)) ** 2 <= cu + 1e-9)


def test_maximal_solution_dominates_a_non_axisymmetric_pair():
    t, p = np.linspace(.35, 1., 80), 2 * np.pi * np.arange(48) / 48
    T, P = np.meshgrid(t, p, indexing="ij")
    g, dg = lambda x: .25 * np.cos(3 * x) + .1, lambda x: -.75 * np.sin(3 * x)
    vm = hj.maximal_solution(np.sqrt(hj.ghost_pair_q2(T, P, g, dg)), t, p)
    assert np.all(2 * vm >= np.maximum(*hj.ghost_pair_depth(T, P, g)) ** 2 * (1 - 5e-3))


def test_ghosts_survive_a_specular_lobe():
    r = hj.characteristics_brdf(lambda p: .02 * np.cos(2 * p), lambda p: -.04 * np.sin(2 * p),
                                lambda c: .6 * c + .4 * c**20, lambda c: .6 + 8 * c**19, .5, 1., n_phi=48, n_theta=20)
    assert r["image"] < 1e-10 and r["strip"] < 1e-9 and r["min_jac"] > .8 and r["depth_change"] > 5e-3


def test_closed_form_radius_equals_linear_programme():
    X, n = si.tube_scene(20, np.linspace(10, 40, 4), np.linspace(0, 2 * np.pi, 7)[:-1])
    S = si.sensitivity_matrix(X, n, [(np.eye(3), np.zeros(3))], np.array([[3., 0, 0]]))
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    i, j = np.triu_indices(len(X), 1)
    for eps, eta in ((.02, 0.), (.01, .02), (0., .01)):
        lp = si.bounded_error_radius(S, eps, eta, np.c_[i, j], D[i, j])
        assert lp == pytest.approx(si.closed_form_radius(S[0], eps, eta, D), rel=1e-7)


def test_remainder_bound():
    rng = np.random.default_rng(3)
    for _ in range(500):
        a, b, e = rng.normal(size=(3, 3))
        a /= np.linalg.norm(a); b /= np.linalg.norm(b)
        c = -a @ b
        if c < .1:
            continue
        e *= rng.uniform(0, .9 * c) / np.linalg.norm(e)
        F = (c + b @ e) / np.linalg.norm(a - e) ** 3
        assert abs(np.log(F / c) - e @ (3 * a + b / c)) <= rg.remainder_bound(np.linalg.norm(e), c)


def test_blind_angle_of_coplanar_rings():
    def info(th):
        a = np.array([np.sin(th), 0, np.cos(th)]); et = np.array([np.cos(th), 0, -np.sin(th)])
        d = 1 / np.sin(th)
        return rg.depth_information(a, d, (-a - et / np.tan(th)) / d, rg.regular_ring(6) * 1e-2) * (100 * d) ** 4
    assert info(np.pi / 4) < 1e-6
    assert info(np.pi / 6) == pytest.approx(9 / 32, rel=1e-3)


def test_staggered_square_is_optimal_and_matches_exact_information():
    h = .5
    np.testing.assert_allclose(rg.pixel_information(rg.staggered_square(h, .7)), np.diag([.5, .5, h**2]), atol=1e-14)
    th, d, de = .6, 20., .005
    a = np.array([np.sin(th), 0, np.cos(th)]); g = np.array([.1, .2, 0]); g -= g @ a * a
    F = rg.depth_information(a, d, (-a + g) / d, rg.staggered_square(h, .3) * de)
    assert 1 / np.sqrt(F) == pytest.approx(rg.staggered_depth_std(th, d, de, h, 1.), rel=2e-3)


@pytest.mark.parametrize("L", [0, 1, 2])
def test_sh_residual_exponent_and_bessel_bound(L):
    v = [sh.cap_residual(4., a, L) for a in (.1, .05)]
    assert all(r >= b * (1 - 1e-9) for r, b in v)
    assert np.log2(v[0][0] / v[1][0]) == pytest.approx(L + 1, abs=.05)
