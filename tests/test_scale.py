import numpy as np
import pytest

from endogauge import radiometry as rad, scale_info as si

R = 20.0
X, N_ = si.tube_scene(R, np.linspace(22, 60, 5), 2 * np.pi * np.arange(10) / 10)
AXIAL = [(np.eye(3), np.array([0, 0, c])) for c in (0.0, 4, 8, 12)]
LATERAL = [(si.rot([0, 1, 0], a), np.array([x, y, c])) for a, x, y, c in ((0, 0, 0, 0), (0.25, 5, 2, 3), (-0.2, -4, 5, 6), (0.15, 3, -6, 9))]


def test_scale_group_leaves_colocated_images_invariant():
    lam = 2.7
    for Q, c in LATERAL:
        x = (X - c) @ Q; n = N_ @ Q; xl = (lam * X - lam * c) @ Q
        assert np.allclose(rad.irradiance(x, n, np.zeros(3)), rad.irradiance(xl, n, np.zeros(3), rho=lam**2), rtol=1e-13)
        assert not np.allclose(rad.irradiance(x, n, np.array([3.0, 0, 0])), rad.irradiance(xl, n, np.array([3.0, 0, 0]), rho=lam**2), rtol=1e-3)


def test_multipole_series_converges_to_exact_irradiance():
    x, n = X[7], N_[7]; d = np.linalg.norm(x); u = (x / d)[None]; l = np.array([2.0, -1.5, 0.7])
    ex = rad.irradiance(x, n, l) * d**2
    ps = np.cumsum([rad.multipole_term(k, u, n[None], l / d)[0] for k in range(25)])
    assert abs(ps[-1] / ex - 1) < 1e-13 and abs(ps[2] / ex - 1) > 1e-8


def test_sensitivity_matches_finite_difference():
    L = rad.ring(3, 3.0, 0.2); h = 1e-5
    f = lambda s: np.log(rad.fused_irradiance(s * X, N_, L))
    assert np.allclose(rad.scale_sensitivity(X, N_, L), (f(1 + h) - f(1 - h)) / (2 * h), atol=1e-8)


@pytest.mark.parametrize("leds,order", [(lambda d: np.array([[d, 0, 0]]), 1), (lambda d: rad.ring(2, d), 2), (lambda d: rad.ring(3, d), 2), (lambda d: rad.ring(6, d), 2)])
@pytest.mark.parametrize("poses", [AXIAL, LATERAL])
def test_information_order(leds, order, poses):
    J = [si.information(si.sensitivity_matrix(X, N_, poses, leds(d))) for d in (0.2, 0.4)]
    assert abs(np.log2(J[1] / J[0]) / 2 - order) < 0.05


def test_degenerate_designs_carry_no_information():
    led = np.array([[3.0, 0, 0]])
    assert si.information(si.sensitivity_matrix(X, N_, AXIAL[:1], led)) < 1e-25
    S = si.sensitivity_matrix(X, N_, LATERAL[:3], led)
    assert si.information(S) > 1e-3
    assert si.information_free_normals(X, N_, LATERAL[:3], S) < 1e-12 * si.information(S)


def test_free_normals_never_increase_information():
    S = si.sensitivity_matrix(X, N_, LATERAL, np.array([[3.0, 0, 0]]))
    assert 0 < si.information_free_normals(X, N_, LATERAL, S) < si.information(S)


def test_bounded_error_duality():
    S = si.sensitivity_matrix(X, N_, LATERAL, np.array([[3.0, 0, 0]]))
    assert np.isclose(si.bounded_error_radius(S, 0.02), 0.02 / si.quotient_sup_norm(S), rtol=1e-6)
