import mpmath as mp
import numpy as np
import pytest

from endogauge import hj, selection

D = np.radians


def test_closed_form_pair_shares_the_image_to_50_digits():
    g = lambda p: 70 * mp.sin(3 * p) + 11
    dg = lambda p: 210 * mp.cos(3 * p)
    q2 = lambda t, p: mp.mpf(20) ** 4 / mp.sin(t) ** 6 + g(p) ** 2 / mp.cos(t) ** 6 + dg(p) ** 2 / (4 * mp.sin(t) ** 2 * mp.cos(t) ** 4)
    for s in (1, -1):
        v = lambda t, p: (400 / mp.sin(t) ** 2 + s * g(p) / mp.cos(t) ** 2) / 2
        assert abs(hj.hj_residual_mp(v, q2, 0.7, 1.3) / q2(mp.mpf(0.7), mp.mpf(1.3))) < mp.mpf(10) ** -50


def test_wrong_profile_exponent_is_rejected():
    q2 = lambda t, p: 1 / mp.sin(t) ** 6 + mp.mpf("0.01") / mp.cos(t) ** 6
    v = lambda t, p: (1 / mp.sin(t) ** 2 + mp.mpf("0.1") / mp.cos(t) ** 3) / 2
    assert abs(hj.hj_residual_mp(v, q2, 0.7, 0.0)) > 1e-3


def test_cylinder_is_a_fixed_point_of_the_ode():
    t = D(np.linspace(10, 65, 12))
    assert np.allclose(hj.ghost_axisymmetric(t, D(65), hj.v_cyl(D(65))), hj.v_cyl(t), rtol=1e-11)


def test_double_and_multiprecision_agree():
    lo = hj.ghost_axisymmetric([D(35)], D(60), 0.4)[0]
    hi = hj.ghost_axisymmetric_mp(D(35), D(60), 0.4, dps=30)
    assert abs(lo - hi) / hi < 1e-12


@pytest.mark.parametrize("beta", [0.01, 0.2, 0.5, 0.7])
def test_ghosts_stay_inside_the_band_and_contract(beta):
    t = D(np.linspace(15, 60, 30))
    v = hj.ghost_axisymmetric(t, D(60), beta)
    lo, up = hj.ambiguity_band(t, D(60))
    d = np.sqrt(2 * v)
    assert np.all(d >= lo - 1e-9) and np.all(d <= up + 1e-9)
    gap = np.abs(v - hj.v_cyl(t))
    assert np.all(np.diff(gap) > 0)  # grows towards the rim


def test_non_axisymmetric_cauchy_solution_respects_band():
    a = 0.04 * hj.v_cyl(D(65))
    r = hj.characteristics_cylinder(lambda p: a * np.cos(3 * p), lambda p: -3 * a * np.sin(3 * p), D(20), D(65), n_phi=64, n_theta=6)
    lo, up = hj.ambiguity_band(r["theta"], D(65))
    d = np.sqrt(2 * r["v"])
    assert r["jac"].min() > 0
    assert np.all(d >= lo[:, None] - 1e-9) and np.all(d <= up[:, None] + 1e-9)


def test_inadmissible_rim_is_refused():
    with pytest.raises(ValueError):
        hj.ghost_axisymmetric([D(30)], D(60), hj.q_cyl(D(60)))
    with pytest.raises(ValueError):
        hj.characteristics_cylinder(lambda p: 0 * p + 10, lambda p: 0 * p, D(20), D(65))


def test_magnification_bound_is_attained_at_the_rim():
    _, up = hj.ambiguity_band(np.array([D(60)]), D(60))
    assert np.isclose(up[0] * np.sin(D(60)), hj.max_magnification(np.sin(D(60))), rtol=1e-12)


def test_smoothness_prefers_the_maximal_ghost():
    b = np.linspace(0.2, 1, 7) * hj.q_cyl(D(60)) / 2
    assert np.all(np.diff(selection.smoothness_curve(D(15), D(60), b)) < 0)
