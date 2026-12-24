import numpy as np
import pytest
from flint import arb, ctx

from endogauge import arb_certs as ac, hj, ratio_gauge as rg, scale_info as si


@pytest.fixture(autouse=True)
def precision():
    old, ctx.prec = ctx.prec, 160
    yield
    ctx.prec = old


def test_inexact_input_is_refused():
    with pytest.raises(TypeError):
        ac.ball(0.1)


def test_bounds_round_outwards():
    lo, hi = ac.bounds(arb(1) / 3, 5)
    assert (lo, hi) == ("0.33333", "0.33334")


def test_validated_band_contains_the_floating_value():
    M, T = ac.rad(65), ac.rad(40)
    up, low = ac.ghost_at(T, M, M.sin() ** -3 / 2, True), ac.ghost_at(T, M, arb(0), False)
    l, u = hj.ambiguity_band([np.radians(40)], np.radians(65))
    assert float(up.mid()) == pytest.approx(u[0] ** 2 / 2, rel=1e-8)
    assert float(low.mid()) == pytest.approx(l[0] ** 2 / 2, rel=1e-8)
    assert float(up.rad()) < 1e-8 and float(low.rad()) < 1e-8


def test_sensitivity_and_pixel_information_agree_with_numpy():
    X, n, led = [3, -2, 25], [arb(0), arb("0.6"), arb("-0.8")], [2, 1, 0]
    s = ac.sensitivity([arb(v) for v in X], n, [[arb(v) for v in led]], [arb(1)])
    f = si.scale_sensitivity(np.array([X], float), np.array([[0, .6, -.8]]), np.array([led], float))[0]
    assert float(s.mid()) == pytest.approx(f, rel=1e-12)
    u = [arb("0.6"), arb(0), arb("0.8")]
    nu = [arb("-0.03"), arb("0.01"), arb("-0.04")]
    L = [[arb(2), arb(0), arb(1)], [arb(0), arb(2), arb(-1)], [arb(-2), arb(0), arb(1)], [arb(0), arb(-2), arb(-1)]]
    e = ac.pixel_depth_information(u, arb(20), nu, L)
    g = rg.depth_information(np.array([.6, 0, .8]), 20., np.array([-.03, .01, -.04]), [[float(v.mid()) for v in l] for l in L])
    assert float(e.mid()) == pytest.approx(g, rel=1e-9)
