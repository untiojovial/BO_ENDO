"""Rigorous enclosures with ball arithmetic (Arb through python-flint).

Every routine returns ``arb`` balls that contain the exact mathematical value.
Inputs are integers, rationals or decimal strings, converted without rounding.
"""
from __future__ import annotations

from flint import arb, arb_mat, arb_series, ctx, fmpq


def ball(x):
    """Exact or rigorously rounded conversion."""
    if isinstance(x, arb):
        return x
    if isinstance(x, int):
        return arb(x)
    if isinstance(x, str) and "/" in x:
        p, q = x.split("/")
        return arb(fmpq(int(p), int(q)))
    if isinstance(x, str):
        s = x.lstrip("-")
        a, _, b = s.partition(".")
        v = arb(fmpq(int((a or "0") + b), 10 ** len(b)))
        return -v if x.startswith("-") else v
    raise TypeError(f"refusing inexact input {x!r}")


def rad(deg):
    return ball(deg) * arb.pi() / 180


def bounds(x, digits=12):
    """Outward-rounded decimal bounds [lo, hi] of a ball."""
    from decimal import ROUND_CEILING, ROUND_FLOOR, Context, Decimal

    m, r = Decimal(x.mid().str(60, radius=False)), Decimal(x.rad().upper().str(20, radius=False))
    pad = r * 2 + abs(m) * Decimal(10) ** -50
    big = Context(prec=80)
    lo = Context(prec=digits, rounding=ROUND_FLOOR).plus(big.subtract(m, pad))
    hi = Context(prec=digits, rounding=ROUND_CEILING).plus(big.add(m, pad))
    return [str(lo), str(hi)]


def hull(a, b):
    return a.union(b)


# ------------------------------------------------------- closed-form band ---
def band_closed_form(theta, theta_max):
    low = 1 - ((theta / 2).tan() / (theta_max / 2).tan()) ** 2
    up = 1 + (theta.tan() / theta_max.tan()) ** 2 * (1 / theta_max.sin() - 1)
    return low, up


# -------------------------------------------- validated axisymmetric ODE ----
def _slope_series(tm, s0, v, n):
    """Series of sqrt(Q(tm - s)^2 - 4 v^2) at s0 + t (cylinder, R = 1)."""
    th = arb_series([tm - s0, -1], n)
    q2 = th.sin() ** -6
    return (q2 - 4 * v * v).sqrt()


def _taylor(tm, s0, v0, n):
    """Taylor coefficients c_0..c_n of the solution through v(s0) = v0."""
    c = [v0]
    for k in range(n):
        f = _slope_series(tm, s0, arb_series(c, k + 1), k + 1)
        c.append(f[k] / (k + 1))
    return c


def validated_step(tm, s, h, v, order=10):
    """Rigorous enclosure of v(s + h) given v(s) in the ball ``v``."""
    T = hull(s, s + h)
    # a-priori enclosure: v + [0, h] f(T, V) inside V
    f0 = _slope_series(tm, s, arb_series([v], 1), 1)[0]
    H = hull(arb(0), h)
    V = v + H * f0 * arb(1, "0.5")
    for _ in range(60):
        W = v + H * _slope_series(tm, T, arb_series([V], 1), 1)[0]
        if V.contains(W):
            break
        V = hull(V, W); V = arb(V.mid(), V.rad() * arb("1.1").upper())
    else:
        raise RuntimeError("no a-priori enclosure")
    c = _taylor(tm, s, v, order - 1)
    rem = _taylor(tm, T, V, order)[order]
    out, p = arb(0), arb(1)
    for ck in c:
        out += ck * p
        p *= h
    return out + rem * p


def ghost_at(theta, theta_max, start, upper=True, order=12):
    """Enclosure of v(theta) for v(theta_max) = start (cylinder, R = 1).

    If ``start = Q/2`` (upper end of the band) the first step uses the bracket
    v(h0) in [v0, v0 + h0 sqrt(Q(h0)^2 - Q(0)^2)] and order preservation.
    """
    S = theta_max - theta
    s = arb(0)
    if upper:
        h0 = arb(2) ** -40
        q0, qh = theta_max.sin() ** -3, (theta_max - h0).sin() ** -3
        lo, hi = start, start + h0 * (qh**2 - q0**2).sqrt()
        s = h0
        runs = [arb(lo.lower()), arb(hi.upper())]
    else:
        runs = [start]
    res = []
    for v in runs:
        t = s
        for _ in range(4000):
            left = S - t
            step = arb("0.01") if not upper else (t * arb("0.1")).min(arb("0.005"))
            step = arb(step.mid())
            if not bool(left > step):
                v = validated_step(theta_max, t, left, v, order)
                break
            v = validated_step(theta_max, t, step, v, order)
            t = t + step
        else:
            raise RuntimeError("too many steps")
        res.append(v)
    return res[0] if len(res) == 1 else hull(*res)


# ----------------------------------------------------- scale information ----
def rotation(axis, ang):
    a = [ball(x) for x in axis]
    nrm = (a[0] ** 2 + a[1] ** 2 + a[2] ** 2).sqrt()
    x, y, z = (q / nrm for q in a)
    K = arb_mat([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    s, c = ball(ang).sin(), ball(ang).cos()
    return arb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]]) + K * s + K * K * (1 - c)


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def sensitivity(X, n, leds, weights):
    """d log I / d log lambda for one point in the camera frame."""
    num = den = arb(0)
    nX = _dot(n, X)
    for w, l in zip(weights, leds):
        D = [l[i] - X[i] for i in range(3)]
        r2 = _dot(D, D); nd = _dot(n, D)
        f = nd / r2 ** ball("3/2")
        num += w * (-nX / r2 ** ball("3/2") + 3 * nd * _dot(D, X) / r2 ** ball("5/2"))
        den += w * f
    return num / den


def interaction_energy(S):
    M, N = len(S), len(S[0])
    row = [sum(r, arb(0)) / N for r in S]
    col = [sum((S[t][i] for t in range(M)), arb(0)) / M for i in range(N)]
    tot = sum(row, arb(0)) / M
    return sum(((S[t][i] - row[t] - col[i] + tot) ** 2 for t in range(M) for i in range(N)), arb(0))


# ------------------------------------------------------- pixel information ---
def pixel_depth_information(u, d, nu, leds):
    """Exact information on log d per unit noise and total exposure one."""
    K = len(leds)
    A = arb_mat(4, 4)
    X = [d * q for q in u]
    for l in leds:
        a = 1 + _dot(nu, l)
        D = [X[i] - l[i] for i in range(3)]
        r2 = _dot(D, D)
        J = [(l[2] / u[2] / d) / a - 3 * _dot(X, D) / r2, arb(1),
             (l[0] - l[2] * u[0] / u[2]) / a, (l[1] - l[2] * u[1] / u[2]) / a]
        for i in range(4):
            for j in range(4):
                A[i, j] += J[i] * J[j] / K
    return 1 / A.inv()[0, 0]


# --------------------------------------------- spherical-harmonic residual ---
def bessel_tail(z_scale, alpha, L):
    """Cap average of sum_{n>L} J_n(z_scale tan(theta))^2, the bound (7.1)."""
    from flint import acb

    def f(t, _):
        z = z_scale * t.tan()
        q = (1 - z.bessel_j(0) ** 2) / 2
        for n in range(1, L + 1):
            q -= z.bessel_j(n) ** 2
        return q * t.sin()

    return acb.integral(f, 0, alpha).real / (1 - alpha.cos())
