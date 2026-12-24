"""Spherical Hamilton-Jacobi formulation of co-located near-field shading.

Unknown ``v = d**2 / 2`` on the unit sphere; image equation
``|grad v|**2 + 4 v**2 = Q**2`` with ``Q = A / I``.  Angles: ``theta`` is the
angle to the optical axis, ``phi`` the azimuth.
"""
from __future__ import annotations

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp


# ---------------------------------------------------------------- cylinder ---
def q_cyl(theta, R=1.0):
    """Q = A/I for a cylinder of radius R seen along its axis."""
    return R**2 / np.sin(theta) ** 3


def v_cyl(theta, R=1.0):
    return R**2 / (2.0 * np.sin(theta) ** 2)


# ------------------------------------------------- closed-form ghost pairs ---
def ghost_pair_depth(theta, phi, g, R=1.0):
    """Depths (d_plus, d_minus) of the closed-form pair with profile ``g``.

    ``d_pm**2 = R**2/sin(theta)**2 +- g(phi)/cos(theta)**2``.
    """
    a = R**2 / np.sin(theta) ** 2
    b = g(phi) / np.cos(theta) ** 2
    return np.sqrt(a + b), np.sqrt(a - b)


def ghost_pair_q2(theta, phi, g, dg, R=1.0):
    """Common value of Q**2 for both members of the pair."""
    s, c = np.sin(theta), np.cos(theta)
    return R**4 / s**6 + g(phi) ** 2 / c**6 + dg(phi) ** 2 / (4 * s**2 * c**4)


def hj_residual_mp(vfun, q2fun, theta, phi, dps=60):
    """|grad v|^2 + 4 v^2 - Q^2 with multiprecision numerical derivatives."""
    with mp.workdps(dps):
        t, p = mp.mpf(theta), mp.mpf(phi)
        vt = mp.diff(lambda x: vfun(x, p), t)
        vp = mp.diff(lambda y: vfun(t, y), p)
        return vt**2 + vp**2 / mp.sin(t) ** 2 + 4 * vfun(t, p) ** 2 - q2fun(t, p)


# ------------------------------------------------------- axisymmetric ODE ---
def ghost_axisymmetric(theta_eval, theta_max, beta, R=1.0, q=None):
    """Decreasing solution of ``v' = -sqrt(Q^2 - 4 v^2)``, ``v(theta_max)=beta``.

    Integrated inwards in the angle ``psi`` defined by ``2 v = Q sin(psi)``,
    which removes the square-root singularity at ``2 v = Q``.
    """
    q = q or (lambda t: q_cyl(t, R))
    te = np.asarray(theta_eval, float)
    qm = q(theta_max)
    if not 0 <= 2 * beta <= qm * (1 + 1e-14):
        raise ValueError("beta outside [0, Q(theta_max)/2]")

    def rhs(s, y):
        t = theta_max - s
        return [np.sqrt(max(q(t) ** 2 - 4 * y[0] ** 2, 0.0))]

    s = theta_max - te
    order = np.argsort(s)
    sol = solve_ivp(rhs, (0, s.max() + 1e-15), [beta], method="DOP853",
                    t_eval=s[order], rtol=1e-12, atol=1e-13 * max(1.0, qm),
                    max_step=0.02)
    out = np.empty_like(te)
    out[order] = sol.y[0]
    return out


def ghost_axisymmetric_mp(theta, theta_max, beta, R=1, dps=40):
    """High-precision Taylor integration of the axisymmetric ghost ODE."""
    with mp.workdps(dps):
        R, tm, t = mp.mpf(R), mp.mpf(theta_max), mp.mpf(theta)
        f = mp.odefun(lambda s, y: mp.sqrt(R**4 / mp.sin(tm - s) ** 6 - 4 * y**2),
                      0, mp.mpf(beta))
        return f(tm - t)


def ambiguity_band(theta_eval, theta_max, R=1.0, d_min=0.0):
    """Exact depth band (d_low, d_up) over all C^1 ghosts of the cylinder."""
    up = ghost_axisymmetric(theta_eval, theta_max, q_cyl(theta_max, R) / 2, R)
    low = ghost_axisymmetric(theta_eval, theta_max, d_min**2 / 2, R)
    return np.sqrt(2 * low), np.sqrt(2 * up)


# --------------------------------------------------- 2-D Cauchy problem ------
def characteristics_cylinder(g_rim, dg_rim, theta_min, theta_max, R=1.0,
                             n_phi=256, n_theta=120):
    """Method of characteristics for the cylinder image with perturbed rim.

    Boundary datum ``v(theta_max, phi) = v_cyl(theta_max) + g_rim(phi)``.
    Returns ``theta`` nodes and arrays ``phi, v, p, q`` of shape
    ``(n_theta, n_phi)`` plus ``jac = d phi / d phi_0`` (a caustic forms when
    it reaches zero).
    """
    phi0 = 2 * np.pi * np.arange(n_phi) / n_phi
    v0 = v_cyl(theta_max, R) + g_rim(phi0)
    q0 = dg_rim(phi0)
    rad = q_cyl(theta_max, R) ** 2 - 4 * v0**2 - q0**2 / np.sin(theta_max) ** 2
    if np.any(rad <= 0):
        raise ValueError("rim datum is characteristic or inadmissible")
    p0 = -np.sqrt(rad)
    n = n_phi

    def rhs(t, y):
        ph, v, p, q = y[:n], y[n:2 * n], y[2 * n:3 * n], y[3 * n:]
        s, c = np.sin(t), np.cos(t)
        # d/dtheta along characteristics: divide by theta_dot = 2 p
        dph = q / (p * s**2)
        dv = p + q**2 / (p * s**2)
        qq = R**4 * (-6) * c / s**7  # (Q^2)'
        dp = (2 * q**2 * c / s**3 + qq - 8 * v * p) / (2 * p)
        dq = -4 * v * q / p
        return np.concatenate([dph, dv, dp, dq])

    te = np.linspace(theta_max, theta_min, n_theta)
    sol = solve_ivp(rhs, (theta_max, theta_min),
                    np.concatenate([phi0, v0, p0, q0]), method="DOP853",
                    t_eval=te, rtol=1e-12, atol=1e-12)
    Y = sol.y.T
    ph = Y[:, :n]
    dev = np.fft.fft(ph - phi0, axis=1)
    k = np.fft.fftfreq(n, 1 / n)
    jac = 1 + np.real(np.fft.ifft(1j * k * dev, axis=1))
    return dict(theta=te, phi0=phi0, phi=ph, v=Y[:, n:2 * n],
                p=Y[:, 2 * n:3 * n], q=Y[:, 3 * n:], jac=jac)


# ---------------------------------------------------------- polyp scenes -----
def bump(theta, phi, tc, pc, width):
    """Smooth compactly supported angular bump and its gradient."""
    u = lambda t, p: np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])
    c = np.tensordot(u(tc, pc), u(theta, phi), axes=(0, 0))
    r2 = (1 - c) / (1 - np.cos(width))
    inside = r2 < 1
    out = np.zeros_like(np.asarray(r2, float))
    out[inside] = np.exp(1 - 1 / (1 - r2[inside]))
    return out


# ------------------------------------------------------- clinical bounds -----
def max_magnification(cos_incidence):
    """Sharp upper bound on d_ghost/d_true at known albedo and exposure."""
    return 1.0 / np.sqrt(cos_incidence)


def critical_incidence_deg(ratio):
    """Incidence angle needed before a magnification ``ratio`` is possible."""
    return float(np.degrees(np.arccos(1.0 / ratio**2)))
