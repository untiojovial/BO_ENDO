"""Which zero-loss solution is selected by a smoothness term (LightDepth-type losses)."""
from __future__ import annotations

import numpy as np

from .hj import ghost_axisymmetric, q_cyl


def smoothness_curve(theta_min, theta_max, betas, R=1.0, n=801, weight=None):
    """Radial edge-aware TV ``int W |d'| dtheta`` over the ghosts ``v(theta_max)=beta``."""
    t = np.linspace(theta_min, theta_max, n)
    W = np.ones_like(t) if weight is None else weight(t)
    out = []
    for b in betas:
        v = ghost_axisymmetric(t, theta_max, b, R)
        dd = np.sqrt(np.maximum(q_cyl(t, R) ** 2 - 4 * v**2, 0)) / np.sqrt(2 * v)
        out.append(np.trapezoid(W * dd, t))
    return np.array(out)


def linear_selection_bias(theta_min, theta_max):
    """Limit bias (lambda_d/lambda_rho -> 0) for free albedo and quadratic penalties.

    Minimises ``int |(w + c tan^2)'|^2 sin`` for ``w = log d`` of the cylinder.
    Returns ``c``; the relative depth error is ``c tan(theta)^2``.
    """
    s = lambda t: 1 / np.cos(t)
    P = lambda x: x**5 / 5 - x**3 / 3
    a, b = s(theta_min), s(theta_max)
    return (b - a) / (2 * (P(b) - P(a)))


def exact_free_albedo_depth(theta_min, theta_max, mu, n=400):
    """Minimiser of ``int |(log rho)'|^2 + mu |(log d)'|^2`` with zero photometric loss.

    Cylinder image, axisymmetric class, Gauss-Newton on a Chebyshev grid.
    """
    from scipy.optimize import least_squares

    m = 40
    k = np.arange(m)
    x = np.cos(np.pi * k / (m - 1))
    c = np.r_[2, np.ones(m - 2), 2] * (-1) ** k
    D = np.outer(c, 1 / c) / (x[:, None] - x[None, :] + np.eye(m))
    D -= np.diag(D.sum(1))
    half = (theta_max - theta_min) / 2
    t = (theta_max + theta_min) / 2 + half * x
    D = D / half
    # Clenshaw-Curtis weights
    j = np.arange(m)
    wq = np.zeros(m)
    N = m - 1
    for i in range(m):
        th = np.pi * i / N
        v = 1.0
        for q in range(1, N // 2 + 1):
            bq = 1 if 2 * q == N else 2
            v -= bq * np.cos(2 * q * th) / (4 * q * q - 1)
        wq[i] = 2 * v / N
    wq[0] /= 2; wq[-1] /= 2
    sw = np.sqrt(wq * half * np.sin(t))
    w0 = -np.log(np.sin(t)); logI = 3 * np.log(np.sin(t))

    def res(h):
        w = w0 + h
        dw = D @ w
        lr = logI + 2 * w + 0.5 * np.log1p(dw**2)
        return np.concatenate([sw * (D @ lr), np.sqrt(mu) * sw * dw, [1e-6 * h[m // 2]]])

    sol = least_squares(res, np.zeros(m), method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
    return t, sol.x - sol.x[-1]
