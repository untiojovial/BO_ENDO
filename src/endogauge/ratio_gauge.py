"""First-order gauge of albedo-free LED ratios and design of the LED ring."""
from __future__ import annotations

import numpy as np


def gnomonic_operator(m, leds, half=0.6, centre=(0.0, 0.0)):
    """Discrete first-order operator on an m x m gnomonic grid.

    Uses Chebyshev collocation; unknown is the depth-like field ``S(x, y, 1)``
    where ``S`` is the (-2)-homogeneous extension of ``1/d``.  On ``z = 1`` one
    has ``S = s cos(theta)**2`` and ``dS/dz = -2 S - x S_x - y S_y``.
    Returns the stacked operator for the differences ``l_j - l_1``.
    """
    k = np.arange(m)
    x = np.cos(np.pi * k / (m - 1))
    c = np.r_[2, np.ones(m - 2), 2] * (-1) ** k
    dX = x[:, None] - x[None, :]
    D = np.outer(c, 1 / c) / (dX + np.eye(m))
    D -= np.diag(D.sum(1))
    D /= half
    X, Y = np.meshgrid(centre[0] + half * x, centre[1] + half * x, indexing="ij")
    I = np.eye(m)
    Dx, Dy = np.kron(D, I), np.kron(I, D)
    X, Y = X.ravel(), Y.ravel()
    Dz = -2 * np.eye(m * m) - X[:, None] * Dx - Y[:, None] * Dy
    leds = np.asarray(leds, float)
    rows = []
    for l in leds[1:]:
        dl = l - leds[0]
        rows.append(-(dl[0] * Dx + dl[1] * Dy + dl[2] * Dz))
    return np.vstack(rows), X, Y


def pixel_information(leds, weights=None):
    """Second central moment of the exposure-weighted LED constellation."""
    leds = np.asarray(leds, float)
    w = np.full(len(leds), 1 / len(leds)) if weights is None else np.asarray(weights) / np.sum(weights)
    m = w @ leds
    C = leds - m
    return (C * w[:, None]).T @ C


def exact_log_intensity(d, nu, u, led):
    """log I up to albedo and gain; ``nu`` is n / (-n.X), so that nu.u = -1/d."""
    X = d * u
    return np.log(1 + nu @ led) - 1.5 * np.log(np.sum((X - led) ** 2))


def depth_information(u, d, nu, leds, weights=None):
    """Exact pixelwise Fisher information on log d, free albedo and tangent plane.

    Parameters are (log d, nu_x, nu_y) with nu_z eliminated by nu.u = -1/d.
    """
    leds = np.asarray(leds, float)
    K = len(leds)
    w = np.full(K, 1 / K) if weights is None else np.asarray(weights) / np.sum(weights)
    X = d * u
    J = np.zeros((K, 3))
    for j, l in enumerate(leds):
        a = 1 + nu @ l
        r2 = np.sum((X - l) ** 2)
        # nu_z = (-1/d - nu_x u_x - nu_y u_y) / u_z
        J[j, 0] = (l[2] / u[2] / d) / a - 3 * (X @ (X - l)) / r2
        J[j, 1] = (l[0] - l[2] * u[0] / u[2]) / a
        J[j, 2] = (l[1] - l[2] * u[1] / u[2]) / a
    W = np.sqrt(w)[:, None]
    B = np.hstack([np.ones((K, 1)), J[:, 1:]]) * W
    t = J[:, :1] * W
    U, sv, _ = np.linalg.svd(B, full_matrices=False)
    U = U[:, sv > 1e-13 * sv[0]]
    r = t - U @ (U.T @ t)
    return float(np.sum(r**2))


def surface_jacobian(s_fun, leds, m=12, half=0.6, centre=(0.0, 0.0)):
    """Exact Jacobian of log I_j (albedo projected out) w.r.t. the field S on the grid.

    ``s_fun(u)`` gives the inverse depth for unit directions ``u`` of shape (n, 3).
    Returns ``(J, S, r2)``: rows are pixel-LED pairs after removing the per-pixel
    mean over LEDs, and ``r2 = |x|^2`` so that ``1/d = r2 * S``.
    """
    base = np.zeros((4, 3)); base[1, 0] = base[2, 1] = base[3, 2] = 1
    A, X, Y = gnomonic_operator(m, base, half, centre)
    n = m * m
    Dx, Dy, Dz = -A[:n], -A[n:2 * n], -A[2 * n:]
    r2 = 1 + X**2 + Y**2
    U = np.stack([X, Y, np.ones(n)], 1) / np.sqrt(r2)[:, None]
    s = s_fun(U)
    S = s / r2
    r3 = r2**1.5
    # nu = -|x|^3 grad S(x) - 3 |x|^2 S(x) u
    N = [-(r3[:, None] * D) - np.diag(3 * r2 * U[:, k]) for k, D in enumerate((Dx, Dy, Dz))]
    nu = np.stack([Nk @ S for Nk in N], 1)
    rows = []
    for l in np.asarray(leds, float):
        den = 1 + nu @ l
        if np.any(den <= 0):
            raise ValueError("attached shadow")
        ul = U @ l
        J = (l[0] * N[0] + l[1] * N[1] + l[2] * N[2]) / den[:, None]
        q = (-2 * ul + 2 * s * (l @ l)) / (1 - 2 * s * ul + s**2 * (l @ l))
        J -= np.diag(1.5 * q * r2)
        rows.append(J)
    J = np.stack(rows)
    J = J - J.mean(0)
    return J.reshape(-1, n), S, r2


def depth_std(J, S, r2, sigma):
    """Standard deviation of log d for every pixel (free surface, free albedo)."""
    U, sv, Vt = np.linalg.svd(J, full_matrices=False)
    G = (Vt.T * (r2 / (r2 * S))[:, None]) / sv
    return sigma * np.sqrt(np.sum(G**2, 1)), sv, Vt


# ---------------------------------------------- closed forms (Section 5) -----
def regular_ring(K, phase=0.0, z=None):
    a = phase + 2 * np.pi * np.arange(K) / K
    return np.c_[np.cos(a), np.sin(a), np.zeros(K) if z is None else z]


def staggered_square(h, phase=0.0):
    """Optimal non-coplanar design of Theorem 5.7."""
    return regular_ring(4, phase, h * np.array([1.0, -1, 1, -1]))


def remainder_bound(r, c):
    """Bound (5.2) on the remainder of the log-ratio linearisation."""
    return 1.5 * r**2 / (1 - r) + (r / c) ** 2 / (2 * (1 - r / c))


def ring_depth_information(u, d, grad_logd, K, delta, phase=0.0):
    """Leading-order information on log d of a coplanar ring (Theorem 5.5)."""
    if K == 3:
        return 0.0
    w = lambda x: x[0] + 1j * x[1]
    Xi = 1.5 * w(u) * w(u + grad_logd)
    a2 = np.real(np.conj(Xi) * np.exp(2j * phase)) ** 2 if K == 4 else abs(Xi) ** 2 / 2
    return float((delta / d) ** 4 * a2)


def staggered_depth_std(theta, d, delta, h, sigma):
    """Theorem 5.7: std of log d for the staggered square."""
    return sigma * d / (2 * delta) * np.sqrt(2 * np.sin(theta) ** 2 + np.cos(theta) ** 2 / h**2)
