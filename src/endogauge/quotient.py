"""Ground-truth-free certificates with an elastic budget.

Bounded-energy deformations are not closed under composition, so there is no
quotient space; the certificates below track the budget explicitly.  Budgets
are expressed as elastic *lengths* ``r = sqrt(E)``, which add under
composition of (linearised) displacements.
"""
from __future__ import annotations

import numpy as np


def kabsch_rmse(X, Y):
    """RMSE between 3 x N point sets after optimal rigid alignment."""
    Xc, Yc = X - X.mean(1, keepdims=True), Y - Y.mean(1, keepdims=True)
    U, _, Vt = np.linalg.svd(Xc @ Yc.T)
    D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))])
    return float(np.linalg.norm(Vt.T @ D @ U.T @ Xc - Yc) / np.sqrt(X.shape[1]))


def deformable_distance(X, Y, modes, stiffness, r):
    """d_r(X, Y) = min over |k^(1/2) a| <= r of |X - Y - modes a| / sqrt(N).

    ``modes`` has shape (3N, p); ``stiffness`` holds the p modal energies, so
    that the elastic length of ``modes @ a`` is ``sqrt(sum k a^2)``.
    """
    N = X.shape[1]
    y = (X - Y).T.ravel()
    A = modes / np.sqrt(stiffness)
    if r <= 0:
        return float(np.linalg.norm(y) / np.sqrt(N))
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    c = U.T @ y
    perp = max(y @ y - c @ c, 0.0)
    if np.linalg.norm(c / s) <= r:
        return float(np.sqrt(perp / N))
    lo, hi = 0.0, s.max() * np.linalg.norm(c) / r + 1.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if np.linalg.norm(s * c / (s**2 + mid)) > r:
            lo = mid
        else:
            hi = mid
    mu = hi
    return float(np.sqrt((perp + np.sum((mu * c / (s**2 + mu)) ** 2)) / N))


def gauge_radius(modes, stiffness, r, N):
    """rho(r) = sup of the RMS displacement of a deformation of elastic length <= r."""
    s = np.linalg.svd(modes / np.sqrt(stiffness), compute_uv=False)
    return float(r * s[0] / np.sqrt(N))
