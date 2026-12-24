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


# ------------------------------------------------------- displacement-gradient budget
def kabsch(X, Y, w=None):
    """Rotation and translation minimising sum w |R X + t - Y|^2 (3 x N arrays)."""
    w = np.ones(X.shape[1]) if w is None else w
    w = w / w.sum()
    a, b = X @ w, Y @ w
    U, _, Vt = np.linalg.svd(((X.T - a).T * w) @ (Y.T - b))
    R = Vt.T @ np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))]) @ U.T
    return R, b - R @ a


def gradient_laplacian(X, k=8):
    """Laplacian whose quadratic form is the mean over kNN edges of |w_i - w_j|^2 / l^2."""
    from scipy.spatial import cKDTree

    N = X.shape[1]
    _, idx = cKDTree(X.T).query(X.T, k + 1)
    e = {(min(i, j), max(i, j)) for i, r in enumerate(idx) for j in r[1:] if i != j}
    e = np.array(sorted(e))
    l2 = np.maximum(np.sum((X[:, e[:, 0]] - X[:, e[:, 1]]) ** 2, 0), 1e-6)
    c = 1 / (l2 * len(e))
    L = np.zeros((N, N))
    np.add.at(L, (e[:, 0], e[:, 0]), c); np.add.at(L, (e[:, 1], e[:, 1]), c)
    np.add.at(L, (e[:, 0], e[:, 1]), -c); np.add.at(L, (e[:, 1], e[:, 0]), -c)
    return L


def gradient_norm(w, L):
    return float(np.sqrt(max(np.sum((w @ L) * w), 0.0)))


def budget_distance(X, Y, eig, r, iters=30):
    """min over rigid g and |w|_L <= r of |g X + w - Y| / sqrt(N), by alternation.

    ``eig = (lam, V)`` diagonalises the gradient Laplacian.  The w-step is the
    exact trust-region solution; the alternation decreases monotonically.
    """
    lam, V = eig
    lam = np.maximum(lam, 0)
    N = X.shape[1]
    w = np.zeros_like(X); prev = np.inf
    for _ in range(iters):
        R, t = kabsch(X, Y - w)
        y = (Y - (R @ X + t[:, None])) @ V
        e2 = np.sum(y**2, 0)
        if np.sum(lam * e2) <= r**2:
            return 0.0
        lo, hi = 0.0, 1.0
        f = lambda mu: np.sum(lam * e2 / (1 + mu * lam) ** 2)
        while f(hi) > r**2:
            hi *= 4
            if hi > 1e30:
                break
        for _ in range(80):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if f(mid) > r**2 else (lo, mid)
        z = y / (1 + hi * lam)
        w = z @ V.T
        val = np.sqrt(np.sum((y - z) ** 2) / N)
        if prev - val < 1e-9 * max(val, 1e-12):
            break
        prev = val
    return float(val)


def gradient_gauge_radius(eig, r, N):
    """sup of the RMS (mean-free) displacement with |w|_L <= r, over a connected graph."""
    lam = np.sort(eig[0])
    return float(r / np.sqrt(N * lam[1])) if lam[1] > 1e-12 * lam[-1] else np.inf
