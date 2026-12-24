"""Metric-scale information of rigid multi-view sequences with offset sources.

Data model: ``log I[t, i] = log f(lambda; t, i) + log g[t] + log rho[i] + noise``.
"""
from __future__ import annotations

import cvxpy as cp
import numpy as np

from .radiometry import scale_sensitivity


def tube_scene(R, z, phi):
    Z, P = np.meshgrid(z, phi, indexing="ij")
    X = np.stack([R * np.cos(P), R * np.sin(P), Z], -1).reshape(-1, 3)
    n = np.stack([-np.cos(P), -np.sin(P), 0 * P], -1).reshape(-1, 3)
    return X, n


def rot(axis, ang):
    axis = np.asarray(axis, float) / np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * K @ K


def sensitivity_matrix(X, n, poses, leds, weights=None):
    """S[t, i] = d log I / d log lambda, with (Rot, c) mapping camera to world."""
    return np.stack([scale_sensitivity((X - c) @ Rot, n @ Rot, leds, weights)
                     for Rot, c in poses])


def interaction(S):
    """Two-way interaction: residual after removing row and column effects."""
    return S - S.mean(1, keepdims=True) - S.mean(0, keepdims=True) + S.mean()


def information(S, sigma=1.0):
    """Fisher information for log(lambda) with free gains and free albedo."""
    return float(np.sum(interaction(S) ** 2) / sigma**2)


def information_free_normals(X, n, poses, S, sigma=1.0):
    """Same, when the surface normal of every point is an additional nuisance."""
    M, N = S.shape
    A = np.zeros((M, N, 2))
    for i in range(N):
        e1 = np.cross(n[i], [0.3, 0.5, 0.8]); e1 /= np.linalg.norm(e1)
        e2 = np.cross(n[i], e1)
        for t, (_, c) in enumerate(poses):
            r = c - X[i]
            A[t, i] = [r @ e1 / (r @ n[i]), r @ e2 / (r @ n[i])]
    # per-point projection of [1, a1, a2], then eliminate gains
    Sp = np.empty_like(S); G = np.zeros((M, M)); b = np.zeros(M); s2 = 0.0
    for i in range(N):
        B = np.column_stack([np.ones(M), A[:, i]])
        U, sv, _ = np.linalg.svd(B, full_matrices=False)
        U = U[:, sv > 1e-10 * sv[0]]
        P = np.eye(M) - U @ U.T
        r = P @ S[:, i]
        G += P; b += r; s2 += r @ r
    w, V = np.linalg.eigh(G)
    keep = w > 1e-9 * max(w.max(), 1e-300)
    coef = V[:, keep].T @ b
    return float(max(s2 - np.sum(coef**2 / w[keep]), 0.0) / sigma**2)


def quotient_sup_norm(S):
    """min_{a, b} max |S[t, i] - a[i] - b[t]|, the bounded-noise conditioning number."""
    M, N = S.shape
    scale = np.abs(interaction(S)).max()
    if scale == 0:
        return 0.0
    a, b, t = cp.Variable(N), cp.Variable(M), cp.Variable()
    E = interaction(S) / scale - cp.vstack([a] * M) - cp.hstack([cp.reshape(b, (M, 1), order="C")] * N)
    prob = cp.Problem(cp.Minimize(t), [E <= t, -E <= t])
    prob.solve(solver=cp.HIGHS)
    return float(prob.value * scale)


def bounded_error_radius(S, eps, eta=None, edges=None, lengths=None):
    """Minimax error of log(lambda) under |noise| <= eps and Lipschitz log-albedo.

    Maximises ``D`` subject to ``|D S[t,i] - a[i] - b[t]| <= eps`` and
    ``|a[i] - a[j]| <= eta * lengths`` on ``edges`` (free albedo if ``eta`` is
    None).  This is the half-diameter of the feasible set in the linear regime.
    """
    M, N = S.shape
    sc = np.abs(S).max()
    a, b, D = cp.Variable(N), cp.Variable(M), cp.Variable()
    cons = [D >= 0, D <= 1e6]
    for t in range(M):
        r = D * (S[t] / sc) - a - b[t]
        cons += [r <= eps, -r <= eps]
    if eta is not None:
        d = a[edges[:, 0]] - a[edges[:, 1]]
        cons += [d <= eta * lengths, -d <= eta * lengths]
    cp.Problem(cp.Maximize(D), cons).solve(solver=cp.HIGHS)
    return float(D.value / sc)


def closed_form_radius(S, eps, eta, D):
    """Theorem 4.6(c): one frame, free gain, eta-Lipschitz log-albedo.

    ``S`` holds the N sensitivities and ``D`` the N x N distance matrix.
    """
    S = np.asarray(S, float)
    i, j = np.triu_indices(S.size, 1)
    gap = np.abs(S[i] - S[j])
    with np.errstate(divide="ignore"):
        return float(np.min((2 * eps + eta * D[i, j]) / gap))
