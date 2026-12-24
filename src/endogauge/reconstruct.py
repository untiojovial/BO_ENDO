"""Free-surface reconstruction from near-field images on a gnomonic Chebyshev grid.

Unknown: ``p = log S`` with ``S`` the (-2)-homogeneous extension of the inverse
depth.  All LED layouts share the same model, prior and optimiser, so that any
difference between them comes from the illumination alone.
"""
from __future__ import annotations

import numpy as np

from . import ratio_gauge as rg


class Grid:
    def __init__(self, m=22, half=0.45, centre=(1.0, 0.0)):
        base = np.zeros((4, 3)); base[1, 0] = base[2, 1] = base[3, 2] = 1
        A, X, Y = rg.gnomonic_operator(m, base, half, centre)
        n = m * m
        Dx, Dy, Dz = -A[:n], -A[n:2 * n], -A[2 * n:]
        self.m, self.n, self.half, self.centre, self.X, self.Y = m, n, half, centre, X, Y
        self.r2 = 1 + X**2 + Y**2
        self.U = np.stack([X, Y, np.ones(n)], 1) / np.sqrt(self.r2)[:, None]
        r3 = self.r2**1.5
        # nu = n / (cos(alpha) d) = -|x|^3 grad S - 3 |x|^2 S u
        self.N = [-(r3[:, None] * D) - np.diag(3 * self.r2 * self.U[:, k]) for k, D in enumerate((Dx, Dy, Dz))]
        q = np.sqrt(np.maximum(1 - ((X - centre[0]) / half) ** 2, .03) * np.maximum(1 - ((Y - centre[1]) / half) ** 2, .03))
        self.w = np.sqrt(q / q.mean())                     # uniform pixel density instead of Chebyshev density
        self.Reg = np.vstack([Dx @ Dx, np.sqrt(2) * Dx @ Dy, Dy @ Dy]) * np.tile(self.w, 3)[:, None] / np.sqrt(n)

    def depth(self, p):
        return 1 / (np.exp(p) * self.r2)

    def from_depth(self, d):
        return -np.log(d * self.r2)

    def at(self, p, dirs):
        """Depth interpolated at unit directions ``dirs``."""
        k = np.arange(self.m); xc = np.cos(np.pi * k / (self.m - 1))
        bw = (-1.0) ** k; bw[[0, -1]] *= .5
        out = []
        for v in dirs:
            row = []
            for t in ((v[0] / v[2] - self.centre[0]) / self.half, (v[1] / v[2] - self.centre[1]) / self.half):
                g = t - xc
                b = np.where(np.any(g == 0), (g == 0).astype(float), bw / np.where(g == 0, 1, g))
                row.append(b / b.sum())
            out.append(row[0] @ p.reshape(self.m, self.m) @ row[1])
        return np.exp(-np.array(out)) * dirs[:, 2] ** 2

    def images(self, p, leds):
        """log I_j = common + log(1 + nu.l) - 3/2 log(|X - l|^2 / d^2); returns pieces."""
        S = np.exp(p); s = self.r2 * S
        nu = np.stack([Nk @ S for Nk in self.N], 1)
        a = 1 + nu @ leds.T
        rr = 1 - 2 * s[:, None] * (self.U @ leds.T) + s[:, None] ** 2 * np.sum(leds**2, 1)
        common = 3 * np.log(s) - np.log(np.linalg.norm(nu, axis=1))
        with np.errstate(invalid="ignore", divide="ignore"):
            rel = (np.log(a) - 1.5 * np.log(rr)).T
        return rel, common, nu, s, a


def reconstruct(grid, y, leds, sigma, known_radiometry=False, tau=3.0, d0=25.0, iters=60):
    """MAP depth from log images ``y`` (K x n); free albedo unless ``known_radiometry``."""
    g, n = grid, grid.n
    leds = np.asarray(leds, float)

    def evaluate(p):
        rel, com, nu, s, a = g.images(p, leds)
        if not np.all(a > .02):
            return np.inf, None
        r = rel + com - y if known_radiometry else (rel - y) - (rel - y).mean(0)
        q = g.Reg @ p
        return np.sum((r * g.w) ** 2) / sigma**2 + q @ q / tau**2, (nu, s, a, r, q)

    p = -np.log(d0 * g.r2) * np.ones(n)
    c, st = evaluate(p)
    lam, k = 1e-2, 0
    RR = g.Reg.T @ g.Reg / tau**2
    for k in range(iters):
        nu, s, a, r, q = st
        S = np.exp(p)
        rows = []
        for j, l in enumerate(leds):
            ul, l2 = g.U @ l, l @ l
            J = (l[0] * g.N[0] + l[1] * g.N[1] + l[2] * g.N[2]) / a[:, j, None]
            J -= np.diag(1.5 * g.r2 * (-2 * ul + 2 * s * l2) / (1 - 2 * s * ul + s**2 * l2))
            rows.append(J)
        J = np.stack(rows)
        if known_radiometry:
            nn = np.sum(nu**2, 1)
            J = J + np.diag(3 / S) - sum((nu[:, i] / nn)[:, None] * g.N[i] for i in range(3))
        else:
            J = J - J.mean(0)
        J = (J * S * g.w[:, None]).reshape(-1, n)
        H = J.T @ J / sigma**2 + RR
        b = J.T @ (r * g.w).ravel() / sigma**2 + g.Reg.T @ q / tau**2
        for _ in range(12):
            dp = -np.linalg.solve(H + lam * np.diag(np.diag(H)), b)
            c2, s2 = evaluate(p + dp)
            if c2 < c:
                break
            lam *= 5
        else:
            break
        small = c - c2 < 1e-7 * c
        p, c, st, lam = p + dp, c2, s2, max(lam / 5, 1e-10)
        if small:
            break
    return p, dict(cost=float(c), iterations=k + 1)
