"""Linear Sanders-Koiter shell of revolution (cylinder) and anchored pose ambiguity."""
from __future__ import annotations

import numpy as np

_GP = np.array([-1, 1]) / np.sqrt(3)


def _hermite(xi, L):
    N = np.array([(1 - xi) ** 2 * (2 + xi) / 4, L * (1 - xi) ** 2 * (1 + xi) / 8,
                  (1 + xi) ** 2 * (2 - xi) / 4, L * (1 + xi) ** 2 * (xi - 1) / 8])
    dN = np.array([3 * (xi**2 - 1) / 4, L * (3 * xi**2 - 2 * xi - 1) / 8,
                   3 * (1 - xi**2) / 4, L * (3 * xi**2 + 2 * xi - 1) / 8]) * 2 / L
    ddN = np.array([6 * xi / 4, L * (6 * xi - 2) / 8, -6 * xi / 4, L * (6 * xi + 2) / 8]) * 4 / L**2
    return N, dN, ddN


def shell_stiffness(R, ell, h, Y, nu, m, ne=80):
    """Stiffness of circumferential harmonic ``m`` on a tube 0 <= z <= ell.

    Displacements u = U cos(m phi) (axial), v = V sin(m phi), w = W cos(m phi)
    (outward).  For m = 0 the pure torsion mode v = V is returned separately by
    ``torsion_stiffness``.  All three fields use cubic Hermite elements.
    """
    L = ell / ne
    nd = 6 * (ne + 1)
    K = np.zeros((nd, nd))
    C = Y * h / (1 - nu**2)
    B = Y * h**3 / (12 * (1 - nu**2))
    ang = 2 * np.pi if m == 0 else np.pi
    gp, gw = np.polynomial.legendre.leggauss(4)
    Ke = np.zeros((12, 12))
    iu, iv, iw = [0, 1, 6, 7], [2, 3, 8, 9], [4, 5, 10, 11]
    for xi, wt in zip(gp, gw):
        N, d, dd = _hermite(xi, L)
        z = np.zeros
        ezz = z(12); epp = z(12); g = z(12); kzz = z(12); kpp = z(12); kzp = z(12)
        ezz[iu] = d
        epp[iv] = m * N / R; epp[iw] = N / R
        g[iu] = -m * N / R; g[iv] = d
        kzz[iw] = -dd
        kpp[iw] = m**2 * N / R**2; kpp[iv] = m * N / R**2
        # Sanders twist: (1/R)( m W' + (3/4) V' + m U/(4 R) )
        kzp[iw] = m * d / R; kzp[iv] = 0.75 * d / R; kzp[iu] = m * N / (4 * R**2)
        E = lambda a, b: np.outer(a, b)
        Ke += wt * L / 2 * R * ang * (
            C * (E(ezz, ezz) + E(epp, epp) + nu * (E(ezz, epp) + E(epp, ezz)) + (1 - nu) / 2 * E(g, g))
            + B * (E(kzz, kzz) + E(kpp, kpp) + nu * (E(kzz, kpp) + E(kpp, kzz)) + 2 * (1 - nu) * E(kzp, kzp)))
    for e in range(ne):
        s = slice(6 * e, 6 * e + 12)
        K[s, s] += Ke
    return K


def condensed_stiffness(R, ell, h, Y, nu, m, ne=80):
    """Stiffness seen by a rigid motion of the visible end; other end clamped.

    ``m = 0``: 1x1 for axial translation.  ``m = 1``: 2x2 for lateral
    translation along x and rotation about y (referred to the visible end).
    """
    K = shell_stiffness(R, ell, h, Y, nu, m, ne)
    n = K.shape[0]
    if m == 0:
        keep = np.array([i for i in range(n) if i % 6 not in (2, 3)])
        K = K[np.ix_(keep, keep)]
        idx = {k: i for i, k in enumerate(keep)}
    else:
        idx = {i: i for i in range(n)}
    n = K.shape[0]
    clamp = [idx[k] for k in range(6 * (ne), 6 * (ne + 1)) if k in idx]
    vis = [idx[k] for k in range(6) if k in idx]
    free = np.setdiff1d(np.arange(n), clamp + vis)
    Kc = K[np.ix_(vis, vis)] - K[np.ix_(vis, free)] @ np.linalg.solve(K[np.ix_(free, free)], K[np.ix_(free, vis)])
    if m == 0:
        T = np.array([[1.0], [0], [0], [0]])  # U, U', W, W'
    else:
        # lateral translation x: v = -sin, w = cos ; rotation about y: u = -R cos*, w = z cos, v = -z sin
        T = np.array([[0, -R], [0, 0], [-1, 0], [0, -1], [1, 0], [0, 1.0]])
    return T.T @ Kc @ T


def beam_stiffness(R, ell, h, Y, nu):
    """Thin-tube beam values: axial, torsional, and lateral 2x2 block (Timoshenko)."""
    A, I, G = 2 * np.pi * R * h, np.pi * R**3 * h, Y / (2 * (1 + nu))
    ks = 0.5
    Phi = 12 * Y * I / (ks * G * A * ell**2)
    a = Y * I / (ell**3 * (1 + Phi))
    lat = a * np.array([[12, 6 * ell], [6 * ell, (4 + Phi) * ell**2]])
    return dict(axial=Y * A / ell, torsion=G * 2 * I / ell, lateral=lat)


def pose_radius(K, budget, N=None):
    """Exact minimax pose error sup{ sqrt(xi' N xi) : xi' K xi / 2 <= budget }."""
    K = np.atleast_2d(K)
    N = np.eye(len(K)) if N is None else np.atleast_2d(N)
    Li = np.linalg.inv(np.linalg.cholesky(K))
    return float(np.sqrt(2 * budget * np.linalg.eigvalsh(Li @ N @ Li.T)[-1]))


# ---------------------------------------------- partially visible anchored tube
class AnchoredTube:
    """Tube 0 <= z <= a + ell, clamped at the far end, visible for z <= a.

    Images fix the nodal shape of the visible part up to a rigid motion
    (axial for m = 0; lateral and tilt for m = 1).  ``C`` extracts the
    least-squares rigid motion of the visible part and ``Z`` spans the
    displacements that leave every image unchanged (Theorem 6.1).
    """

    def __init__(self, R, a, ell, h, Y, nu, m, ne=60):
        import scipy.linalg as sla

        self.m, self.R, self.z = m, R, np.linspace(0, a + ell, ne + 1)
        K = shell_stiffness(R, a + ell, h, Y, nu, m, ne)
        n = 6 * ne                                           # far end clamped
        keep = np.array([i for i in range(n) if m or i % 6 not in (2, 3)])
        self.keep, self.H = keep, K[np.ix_(keep, keep)]
        pos = {k: i for i, k in enumerate(keep)}
        vis = np.flatnonzero(self.z <= a + 1e-9)
        fields = (0, 4) if m == 0 else (0, 2, 4)
        rows = [pos[6 * i + f] for i in vis for f in fields]
        P = np.zeros((len(rows), len(keep))); P[np.arange(len(rows)), rows] = 1
        rigid = np.array([[1, 0] for _ in vis], float).reshape(-1, 1) if m == 0 else \
            np.array([[[0, -R], [-1, -self.z[i]], [1, self.z[i]]] for i in vis], float).reshape(-1, 2)
        self.C = np.linalg.pinv(rigid) @ P
        self.B = P - rigid @ self.C
        self.Z = sla.null_space(self.B, rcond=1e-10)
        ZHZ = self.Z.T @ self.H @ self.Z
        self.P = self.C @ self.Z @ np.linalg.solve(ZHZ, self.Z.T @ self.C.T)
        self.G = self.Z @ np.linalg.solve(ZHZ, self.Z.T @ self.H)      # component left undetermined
        self.S = np.linalg.cholesky(self.H)

    def radius(self, budget):
        """Minimax error of the first rigid coordinate (translation)."""
        return float(np.sqrt(2 * budget * self.P[0, 0]))

    def energy(self, x):
        return float(x @ self.H @ x / 2)

    def minimum_energy_pose(self, x):
        """Estimate from the images of x only: x - Gx has the same images."""
        return (self.C @ (x - self.G @ x))[0]

    def pose(self, x):
        return (self.C @ x)[0]

    def worst(self, budget):
        x = self.Z @ np.linalg.solve(self.Z.T @ self.H @ self.Z, self.Z.T @ self.C[0])
        return x * np.sqrt(budget / self.energy(x))

    def ring_load(self, z0, width):
        """Response to a radial (m = 0) or lateral (m = 1) Gaussian band load."""
        f = np.zeros(len(self.keep))
        g = np.exp(-(self.z[:-1] - z0) ** 2 / (2 * width**2))
        f[np.flatnonzero(self.keep % 6 == 4)] = -g
        return np.linalg.solve(self.H, f)

    def radial(self, x):
        return x[np.flatnonzero(self.keep % 6 == 4)]
