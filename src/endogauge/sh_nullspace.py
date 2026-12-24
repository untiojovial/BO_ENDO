"""Radiance-geometry compensation with bounded spherical-harmonic degree.

A minimal 3D Gaussian renderer: for frozen geometry and opacity the image is
linear in the SH coefficients, so the best attainable PSNR of a displaced
geometry is an ordinary least-squares problem (no optimiser tuning involved).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sps
from scipy.sparse.linalg import lsmr
from scipy.special import sph_harm_y


def real_sh(dirs, L):
    """Real spherical harmonics up to degree L, shape (n, (L+1)^2)."""
    th = np.arccos(np.clip(dirs[:, 2], -1, 1)); ph = np.arctan2(dirs[:, 1], dirs[:, 0])
    out = []
    for l in range(L + 1):
        for m in range(-l, l + 1):
            Y = sph_harm_y(l, abs(m), th, ph)
            out.append(Y.real if m == 0 else np.sqrt(2) * (Y.real if m > 0 else Y.imag))
    return np.stack(out, 1)


def texture(x, y, k):
    """Smooth band-limited texture in [0, 1] with maximal wavenumber k."""
    return 0.5 + 0.17 * np.sin(k * x + 0.3) * np.cos(0.6 * k * y) + 0.13 * np.sin(0.8 * k * y + 1.1) + 0.12 * np.cos(0.7 * k * (x + y) + 2.0)


def camera_rays(npix, fov):
    t = np.tan(fov / 2) * (2 * (np.arange(npix) + 0.5) / npix - 1)
    A, B = np.meshgrid(t, t, indexing="ij")
    return A.ravel(), B.ravel()


def ground_truth(c, rays, k, Z=1.0):
    a, b = rays
    s = Z - c[2]
    return texture(c[0] + s * a, c[1] + s * b, k)


def splat_weights(c, rays, centres, sigma, alpha=0.98, mode="composite"):
    """Rendering weights (sparse pixels x Gaussians).

    ``composite``: front-to-back alpha compositing, as in 3DGS.  Overlapping
    isotropic Gaussians then place the effective surface slightly in front of
    their centres.  ``normalised``: weights summing to one per pixel (opaque
    flat surfels), which removes that offset.
    """
    a, b = rays
    npix = int(np.sqrt(a.size))
    step = b[1] - b[0]
    rel = centres - c
    pa, pb = rel[:, 0] / rel[:, 2], rel[:, 1] / rel[:, 2]
    sp_ = sigma / rel[:, 2]
    order = np.argsort(np.linalg.norm(rel, axis=1))
    T = np.ones(a.size)
    I, J, W = [], [], []
    lo = b[0]
    for g in order:
        r = 4 * sp_[g]
        i0, i1 = int(np.ceil((pa[g] - r - lo) / step)), int(np.floor((pa[g] + r - lo) / step))
        j0, j1 = int(np.ceil((pb[g] - r - lo) / step)), int(np.floor((pb[g] + r - lo) / step))
        i0, j0, i1, j1 = max(i0, 0), max(j0, 0), min(i1, npix - 1), min(j1, npix - 1)
        if i0 > i1 or j0 > j1:
            continue
        ii, jj = np.meshgrid(np.arange(i0, i1 + 1), np.arange(j0, j1 + 1), indexing="ij")
        px = (ii * npix + jj).ravel()
        G = alpha * np.exp(-((a[px] - pa[g]) ** 2 + (b[px] - pb[g]) ** 2) / (2 * sp_[g] ** 2))
        I.append(px); J.append(np.full(px.size, g)); W.append(T[px] * G)
        if mode == "composite":
            T[px] *= 1 - G
    M = sps.csr_matrix((np.concatenate(W), (np.concatenate(I), np.concatenate(J))), shape=(a.size, len(centres)))
    if mode == "normalised":
        M = sps.diags(1 / np.maximum(np.asarray(M.sum(1)).ravel(), 1e-12)) @ M
    return M


def design(cams, rays, centres, sigma, L, mode="composite"):
    blocks = []
    for c in cams:
        W = splat_weights(c, rays, centres, sigma, mode=mode)
        d = c - centres
        d /= np.linalg.norm(d, axis=1, keepdims=True)
        Y = real_sh(d, L)
        blocks.append(sps.hstack([W @ sps.diags(Y[:, q]) for q in range(Y.shape[1])]).tocsr())
    return sps.vstack(blocks).tocsr()


def psnr(res):
    return float(-10 * np.log10(np.mean(res**2)))


def best_psnr(delta, L, train, test, k, fov=0.6, npix=30, ng=30, extent=0.62, ridge=3e-2, Z=1.0, mode="composite"):
    """Best train PSNR (and resulting held-out PSNR) with geometry displaced by ``delta``.

    ``ridge`` penalises the SH coefficients (deviation from mid-grey for the
    constant band) so that Gaussians seen by few pixels stay bounded.
    """
    rays = camera_rays(npix, fov)
    g = np.linspace(-extent, extent, ng) * (Z + delta) / Z
    GX, GY = np.meshgrid(g, g, indexing="ij")
    centres = np.stack([GX.ravel(), GY.ravel(), np.full(GX.size, Z + delta)], 1)
    sigma = 0.62 * (g[1] - g[0])
    A = design(train, rays, centres, sigma, L, mode)
    y = np.concatenate([ground_truth(c, rays, k, Z) for c in train])
    x0 = np.zeros(A.shape[1])
    x0[: len(centres)] = 0.5 * np.sqrt(4 * np.pi)
    x = x0 + lsmr(A, y - A @ x0, damp=ridge, atol=1e-7, btol=1e-7, maxiter=400)[0]
    At = design(test, rays, centres, sigma, L, mode)
    yt = np.concatenate([ground_truth(c, rays, k, Z) for c in test])
    return psnr(A @ x - y), psnr(At @ x - yt)


def angular_residual(delta_k, alpha, L, n=400):
    """Sup-norm-type least-squares residual of cos/sin(delta_k * tan w) on |w|<=alpha.

    Worst texture phase; approximation by trigonometric polynomials of degree L,
    i.e. the restriction of SH of degree <= L to a great circle.
    """
    x, wq = np.polynomial.legendre.leggauss(n)
    w = alpha * x; wq = wq / 2
    B = np.stack([np.ones(n)] + [f(m * w) for m in range(1, L + 1) for f in (np.cos, np.sin)], 1)
    sw = np.sqrt(wq)[:, None]
    Q, sv, _ = np.linalg.svd(B * sw, full_matrices=False)
    Q = Q[:, sv > 1e-13 * sv[0]]
    F = np.stack([np.cos(delta_k * np.tan(w)), np.sin(delta_k * np.tan(w))], 1) * sw
    E = F - Q @ (Q.T @ F)
    return float(np.sqrt(np.linalg.eigvalsh(E.T @ E)[-1]))


def cap_residual(z_scale, alpha, L, n_theta=24, n_psi=64):
    """Phase-averaged residual of cos(k.x) on the cap theta <= alpha, and its bound.

    ``z_scale = |k| * Delta``.  Returns (sqrt<E_L^2>, square root of (7.1)).
    """
    from scipy.special import jv

    x, w = np.polynomial.legendre.leggauss(n_theta)
    th = alpha * (x + 1) / 2
    w = w * np.sin(th); w /= w.sum()
    ps = 2 * np.pi * np.arange(n_psi) / n_psi
    T, P = np.meshgrid(th, ps, indexing="ij")
    sw = np.sqrt(np.repeat(w[:, None] / n_psi, n_psi, 1).ravel())
    dirs = np.stack([np.sin(T) * np.cos(P), np.sin(T) * np.sin(P), np.cos(T)], -1).reshape(-1, 3)
    B = real_sh(dirs, L) * sw[:, None]
    U, s, _ = np.linalg.svd(B, full_matrices=False)
    U = U[:, s > 1e-12 * s[0]]
    e = 0.0
    for phase in (0.0, np.pi / 2):
        r = np.cos(phase + z_scale * np.tan(T) * np.cos(P)).ravel() * sw
        for _ in range(2):
            r = r - U @ (U.T @ r)
        e += r @ r / 2
    z = z_scale * np.tan(th)
    tail = sum(np.sum(w * jv(n, z) ** 2) for n in range(L + 1, L + 60))
    return float(np.sqrt(e)), float(np.sqrt(tail))


# ------------------------------------------------------------------ tubular scene
def tube_albedo(phi, z, k, R):
    """Periodic smooth texture in [0.25, 1]; ``k`` is the axial wavenumber."""
    n = max(1, int(round(k * R)))
    return 0.62 + 0.14 * np.sin(n * phi + 0.4) * np.cos(0.7 * k * z) + 0.12 * np.sin(k * z + 1.3 + np.cos(phi)) + 0.12 * np.cos((n // 2 + 1) * phi - 0.6 * k * z)


def tube_image(c, rays, k, R, lit, zlim):
    """Image of a textured tube from ``c`` looking along +z; NaN outside ``zlim``.

    ``lit``: the source travels with the camera (cos(alpha)/d^2, per-frame
    exposure, display gamma 1/2.2); otherwise the radiance is the albedo.
    """
    D = np.stack([rays[0], rays[1], np.ones(rays[0].size)], 1)
    D /= np.linalg.norm(D, axis=1, keepdims=True)
    A = D[:, 0] ** 2 + D[:, 1] ** 2; B = D[:, 0] * c[0] + D[:, 1] * c[1]
    t = (-B + np.sqrt(B**2 + A * (R**2 - c[0] ** 2 - c[1] ** 2))) / A
    X = c + t[:, None] * D
    I = tube_albedo(np.arctan2(X[:, 1], X[:, 0]), X[:, 2], k, R)
    ok = (X[:, 2] > zlim[0]) & (X[:, 2] < zlim[1])
    if lit:
        I = I * (X[:, 0] * D[:, 0] + X[:, 1] * D[:, 1]) / R / t**2
        I = np.minimum(I / np.quantile(I[ok], 0.95), 1.0) ** (1 / 2.2)
    return np.where(ok, I, np.nan)


def tube_fit(cams, held, assumed, assumed_held, R, scale, L, k, lit, npix=32, fov=1.7, zlim=(12.0, 70.0), step=1.9, ridge=2e-2, mode="normalised", stretch=1.0):
    """Best PSNR when the wall radius is ``scale * R``, the axis is stretched by
    ``stretch`` and the cameras are ``assumed``.

    Geometry, opacity and cameras are frozen, so the optimum over SH colours of
    degree ``L`` is a linear least-squares problem.
    """
    rays = camera_rays(npix, fov)
    nphi, nz = int(round(2 * np.pi * R / step)), int(round((zlim[1] - zlim[0] + 12) / step))
    p, z = np.meshgrid(2 * np.pi * np.arange(nphi) / nphi, stretch * np.linspace(zlim[0] - 6, zlim[1] + 6, nz), indexing="ij")
    Rs = R * scale
    centres = np.stack([Rs * np.cos(p).ravel(), Rs * np.sin(p).ravel(), z.ravel()], 1)
    sig = 0.62 * step * scale

    def system(true, used):
        A, y = [], []
        for c, e in zip(true, used):
            f = centres[:, 2] - e[2] > 4.0
            I = tube_image(c, rays, k, R, lit, zlim); ok = np.isfinite(I)
            W = splat_weights(e, rays, centres[f], sig, mode=mode).tocsr()
            d = e - centres[f]; d /= np.linalg.norm(d, axis=1, keepdims=True)
            Y = real_sh(d, L)
            S = sps.csr_matrix((np.ones(f.sum()), (np.arange(f.sum()), np.flatnonzero(f))), shape=(f.sum(), len(centres)))
            A.append(sps.hstack([W @ sps.diags(Y[:, q]) @ S for q in range(Y.shape[1])]).tocsr()[ok]); y.append(I[ok])
        return sps.vstack(A).tocsr(), np.concatenate(y)

    A, y = system(cams, assumed)
    x0 = np.zeros(A.shape[1]); x0[:len(centres)] = y.mean() * np.sqrt(4 * np.pi)
    x = x0 + lsmr(A, y - A @ x0, damp=ridge, atol=1e-6, btol=1e-6, maxiter=300)[0]
    At, yt = system(held, assumed_held)
    return psnr(A @ x - y), psnr(At @ x - yt)
