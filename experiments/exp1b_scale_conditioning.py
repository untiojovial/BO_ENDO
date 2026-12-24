"""Exp. 1B: conditioning of metric scale with an offset source (single, pair, ring)."""
import numpy as np

from common import save, slope
from endogauge import radiometry as rad, scale_info as si

R = 20.0
nz, nphi = 8, 16
z = np.linspace(22, 60, nz); phi = 2 * np.pi * np.arange(nphi) / nphi
X, n = si.tube_scene(R, z, phi)
N = len(X)
axial = [(np.eye(3), np.array([0.0, 0, c])) for c in (0, 4, 8, 12)]
lateral = [(si.rot([0, 1, 0], a), np.array([x, y, c])) for a, x, y, c in ((0, 0, 0, 0), (0.25, 5, 2, 3), (-0.2, -4, 5, 6), (0.15, 3, -6, 9))]
sources = dict(single=lambda d: np.array([[d, 0, 0]]), pair=lambda d: rad.ring(2, d), ring3=lambda d: rad.ring(3, d), ring4=lambda d: rad.ring(4, d))
deltas = np.array([1.0, 1.5, 2, 3, 4, 5])
# edges of the point grid, for the Lipschitz albedo constraint
idx = np.arange(N).reshape(nz, nphi)
edges = np.array([(idx[i, j], idx[i + 1, j]) for i in range(nz - 1) for j in range(nphi)] + [(idx[i, j], idx[i, (j + 1) % nphi]) for i in range(nz) for j in range(nphi)])
length = np.linalg.norm(X[edges[:, 0]] - X[edges[:, 1]], axis=1)
sigma = 0.02  # relative radiometric noise per sample
eps = 0.02    # bounded radiometric model error
out = dict(R=R, n_points=N, sigma=sigma, eps=eps, deltas=deltas, mean_distance=float(np.mean([np.linalg.norm(X - c, axis=1).mean() for _, c in axial])))
tab = {}
for path, poses in (("axial", axial), ("lateral", lateral)):
    for name, f in sources.items():
        J, Jn, B = [], [], []
        for d in deltas:
            S = si.sensitivity_matrix(X, n, poses, f(d))
            J.append(si.information(S, sigma)); Jn.append(si.information_free_normals(X, n, poses, S, sigma)); B.append(eps / si.quotient_sup_norm(S))
        tab[f"{path}/{name}"] = dict(std_scale=1 / np.sqrt(J), std_scale_free_normals=1 / np.sqrt(Jn), bounded_error=B,
                                     exponent_std=slope(deltas[:3], 1 / np.sqrt(J[:3])), exponent_std_free_normals=slope(deltas[:3], 1 / np.sqrt(Jn[:3])),
                                     exponent_bounded=slope(deltas[:3], np.array(B[:3])))
out["table"] = tab
# degenerate cases
S1 = si.sensitivity_matrix(X, n, axial[:1], sources["single"](3.0))
out["single_view_information"] = si.information(S1, sigma)
S3 = si.sensitivity_matrix(X, n, lateral[:3], sources["single"](3.0))
out["three_generic_views_free_normals"] = si.information_free_normals(X, n, lateral[:3], S3, sigma)
out["three_generic_views_known_normals"] = si.information(S3, sigma)
S0 = si.sensitivity_matrix(X, n, lateral, np.zeros((1, 3)))
out["colocated_information"] = si.information(S0, sigma)
# single view: the error is set by the albedo variation, not by the noise
etas = [0.0, 1e-4, 1e-3, 1e-2]
sv = {}
for nm in ("single", "ring3"):
    for d in (2.0, 4.0):
        S = si.sensitivity_matrix(X, n, axial[:1], sources[nm](d))
        sv[f"{nm}/{d:g}"] = [si.bounded_error_radius(S, eps, e, edges, length) for e in etas]
out["single_view_bounded_error_vs_eta"] = dict(eta_per_mm=etas, **sv)
mv = {}
for nm in ("single", "ring3"):
    S = si.sensitivity_matrix(X, n, axial, sources[nm](3.0))
    mv[nm] = [si.bounded_error_radius(S, eps, e, edges, length) for e in etas + [None]]
out["four_views_bounded_error_vs_eta"] = dict(eta_per_mm=etas + ["free"], **mv)
# conditioning against distance for a fixed 3 mm source (scaled tube)
dist = []
for f in (0.4, 0.6, 1.0, 1.5, 2.0, 3.0):
    Xs = X * f; ps = [(Q, c * f) for Q, c in lateral]
    dist.append([float(np.mean(np.linalg.norm(Xs, axis=1)))] + [1 / np.sqrt(si.information(si.sensitivity_matrix(Xs, n, ps, sources[s](3.0)), sigma)) for s in ("single", "ring3")])
dist = np.array(dist)
out["std_vs_distance"] = dict(distance=dist[:, 0], single=dist[:, 1], ring3=dist[:, 2], exponent_single=slope(dist[2:, 0], dist[2:, 1]), exponent_ring3=slope(dist[2:, 0], dist[2:, 2]))
save(out, "phase1", "exp1b.json")
