"""Exp. 1E: albedo-free ratios, residual gauge and optimal LED constellation."""
import numpy as np

from common import save, slope
from endogauge import radiometry as rad, ratio_gauge as rg, scale_info as si

out = {}
# residual gauge at first order ------------------------------------------------
stag = rad.ring(4, 1.0) + np.array([[0, 0, 0.5], [0, 0, 0], [0, 0, 0], [0, 0, 0]])
gauge = {}
for nm, L in (("K2", rad.ring(2, 1.0)), ("K3", rad.ring(3, 1.0)), ("K4", rad.ring(4, 1.0)), ("K6", rad.ring(6, 1.0)), ("K4_staggered", stag)):
    for m in (8, 12):
        A, Xg, Yg = rg.gnomonic_operator(m, L)
        U, s, Vt = np.linalg.svd(A)
        k = int(np.sum(s < 1e-9 * s[0]))
        gauge[f"{nm}/m{m}"] = k
        if nm == "K3" and m == 12:
            v = Vt[-1] / Vt[-1].mean()  # S on z = 1 must be constant: s = C / cos^2
            out["K3_null_vector_max_deviation_from_inverse_cos2"] = float(np.abs(v - 1).max())
out["first_order_gauge_dimension"] = gauge
# in-plane second moment ---------------------------------------------------------
rng = np.random.default_rng(3)
best = []
for K in (2, 3, 4, 5, 6):
    lam = np.linalg.eigvalsh(rg.pixel_information(rad.ring(K, 1.0))[:2, :2])[0]
    rnd = 0
    for _ in range(4000):
        r = np.sqrt(rng.uniform(0, 1, K)); a = rng.uniform(0, 2 * np.pi, K); w = rng.dirichlet(np.ones(K))
        rnd = max(rnd, np.linalg.eigvalsh(rg.pixel_information(np.stack([r * np.cos(a), r * np.sin(a), 0 * a], 1), w)[:2, :2])[0])
    best.append(dict(K=K, regular_ring=lam, best_random=rnd))
out["in_plane_min_eigenvalue"] = best
# pixelwise depth information, exact model ---------------------------------------
u = np.array([np.sin(.8) * np.cos(.4), np.sin(.8) * np.sin(.4), np.cos(.8)]); d = 30.0
nv = -np.array([np.cos(.4), np.sin(.4), 0]) + np.array([.1, .2, -.1]); nv /= np.linalg.norm(nv); nu = nv / (-(nv @ u) * d)
px = {}
for K in (3, 4, 5, 6, 8):
    v = [rg.depth_information(u, d, nu, rad.ring(K, 3.0, a)) for a in np.linspace(0, 2 * np.pi / K, 721)]
    px[K] = dict(min=min(v), max=max(v))
out["pixel_depth_information"] = px
ds = np.array([0.25, 0.5, 1.0])
out["pixel_depth_information_exponent"] = dict(coplanar_K5=slope(ds, [rg.depth_information(u, d, nu, rad.ring(5, x, .3)) for x in ds]),
    staggered_K4=slope(ds, [rg.depth_information(u, d, nu, rad.ring(4, x, .3) + np.array([[0, 0, x / 2]] + [[0, 0, 0]] * 3)) for x in ds]))
# whole-surface posterior with the exact model -------------------------------------
R, sig = 20.0, 0.01
tube = lambda U: np.sqrt(U[:, 0] ** 2 + U[:, 1] ** 2) / R
def layouts(x):
    st = rad.ring(4, x); st[0, 2] += x / 2
    return dict(K3=rad.ring(3, x), K4=rad.ring(4, x), K6=rad.ring(6, x), K4_staggered=st)
deltas = np.array([0.5, 1.0, 2.0, 3.0])
surf = {}
for nm in layouts(1.0):
    med, coef = [], []
    for x in deltas:
        L = layouts(x)[nm]
        J, S, r2 = rg.surface_jacobian(tube, L, m=11, half=0.45, centre=(1.0, 0.0))
        std, sv, Vt = rg.depth_std(J, S, r2, sig * np.sqrt(len(L)))  # fixed total exposure
        med.append(np.median(std)); w = Vt[-1]; coef.append(abs(w.sum()) / np.sqrt(len(w)))
    surf[nm] = dict(median_std_log_depth=med, exponent=slope(deltas[:3], med[:3]), weakest_mode_overlap_with_gauge=coef)
out["surface_reconstruction"] = dict(sigma=sig, deltas=deltas, layouts=surf)
# metric scale of a single deformable frame, shape known up to scale ----------------
z = np.linspace(22, 60, 8); phi = 2 * np.pi * np.arange(16) / 16
X, n = si.tube_scene(R, z, phi)
def mod_scale_std(leds, sigma):
    S = np.stack([rad.scale_sensitivity(X, n, l) for l in leds]); S = S - S.mean(0)
    return sigma * np.sqrt(len(leds)) / np.sqrt(np.sum(S**2))
poses = [(si.rot([0, 1, 0], a), np.array([x, y, c])) for a, x, y, c in ((0, 0, 0, 0), (0.25, 5, 2, 3), (-0.2, -4, 5, 6), (0.15, 3, -6, 9))]
cmp_ = []
for x in (1.0, 2.0, 3.0, 5.0):
    sg = 0.02
    f = lambda L: 1 / np.sqrt(si.information(si.sensitivity_matrix(X, n, poses, L), sg))
    cmp_.append(dict(delta=x, single_led_4_rigid_views=f(np.array([[x, 0, 0]])), fused_ring3_4_rigid_views=f(rad.ring(3, x)),
                     modulated_K2_one_frame=mod_scale_std(rad.ring(2, x), sg), modulated_K3_one_frame=mod_scale_std(rad.ring(3, x), sg), modulated_K4_one_frame=mod_scale_std(rad.ring(4, x), sg)))
out["scale_std_comparison"] = cmp_
save(out, "phase1", "exp1e.json")
