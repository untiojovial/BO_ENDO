"""Numerical cross-examination of every statement in docs/THEORY.md."""
import numpy as np
from common import deg, save, slope
from endogauge import elastic, hj, quotient, ratio_gauge as rg, scale_info as si, sh_nullspace as sh
from endogauge.radiometry import irradiance

rng = np.random.default_rng(20260117)
out = {}

# 2.5 -- general co-located reflectance -----------------------------------------
h, dh = lambda p: .02 * np.cos(2 * p) + .01 * np.sin(3 * p), lambda p: -.04 * np.sin(2 * p) + .03 * np.cos(3 * p)
out["brdf_ghosts"] = [dict(ks=ks, exponent=m, **hj.characteristics_brdf(
    h, dh, lambda c: (1 - ks) * c + ks * c**m, lambda c: (1 - ks) + ks * m * c ** (m - 1), .4, 1.0))
    for ks, m in ((0.0, 1), (0.4, 20), (0.7, 50))]

# 3.2 and 3.4 -- random non-axisymmetric ghosts stay inside both bands ------------
tm, viol, slack = deg(60), 0, []
n_ghosts = 0
while n_ghosts < 40:
    a, b = rng.normal(size=4), rng.normal(size=4)
    amp = rng.uniform(.005, .05)
    k = np.arange(1, 5)
    gr = lambda p: amp * (np.cos(np.outer(p, k)) @ a + np.sin(np.outer(p, k)) @ b) / k.size
    dg = lambda p: amp * (-np.sin(np.outer(p, k)) @ (a * k) + np.cos(np.outer(p, k)) @ (b * k)) / k.size
    try:
        s = hj.characteristics_cylinder(gr, dg, deg(20), tm, n_phi=64, n_theta=30)
    except ValueError:
        continue
    if s["jac"].min() <= 0:
        continue
    n_ghosts += 1
    lo, up = hj.ambiguity_band(s["theta"], tm)
    cl, cu = hj.band_closed_form(s["theta"], tm)
    d2 = 2 * s["v"]
    dc2 = 1 / np.sin(s["theta"]) ** 2
    viol += int(np.sum(d2 > up[:, None] ** 2 * (1 + 1e-9)) + np.sum(d2 < lo[:, None] ** 2 * (1 - 1e-9)))
    slack.append([np.min(d2 / dc2[:, None] - cl[:, None]), np.min(cu[:, None] - d2 / dc2[:, None])])
sl = []
for m in np.arange(30, 86, 5):
    t = np.linspace(deg(3), deg(m), 60)
    lo, up = hj.ambiguity_band(t, deg(m))
    cl, cu = hj.band_closed_form(t, deg(m))
    sl.append([m, np.min((lo * np.sin(t)) ** 2 - cl), np.min(cu - (up * np.sin(t)) ** 2)])
out["band"] = dict(random_ghosts=n_ghosts, violations=viol, min_slack_random=np.min(slack, 0), closed_form_min_slack=np.min(np.array(sl)[:, 1:], 0))

# 3.6 -- maximal solution, no symmetry -----------------------------------------
rows = []
for n in (60, 120, 240):
    t, p = np.linspace(.35, 1., n), 2 * np.pi * np.arange(96) / 96
    T, P = np.meshgrid(t, p, indexing="ij")
    e = np.abs(hj.maximal_solution(hj.q_cyl(T), t, p)[:, 0] / hj.ghost_axisymmetric(t, 1., hj.q_cyl(1.) / 2) - 1).max()
    g, dg = lambda x: .25 * np.cos(3 * x) + .1, lambda x: -.75 * np.sin(3 * x)
    vm = hj.maximal_solution(np.sqrt(hj.ghost_pair_q2(T, P, g, dg)), t, p)
    d = np.maximum(*hj.ghost_pair_depth(T, P, g))
    rows.append(dict(n=n, axisymmetric_error=e, pair_min_excess=np.min(2 * vm / d**2 - 1), pair_max_excess=np.max(2 * vm / d**2 - 1)))
out["maximal"] = rows

# 4.2 -- leading terms of the scale sensitivity ----------------------------------
X, nr = si.tube_scene(20, np.linspace(12, 45, 5), np.linspace(0, 2 * np.pi, 9)[:-1])
R0, c0 = si.rot([1, 2, .5], .3), np.array([3., -2, 1])
Xc, nc = (X - c0) @ R0, nr @ R0
d = np.linalg.norm(Xc, axis=1); u = Xc / d[:, None]; cos = -np.sum(nc * u, 1)
def leading(L, w):
    m1, M = w @ L, (L * w[:, None]).T @ L
    if np.linalg.norm(m1) > 1e-12:
        return -((3 * u + nc / cos[:, None]) @ m1) / d
    return -(15 * np.einsum("ij,jk,ik->i", u, M, u) - 3 * np.trace(M) + 6 / cos * np.einsum("ij,jk,ik->i", nc, M, u)) / d**2
ds = np.array([1., .5, .25, .125])
res = {}
for name, L in (("single", np.array([[1., 0, 0]])), ("pair", np.array([[1., 0, 0], [-1, 0, 0]])), ("ring3", rg.regular_ring(3, .2))):
    w = np.full(len(L), 1 / len(L))
    err = [np.abs(si.scale_sensitivity(Xc, nc, L * q, w) - np.mean(si.scale_sensitivity(Xc, nc, L * 0, w)) - leading(L * q, w)).max() for q in ds]
    res[name] = slope(ds, err)
out["sensitivity_remainder_order"] = res

# 4.5 -- free normals, exact ghosts for three non-collinear frames -----------------
C = np.array([[0., 0, 0], [4, 1, 0], [-1, 5, 3]]); led = np.array([3., 0, 0])
def light(lam, x):
    s = C * lam + led; r = s - lam * x
    return r / np.linalg.norm(r, axis=1)[:, None] ** 3
mis, tilt = 0., 0.
for lam in (.9, 1.1):
    for x, n0 in zip(X, nr):
        b = n0 + np.linalg.pinv(light(lam, x)) @ (light(1., x) - light(lam, x)) @ n0
        mis = max(mis, np.abs(light(lam, x) @ b / (light(1., x) @ n0) - 1).max())
        tilt = max(tilt, np.degrees(np.arccos(np.clip(b @ n0 / np.linalg.norm(b), -1, 1))))
out["free_normals"] = dict(image_mismatch=mis, max_normal_change_deg=tilt)

# 4.6 -- closed-form radius against linear programming ------------------------------
S = si.sensitivity_matrix(X, nr, [(np.eye(3), np.zeros(3))], np.array([[3., 0, 0]]))
D = np.linalg.norm(X[:, None] - X[None], axis=2)
ii, jj = np.triu_indices(len(X), 1)
lp = [(e, h_, si.bounded_error_radius(S, e, h_, np.c_[ii, jj], D[ii, jj]), si.closed_form_radius(S[0], e, h_, D))
      for e, h_ in ((.02, 0.), (.02, .01), (0., .01), (.01, .05), (.05, .002))]
out["radius"] = dict(cases=[dict(eps=a, eta=b, lp=c, closed=q) for a, b, c, q in lp], max_rel_error=max(abs(c / q - 1) for *_, c, q in lp))

# 5.1 -- remainder bound ------------------------------------------------------------
worst = 0.
for _ in range(20000):
    a, b = rng.normal(size=3), rng.normal(size=3)
    a /= np.linalg.norm(a); b /= np.linalg.norm(b)
    c = -a @ b
    if c < .05:
        continue
    e = rng.normal(size=3); e *= rng.uniform(0, .95 * c) / np.linalg.norm(e)
    r = np.linalg.norm(e)
    F = (c + b @ e) / np.linalg.norm(a - e) ** 3
    worst = max(worst, abs(np.log(F / c) - e @ (3 * a + b / c)) / rg.remainder_bound(r, c))
out["remainder"] = dict(samples=20000, max_ratio_to_bound=worst)

# 5.3 -- unknown inter-LED gains -------------------------------------------------------
nul = {}
for name, L in (("K2", rg.regular_ring(2)), ("K3", rg.regular_ring(3)), ("K4", rg.regular_ring(4)), ("staggered", rg.staggered_square(.5))):
    A, Xg, Yg = rg.gnomonic_operator(10, L)
    r3 = (1 + Xg**2 + Yg**2) ** -1.5
    G = np.kron(np.eye(len(L) - 1), r3[:, None])
    f = lambda B: int(np.sum(np.linalg.svd(B / np.linalg.norm(B, axis=0), compute_uv=False) < 1e-8))
    nul[name] = dict(known_gains=f(A), free_gains=f(np.hstack([A, G])))
out["unknown_gain_nullity"] = nul
A, Xg, Yg = rg.gnomonic_operator(18, rg.regular_ring(2))
r2 = 1 + Xg**2 + Yg**2                                      # K = 2: l_2 - l_1 = -2 e_x
C2 = Xg / ((1 + Yg**2) * np.sqrt(r2))
out["two_led_gain_ghost_residual"] = float(np.abs(A @ C2 / 2 - r2**-1.5).max())

# 5.5 -- pixelwise information -----------------------------------------------------------
dev = {3: 0., 4: 0., 5: 0., 6: 0., 8: 0.}
for _ in range(200):
    a = np.r_[rng.normal(size=2) * .5, 1]; a /= np.linalg.norm(a)
    g = rng.normal(size=3) * .6; g -= (g @ a) * a
    nu = (-a + g) / 20.; ph = rng.uniform(0, 2 * np.pi)
    ref = rg.ring_depth_information(a, 20., g, 6, 1., ph)
    for K in dev:
        de = .02
        dev[K] = max(dev[K], abs(rg.depth_information(a, 20., nu, rg.regular_ring(K, ph) * de) / de**4 - rg.ring_depth_information(a, 20., g, K, 1., ph)) / ref)
cyl = []
for th in (15, 30, 40, 45, 50, 60, 75):
    t = deg(th); a = np.array([np.sin(t), 0, np.cos(t)]); et = np.array([np.cos(t), 0, -np.sin(t)])
    dd = 20 / np.sin(t)
    cyl.append(dict(theta=th, normalised=rg.depth_information(a, dd, (-a - et / np.tan(t)) / dd, rg.regular_ring(6) * .05) / (.05 / dd) ** 4, predicted=9 / 8 * np.cos(2 * t) ** 2))
out["pixel_information"] = dict(max_deviation_relative_to_K6={str(k): v for k, v in dev.items()}, cylinder=cyl)

# 5.6 / 5.7 -- designs --------------------------------------------------------------------
best = 0.; gap = np.inf; hz = .5; ths = deg(np.array([15, 35, 60]))
for _ in range(60000):
    K = int(rng.integers(3, 8)); r = rng.random(K) ** .15; a = rng.random(K) * 2 * np.pi; w = rng.dirichlet(np.full(K, 6.))
    M = rg.pixel_information(np.c_[r * np.cos(a), r * np.sin(a), np.zeros(K)], w)
    best = max(best, np.linalg.eigvalsh(M[:2, :2])[0])
    if K >= 4:
        M = rg.pixel_information(np.c_[r * np.cos(a), r * np.sin(a), rng.choice([-hz, hz], K) * rng.random(K) ** .1], w)
        if np.linalg.cond(M) < 1e8:
            Mi = np.linalg.inv(M)
            for t in ths:
                gap = min(gap, (.5 * np.sin(t) ** 2 * (Mi[0, 0] + Mi[1, 1]) + np.cos(t) ** 2 * Mi[2, 2]) / (2 * np.sin(t) ** 2 + np.cos(t) ** 2 / hz**2))
a = np.array([.4, .3, np.sqrt(.75)]); g = np.array([.3, -.2, 0]); g -= g @ a * a
stag = [abs(1 / np.sqrt(rg.depth_information(a, 20., (-a + g) / 20., rg.staggered_square(hz, .2) * de)) / rg.staggered_depth_std(np.arccos(a[2]), 20., de, hz, 1.) - 1) for de in ds * .4]
out["design"] = dict(samples=60000, best_random_lambda_min=best, best_random_ratio_to_bound=gap, staggered_relative_error=stag, staggered_error_order=slope(ds, stag))

# 6.1 -- minimax pose under elastic budget --------------------------------------------------
worst_ratio, att = 0., np.inf
for _ in range(200):
    n, p, mB = 12, 3, 4
    H = rng.normal(size=(n, n)); H = H @ H.T + .1 * np.eye(n)
    B, Cm = rng.normal(size=(mB, n)), rng.normal(size=(p, n))
    Z = np.linalg.svd(B)[2][mB:].T
    A = Z.T @ H @ Z; rad = np.sqrt(2 * np.linalg.eigvalsh(Cm @ Z @ np.linalg.solve(A, Z.T @ Cm.T))[-1])
    Lc = np.linalg.inv(np.linalg.cholesky(H)).T
    x = Lc @ (lambda q: q / np.linalg.norm(q, axis=0))(rng.normal(size=(n, 400))) * np.sqrt(2)      # E = 1
    y = B @ x
    xs = np.linalg.solve(H, B.T) @ np.linalg.solve(B @ np.linalg.solve(H, B.T), y)              # minimum energy
    worst_ratio = max(worst_ratio, np.max(np.linalg.norm(Cm @ (x - xs), axis=0)) / rad)
    val, vec = np.linalg.eigh(Cm @ Z @ np.linalg.solve(A, Z.T @ Cm.T)); q = vec[:, -1]
    z = Z @ np.linalg.solve(A, Z.T @ Cm.T @ q); z *= np.sqrt(2 / (z @ H @ z))
    att = min(att, np.linalg.norm(Cm @ z) / rad)
beam = {}
for ell in (80., 320.):
    k = elastic.condensed_stiffness(20., ell, 1.5, 1., .4, 0)[0, 0]
    beam[str(ell)] = k / elastic.beam_stiffness(20., ell, 1.5, 1., .4)["axial"]
out["pose"] = dict(trials=200, max_error_over_radius=worst_ratio, attained=att, axial_shell_over_beam=beam)

# 6.3 -- certificates ------------------------------------------------------------------------
N = 15; modes = np.linalg.qr(rng.normal(size=(3 * N, 8)))[0]; stiff = rng.uniform(.5, 4, 8)
bad = dict(triangle=0, symmetry=0, cycle=0, lower=0)
for _ in range(400):
    x, y, z = rng.normal(size=(3, 3, N)); y = x + .3 * y; z = x + .3 * z
    r, s = rng.uniform(0, 1.5, 2); dd = lambda p, q, e: quotient.deformable_distance(p, q, modes, stiff, e)
    a, b = dd(x, y, r), dd(y, z, s)
    bad["triangle"] += dd(x, z, r + s) > a + b + 1e-9
    bad["symmetry"] += abs(dd(y, x, r) - a) > 1e-9
    cyc = dd(x, y, r + s) / 2
    bad["cycle"] += max(dd(x, z, r), dd(y, z, s)) < cyc - 1e-9
    bad["lower"] += dd(x, y, 0) - quotient.gauge_radius(modes, stiff, r, N) > a + 1e-9
out["certificates"] = dict(trials=400, violations=bad)

# 7.1 -- spherical harmonics --------------------------------------------------------------------
al = np.array([.2, .1, .05]); shr = []
for L in range(4):
    v = np.array([sh.cap_residual(4., q, L) for q in al])
    shr.append(dict(L=L, exponent=slope(al, v[:, 0]), min_ratio_residual_to_bound=np.min(v[:, 0] / v[:, 1]),
                    great_circle=slope(np.array([.4, .2]), [sh.angular_residual(1., q, L) for q in (.4, .2)])))
wide = [dict(z=z, L=L, ratio=(lambda q: q[0] / q[1])(sh.cap_residual(z, .6, L))) for z in (2., 6., 12.) for L in (0, 1, 2, 3)]
out["sh"] = dict(aperture=shr, wide_min_ratio=min(q["ratio"] for q in wide), wide_max_ratio=max(q["ratio"] for q in wide))
save(out, "phase2", "audit.json")
