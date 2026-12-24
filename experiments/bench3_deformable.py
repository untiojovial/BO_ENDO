"""Bench 3: deformable odometry and ground-truth-free certificates."""
import os
import re
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import defcol
from endogauge import elastic as el, quotient as qt


def level(clip):
    """Deformation tag of a clip name, e.g. ``high`` or ``exp_tail_warp``."""
    return re.match(r"c\d_[a-z0-9]+_[pt]\d+_v\d+_(.+)_w\d{4}_reff_\d+$", clip).group(1)


# ------------------------------------------------- synthetic anchored tube -----
def tube_job(a):
    ell, m, cfg = a
    T = el.AnchoredTube(cfg["R"], cfg["visible"], ell, cfg["h"], cfg["Y"], cfg["nu"], m, cfg["elements"])
    rng = np.random.default_rng([cfg["seed"], int(ell), m])
    rows = []

    def add(kind, x, **k):
        E = T.energy(x); rad = T.radius(E); xi = T.pose(x)
        rows.append(dict(ell=ell, m=m, family=kind, rigid_error=float(abs(xi)), minimum_energy_error=float(abs(xi - T.minimum_energy_pose(x))), radius=rad, **k))

    add("worst", T.worst(1.0))
    for _ in range(cfg["trials"]):
        x = np.linalg.solve(T.S.T, rng.normal(size=T.H.shape[0]))
        add("gaussian", x / np.sqrt(T.energy(x)))
        z0 = rng.uniform(0, T.z[-1])
        x = T.ring_load(z0, cfg["ring_width"])
        add("band", x * rng.uniform(*cfg["amplitude"]) / np.abs(T.radial(x)).max(), z0=float(z0))
    curve = []
    for A in cfg["curve_amplitudes"]:
        e = []
        for z0 in np.linspace(cfg["visible"], T.z[-1] - 2 * cfg["ring_width"], 9):
            x = T.ring_load(z0, cfg["ring_width"])
            x = x * A / np.abs(T.radial(x)).max()
            e.append([abs(T.pose(x)), abs(T.pose(x) - T.minimum_energy_pose(x)), T.radius(T.energy(x))])
        e = np.array(e)
        curve.append(dict(ell=ell, m=m, amplitude=A, rigid=float(e[:, 0].max()), minimum_energy=float(e[:, 1].max()), radius=float(e[:, 2].max())))
    return rows, curve


# ------------------------------------------------- scanned colon, given motion --
def rot_angle(R):
    return float(np.degrees(np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1))))


def ate(P, Q):
    R, t = qt.kabsch(P.T, Q.T)
    return float(np.sqrt(np.mean(np.sum((R @ P.T + t[:, None] - Q.T) ** 2, 0))))


def trimmed(X, Y, keep=.5, it=15):
    """Least-trimmed-squares rigid fit: the most static half of the points."""
    w = np.ones(X.shape[1])
    for _ in range(it):
        R, t = qt.kabsch(X, Y, w)
        e = np.sum((R @ X + t[:, None] - Y) ** 2, 0)
        w = (e <= np.quantile(e, keep)).astype(float)
    return R, t


def clip_job(a):
    """Rigid odometry with perfect tracks and perfect depth: only deformation can fail."""
    name, cfg = a
    poses, V0, F, W = defcol.load(name, check=False)
    rng = np.random.default_rng([cfg["seed"], sum(map(ord, name))])
    idx = rng.choice(len(V0), cfg["candidates"], replace=False)
    n = len(poses)
    vis = np.stack([defcol.Caster(W[t], F).visible(poses[t][:3, 3], idx) & (np.linalg.norm(W[t][idx] - poses[t][:3, 3], axis=1) < cfg["range"]) for t in range(n)])
    cam = lambda t: ((W[t][idx] - poses[t][:3, 3]) @ poses[t][:3, :3]).T
    truth = poses[:, :3, 3]
    chains = {}
    for nm, fit in (("rigid", qt.kabsch), ("trimmed", trimmed)):
        R, t = poses[0][:3, :3], poses[0][:3, 3]
        c = [t]
        for k in range(1, n):
            s = vis[k - 1] & vis[k]
            dR, dt = fit(cam(k)[:, s], cam(k - 1)[:, s])
            R, t = R @ dR, R @ dt + t
            c.append(t)
        c = np.array(c)
        chains[nm] = dict(ate=ate(c, truth), final_drift=float(np.linalg.norm(c[-1] - truth[-1])))
    hidden, shape = [], []
    for k in range(n):                                       # localisation against the rest anatomy
        s = vis[k]
        R, t = qt.kabsch(W[k][idx[s]].T, V0[idx[s]].T)
        hidden.append([np.linalg.norm(R @ truth[k] + t - truth[k]), rot_angle(R)])
        shape.append(np.sqrt(np.mean(np.sum((R @ W[k][idx[s]].T + t[:, None] - V0[idx[s]].T) ** 2, 0))))
    hidden = np.array(hidden)
    od = dict(clip=name, level=level(name), path_length=float(np.linalg.norm(np.diff(truth, axis=0), axis=1).sum()), chains=chains,
              hidden_translation_rms=float(np.sqrt(np.mean(hidden[:, 0] ** 2))), hidden_translation_max=float(hidden[:, 0].max()),
              hidden_rotation_max_deg=float(hidden[:, 1].max()), nonrigid_rms_max=float(np.max(shape)))
    # certificates ---------------------------------------------------------------
    cert = []
    pairs = [(i, j) for i in range(0, n, cfg["pair_step"]) for j in range(i + cfg["min_gap"], n, cfg["pair_step"])]
    pairs = [p for p in pairs if (vis[p[0]] & vis[p[1]]).sum() >= cfg["cert_points"]]
    if len(pairs) > cfg["pairs"]:
        pairs = [pairs[q] for q in rng.choice(len(pairs), cfg["pairs"], replace=False)]
    for i, j in pairs:
        s = rng.choice(np.flatnonzero(vis[i] & vis[j]), cfg["cert_points"], replace=False)
        X0, Y0 = cam(i)[:, s], cam(j)[:, s]
        Lp = qt.gradient_laplacian(X0); eig = np.linalg.eigh(Lp)
        R, t = qt.kabsch(X0, Y0)
        true_budget = qt.gradient_norm(R @ X0 + t[:, None] - Y0, Lp)
        rad = [qt.gradient_gauge_radius(eig, r, len(s)) for r in cfg["budgets"]]
        for err, mag in cfg["errors"]:
            Y = Y0.copy()
            if err == "scale":
                Y = Y * (1 + mag)
            elif err == "bend":                               # accumulated heading drift along the depth
                z = (Y[2] - Y[2].min()) / np.ptp(Y[2]); g = np.radians(mag) * z
                c_ = Y.mean(1)
                Y = np.stack([np.cos(g) * (Y[0] - c_[0]) + np.sin(g) * (Y[2] - c_[2]), Y[1] - c_[1], -np.sin(g) * (Y[0] - c_[0]) + np.cos(g) * (Y[2] - c_[2])]) + c_[:, None]
            elif err == "outliers":                           # local failure on a fraction of the points
                o = rng.random(len(s)) < mag
                Y[:, o] += rng.normal(size=(3, o.sum())) * cfg["outlier_mm"]
            actual = qt.kabsch_rmse(Y, Y0)
            X = X0 + cfg["noise"] * rng.normal(size=X0.shape); Y = Y + cfg["noise"] * rng.normal(size=Y.shape)
            D = [qt.budget_distance(X, Y, eig, r) for r in cfg["budgets"]]
            d0 = qt.kabsch_rmse(X, Y)
            cert.append(dict(clip=name, level=level(name), pair=[i, j], error=err, magnitude=mag, actual_error=actual, true_budget=true_budget,
                             distance=D, analytic_lower=[max(d0 - q, 0.0) for q in rad]))
    return od, cert


def run(cfg, clips, workers=4, part="all"):
    out = {}
    with ProcessPoolExecutor(workers) as ex:
        if part in ("all", "tube"):
            r = list(ex.map(tube_job, [(l, m, cfg) for l in cfg["ells"] for m in (0, 1)]))
            out.update(tube=[q for x, _ in r for q in x], tube_curve=[q for _, x in r for q in x])
        if part in ("all", "clips"):
            r = list(ex.map(clip_job, [(c, cfg) for c in clips]))
            out.update(odometry=[x for x, _ in r], certificates=[q for _, x in r for q in x])
    return out
