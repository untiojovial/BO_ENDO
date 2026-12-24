"""Bench 2: metric scale from an offset source on scanned colon geometry."""
import functools
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import defcol
from endogauge import ratio_gauge as rg, scale_info as si

T_GRID = np.linspace(-1.5, 1.5, 1201)


def emissions(name, x, h=.5):
    one = np.array([[x, 0, 0]])
    return dict(single=[one], pair=[rg.regular_ring(2) * x], ring3=[rg.regular_ring(3) * x],
                ring3_modulated=[l[None] for l in rg.regular_ring(3) * x],
                staggered_modulated=[l[None] for l in rg.staggered_square(h) * x])[name]


def log_signal(X, n, L, t, ks=0.0, m=30):
    """log of the fused signal at scale exp(t), up to a constant; optional specular lobe."""
    f = 0
    for l in L:
        D = l * np.exp(-t) - X
        r = np.linalg.norm(D, axis=1)
        nd = np.sum(n * D, 1) / r
        q = np.maximum(nd, 1e-9)
        if ks:
            H = D / r[:, None] - X / np.linalg.norm(X, axis=1)[:, None]
            H /= np.linalg.norm(H, axis=1)[:, None]
            q = q + ks * np.maximum(np.sum(n * H, 1), 0) ** m
        f = f + q / r**2
    return np.log(f / len(L))


@functools.lru_cache(maxsize=2)
def load(name):
    return defcol.load(name, check=False)


def points(name, cfg, rng):
    poses, _, F, W = load(name)
    fr = np.linspace(0, len(poses) - 1, cfg["views"]).astype(int)
    idx = rng.choice(W.shape[1], cfg["candidates"], replace=False)
    ok = np.ones(len(idx), bool); cam = []
    C = defcol.Caster(W[0], F)
    for t in fr:
        c, Rm = poses[t][:3, 3], poses[t][:3, :3]
        X = (W[0][idx] - c) @ Rm; n = C.N[idx] @ Rm
        n = n * -np.sign(np.sum(n * X, 1, keepdims=True))
        r = np.linalg.norm(X, axis=1)
        ok &= C.visible(c, idx) & (r < 70) & (X[:, 2] / r > np.cos(np.radians(70))) & (-np.sum(n * X, 1) / r > .2)
        cam.append((X, n))
    keep = np.flatnonzero(ok)
    keep = rng.choice(keep, min(cfg["points"], keep.size), replace=False)
    return [(X[keep], n[keep]) for X, n in cam], [poses[t][:3, :3] for t in fr], int(ok.sum())


def job(a):
    name, conf, x, cfg = a
    rng = np.random.default_rng([cfg["seed"], sum(map(ord, name + conf)), int(100 * x)])
    cam, rots, n_ok = points(name, cfg, np.random.default_rng([cfg["seed"], sum(map(ord, name))]))
    N = len(cam[0][0])
    if N < cfg["min_points"]:
        return dict(clip=name, layout=conf, delta=x, points=N, excluded=True)
    if conf.endswith("modulated"):
        c = len(cam) // 2                                            # a single frame
        cam, rots = cam[c:c + 1], rots[c:c + 1]
    E = emissions(conf, x)
    rows = [(X, n, L) for X, n in cam for L in E]
    rots = [Q for Q in rots for _ in E]
    sg = cfg["sigma"] * np.sqrt(len(E))
    proj = lambda y: si.interaction(y).ravel()
    f = lambda t, **k: np.stack([log_signal(X, n, L, t, **k) for X, n, L in rows])
    F = np.stack([proj(f(t)) for t in T_GRID]); nF = np.sum(F**2, 1)

    def estimate(y):
        c = nF - 2 * F @ proj(y)
        i = int(np.clip(np.argmin(c), 1, len(T_GRID) - 2))
        h = T_GRID[1] - T_GRID[0]
        return T_GRID[i] + h / 2 * (c[i - 1] - c[i + 1]) / (c[i - 1] - 2 * c[i] + c[i + 1])

    S = np.stack([si.scale_sensitivity(X, n, L) for X, n, L in rows])
    crlb = sg / np.linalg.norm(si.interaction(S))
    crlb_known_gain = sg / np.linalg.norm(S - S.mean(0))
    clean = f(0.0)
    e = np.array([estimate(clean + sg * rng.normal(size=clean.shape)) for _ in range(cfg["trials"])])
    spec = estimate(f(0.0, ks=cfg["specular"][0], m=cfg["specular"][1]))
    # normals known only up to a random tilt, common to all views
    tilt = []
    for _ in range(cfg["tilt_trials"]):
        dn = rng.normal(size=(N, 3)) * np.radians(cfg["normal_error_deg"]) / np.sqrt(2)
        y = []
        for (X, n, L), Q in zip(rows, rots):
            q = n + dn @ Q
            y.append(log_signal(X, q / np.linalg.norm(q, axis=1)[:, None], L, 0.0))
        tilt.append(estimate(np.stack(y)))
    d = np.mean([np.linalg.norm(X, axis=1).mean() for X, _ in cam])
    return dict(clip=name, layout=conf, delta=x, points=N, visible_candidates=n_ok, mean_depth=float(d), delta_over_d=float(x / d), crlb=float(crlb), crlb_known_gain=float(crlb_known_gain),
                rmse=float(np.sqrt(np.mean(e**2))), bias=float(e.mean()), saturated=float(np.mean(np.abs(e) > 1.4)),
                specular_bias=float(spec), normal_error_rmse=float(np.sqrt(np.mean(np.square(tilt)))))


def albedo_job(a):
    """Single frame, eta-Lipschitz albedo: closed form (4.4) against the worst case found by search."""
    name, conf, x, eta, cfg = a
    cam, _, _ = points(name, cfg, np.random.default_rng([cfg["seed"], sum(map(ord, name))]))
    X, n = cam[len(cam) // 2]
    S = si.scale_sensitivity(X, n, emissions(conf, x)[0])
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    return dict(clip=name, layout=conf, delta=x, eta=eta, mean_depth=float(np.linalg.norm(X, axis=1).mean()), E_min=si.closed_form_radius(S, cfg["eps"], eta, D))


def run(cfg, clips, workers=4):
    J = [(c, l, x, cfg) for c in clips for l in ("single", "pair", "ring3", "ring3_modulated", "staggered_modulated") for x in cfg["deltas"]]
    K = [(c, l, x, e, cfg) for c in clips for l in ("single", "ring3") for x in cfg["deltas"] for e in cfg["etas"]]
    with ProcessPoolExecutor(workers) as ex:
        return dict(scale=list(ex.map(job, J)), single_frame=list(ex.map(albedo_job, K, chunksize=8)))
