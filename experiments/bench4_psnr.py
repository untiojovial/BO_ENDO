"""Bench 4: photometric quality against geometry and trajectory error."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from endogauge import quotient as qt, sh_nullspace as sh


def path(n, length, lateral, rng):
    """Camera centres advancing along the axis with smooth lateral wander."""
    s = np.linspace(0, 1, n); a, b = rng.uniform(0, 2 * np.pi, 2)
    return np.stack([lateral * np.sin(2 * np.pi * s + a), lateral * np.sin(3.1 * np.pi * s + b), length * s - length], 1)


def ate(P, Q):
    R, t = qt.kabsch(P.T, Q.T)
    return float(np.sqrt(np.mean(np.sum((R @ P.T + t[:, None] - Q.T) ** 2, 0))))


def aperture(cams, R, zlim, fov=1.7):
    """Median over the wall of the half-angle spanned by the viewing directions."""
    z = np.linspace(*zlim, 15); p = np.linspace(0, 2 * np.pi, 9)[:-1]
    X = np.array([[R * np.cos(q), R * np.sin(q), w] for w in z for q in p])
    out = []
    for x in X:
        d = cams - x; r = np.linalg.norm(d, axis=1); d = d / r[:, None]
        v = (np.abs(d[:, :2]).max(1) < -np.tan(fov / 2) * d[:, 2])
        if v.sum() > 1:
            out.append(np.arccos(np.clip((d[v] @ d[v].T).min(), -1, 1)) / 2)
    return float(np.degrees(np.median(out)))


def job(a):
    seed, base, lit, L, dg, dp, st, cfg = a
    rng = np.random.default_rng([seed, int(10 * base)])
    cams = path(cfg["cameras"], base, cfg["lateral"], rng)
    w = rng.uniform(.2, .8, cfg["heldout"]); i = rng.integers(0, len(cams) - 1, cfg["heldout"])
    held = cams[i] * (1 - w[:, None]) + cams[i + 1] * w[:, None]
    e = np.random.default_rng([seed, 77]).normal(size=(len(cams) + len(held), 3)) * dp / np.sqrt(3)
    ax = np.array([1, 1, 1 + st])
    used, used_held = cams * ax + e[:len(cams)], held * ax + e[len(cams):]
    tr, te = sh.tube_fit(cams, held, used, used_held, cfg["R"], 1 + dg, L, cfg["wavenumber"], lit, stretch=1 + st)
    return dict(seed=seed, baseline=base, lit=bool(lit), degree=L, depth_error=dg, pose_noise=dp, stretch=st, ate=ate(used, cams),
                aperture_deg=aperture(cams, cfg["R"], (12.0, 70.0)), train_psnr=tr, heldout_psnr=te)


def jobs(cfg):
    J = [(s, b, l, L, d, 0.0, 0.0, cfg) for s in cfg["seeds"] for b in cfg["baselines"] for l in (0, 1) for L in cfg["degrees"] for d in cfg["depth_errors"]]
    J += [(s, b, l, L, 0.0, p, 0.0, cfg) for s in cfg["seeds"] for b in cfg["baselines"] for l in (0, 1) for L in cfg["degrees"] for p in cfg["pose_noises"]]
    J += [(s, b, l, L, 0.0, 0.0, t, cfg) for s in cfg["seeds"] for b in cfg["baselines"] for l in (0, 1) for L in cfg["degrees"] for t in cfg["stretches"]]
    return J


def run(cfg, workers=4, shard=0, shards=1):
    with ProcessPoolExecutor(workers) as ex:
        return list(ex.map(job, jobs(cfg)[shard::shards]))
