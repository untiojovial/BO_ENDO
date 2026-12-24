"""Bench 1: ghost colons, polyp diameter and LED layouts."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import defcol
from common import deg
from endogauge import hj, ratio_gauge as rg
from endogauge.reconstruct import Grid, reconstruct


def layouts(delta, h):
    return dict(one_known=np.zeros((1, 3)), K2=rg.regular_ring(2) * delta, K3=rg.regular_ring(3) * delta,
                K4=rg.regular_ring(4) * delta, K4_staggered=rg.staggered_square(h) * delta)


def polyp_scene(rng, cfg):
    R, D = rng.uniform(*cfg["R"]), rng.uniform(*cfg["diameter"])
    c = np.array([rng.uniform(.9, 1.1), rng.uniform(-.1, .1), 1.]); c /= np.linalg.norm(c)
    dc = R / np.hypot(c[0], c[1]); w = D / (3 * dc); kap = rng.uniform(.2, .3) * D / dc
    depth = lambda V: R / np.hypot(V[:, 0], V[:, 1]) * (1 - kap * np.exp(-(1 - V @ c) / w**2))
    e = np.cross(c, [0, 0, 1.]); e /= np.linalg.norm(e)
    edge = np.array([np.cos(1.5 * w) * c + s * np.sin(1.5 * w) * e for s in (1, -1)])
    return depth, edge


def chord(d, edge):
    return float(np.linalg.norm(d[0] * edge[0] - d[1] * edge[1]))


def recon_job(a):
    seed, cfg = a
    rng = np.random.default_rng(seed)
    g = Grid(cfg["grid"])
    depth, edge = polyp_scene(rng, cfg)
    d, Dt = depth(g.U), chord(depth(edge), edge)
    k, ph = rng.normal(size=(6, 2)) * 5, rng.uniform(0, 2 * np.pi, 6)
    tex = np.sqrt(2 / 6) * sum(np.cos(g.X * a_ + g.Y * b_ + q) for (a_, b_), q in zip(k, ph))
    rows = []
    for alb in cfg["albedo_std"]:
        for nm, L in layouts(cfg["delta"], cfg["h"]).items():
            sg = cfg["sigma"] * np.sqrt(len(L))                       # fixed total exposure
            rel, com, *_ = g.images(g.from_depth(d), L)
            y = rel + com + alb * tex + sg * rng.normal(size=rel.shape)
            one = nm == "one_known"
            p, info = reconstruct(g, y, L, max(sg, cfg["model_sigma_one"]) if one else sg, one, cfg["tau"])
            q = g.depth(p) / d - 1
            rows.append(dict(seed=seed, albedo_std=alb, layout=nm, median_abs_depth_error=float(np.median(np.abs(q))),
                             mean_depth_bias=float(np.mean(q)), true_diameter=Dt, diameter_error=chord(g.at(p, edge), edge) / Dt - 1, **info))
    return rows


def analytic_polyp(theta, phi, R, t0, w, kap):
    """v, v_theta, v_phi of a tube with one polyp centred at (t0, 0)."""
    c = np.sin(theta) * np.sin(t0) * np.cos(phi) + np.cos(theta) * np.cos(t0)
    ct = np.cos(theta) * np.sin(t0) * np.cos(phi) - np.sin(theta) * np.cos(t0)
    cp = -np.sin(theta) * np.sin(t0) * np.sin(phi)
    B = kap * np.exp(-(1 - c) / w**2); f = (1 - B) ** 2
    a = R**2 / (2 * np.sin(theta) ** 2); at = -R**2 * np.cos(theta) / np.sin(theta) ** 3
    return a * f, at * f - 2 * a * (1 - B) * B * ct / w**2, -2 * a * (1 - B) * B * cp / w**2


def band_job(a):
    """Certified diameter interval from one image with known radiometry."""
    seed, cfg = a
    rng = np.random.default_rng(seed)
    th, ph = np.linspace(deg(18), deg(cfg["fov"]), 160), 2 * np.pi * np.arange(180) / 180
    T, P = np.meshgrid(th, ph, indexing="ij")
    R, D, t0 = rng.uniform(*cfg["R"]), rng.uniform(*cfg["band_diameter"]), deg(rng.uniform(30, 45))
    dc = R / np.sin(t0); w = D / (3 * dc); kap = rng.uniform(.2, .3) * D / dc
    v, vt, vp = analytic_polyp(T, P, R, t0, w, kap)
    Q = np.sqrt(vt**2 + vp**2 / np.sin(T) ** 2 + 4 * v**2)
    lo, up = hj.certified_band(Q, th)
    d = np.sqrt(2 * v)
    dphi = 1.5 * w / np.sin(t0)
    ex = lambda s: np.array([np.sin(t0) * np.cos(s * dphi), np.sin(t0) * np.sin(s * dphi), np.cos(t0)])
    edge = np.array([ex(1), ex(-1)])
    i, j = np.searchsorted(th, t0), int(np.ceil(dphi / (ph[1] - ph[0])))
    l_, u_ = lo[i - 1:i + 1].min(), up[i - 1:i + 1][:, [j - 1, j, -j, -j + 1]].max()
    s = np.linspace(l_, u_, 60)
    A, B = np.meshgrid(s, s)
    ch = np.sqrt(A**2 + B**2 - 2 * A * B * (edge[0] @ edge[1]))
    tr = chord(np.sqrt(2 * analytic_polyp(np.array([t0, t0]), np.array([dphi, -dphi]), R, t0, w, kap)[0]), edge)
    vm = np.sqrt(2 * hj.maximal_solution(Q, th, ph))
    ij = [(i, j % 180), (i, -j % 180)]
    return dict(seed=seed, theta0=float(np.degrees(t0)), true=tr, low=float(ch.min()), high=float(ch.max()),
                band_contains_surface=bool(np.all(d <= up * (1 + 2e-3)) and np.all(d >= lo[:, None] * (1 - 2e-3))),
                maximal_minus_true_min=float(np.min(vm / d - 1)), maximal_over_true_at_edges=float(np.mean([vm[q] for q in ij]) / np.mean([d[q] for q in ij])))


def real_job(a):
    """Maximal ghost and certified band on scanned colon geometry."""
    name, frames, cfg = a
    poses, _, F, W = defcol.load(name, check=False)
    th, ph = np.linspace(deg(15), deg(cfg["fov"]), 110), 2 * np.pi * np.arange(96) / 96
    u = defcol.polar_dirs(th, ph)
    rows = []
    for t in frames:
        T = poses[t]
        d, n = defcol.Caster(W[t], F).cast(T[:3, 3], u.reshape(-1, 3) @ T[:3, :3].T)
        c = -np.sum(n * (u.reshape(-1, 3) @ T[:3, :3].T), 1)
        ok = np.isfinite(d) & (c > .02)
        q = np.where(ok, d**2 / np.maximum(c, .02), np.nan)
        Q = np.where(ok, q, 2 * np.nanmax(q)).reshape(u.shape[:2])
        d, ok = d.reshape(Q.shape), ok.reshape(Q.shape)
        lo, up = hj.certified_band(Q, th)
        vm = np.sqrt(2 * hj.maximal_solution(Q, th, ph, tol=1e-8))
        b = (vm / d - 1)[ok]
        # points whose meridian segment to the rim has no occlusion (no hole, no outward depth jump)
        jump = np.zeros_like(ok); jump[:-1] = ~(np.log(d[:-1] / d[1:]) < cfg["jump"])
        clear = ok & (np.cumsum((jump | ~ok)[::-1], 0)[::-1] == 0)
        rows.append(dict(clip=name, frame=int(t), valid=float(ok.mean()), bias_median=float(np.median(b)), bias_p90=float(np.percentile(b, 90)),
                         bias_mean=float(b.mean()), fraction_below_truth=float(np.mean(b < -.02)),
                         pointwise_bound_violations=float(np.mean(d[ok] ** 2 > Q[ok] * (1 + 1e-9))),
                         upper_band_coverage=float(np.mean((d <= up * 1.02)[ok])), clear_fraction=float(clear.mean()),
                         upper_band_coverage_clear=float(np.mean((d <= up * 1.02)[clear])) if clear.any() else None, lower_band_coverage=float(np.mean((d >= lo[:, None] * .98)[ok])),
                         ratio_bound_median=float(np.median((np.sqrt(Q) / d)[ok])), median_incidence_deg=float(np.degrees(np.arccos(np.median(c.reshape(Q.shape)[ok]))))))
    return rows


def run(cfg, clips, workers=4):
    with ProcessPoolExecutor(workers) as ex:
        A = [r for q in ex.map(recon_job, [(s, cfg) for s in cfg["seeds"]]) for r in q]
        B = list(ex.map(band_job, [(s, cfg) for s in cfg["band_seeds"]]))
        C = [r for q in ex.map(real_job, [(c, f, cfg) for c in clips for f in np.array_split(cfg["frames"], 2)]) for r in q]
    return dict(reconstruction=A, certified=B, real_geometry=C)
