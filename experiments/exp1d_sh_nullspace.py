"""Exp. 1D: geometry displacement hidden by spherical-harmonic colour of degree L."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from common import save, slope
from endogauge import sh_nullspace as sh


def cams(n, r, seed):
    g = np.random.default_rng(seed)
    a, q = g.uniform(0, 2 * np.pi, n), r * np.sqrt(g.uniform(0, 1, n))
    return [np.array([x * np.cos(b), x * np.sin(b), 0.0]) for x, b in zip(q, a)]


def job(a):
    d, L, mode = a
    return a, sh.best_psnr(d, L, cams(12, 0.28, 1), cams(4, 0.2, 2), 22.0, npix=28, ng=40, extent=0.66, mode=mode)


if __name__ == "__main__":
    ds = [0.0, 0.05, 0.1, 0.2, 0.3]
    jobs = [(d, L, m) for L in (3, 2, 1, 0) for d in ds for m in ("normalised", "composite")]
    with ProcessPoolExecutor(4) as ex:
        r = dict(ex.map(job, jobs))
    out = dict(relative_depth_error=ds, camera_radius=0.28, wavenumber=22.0,
               **{m: dict(train_psnr={L: [r[d, L, m][0] for d in ds] for L in range(4)}, test_psnr={L: [r[d, L, m][1] for d in ds] for L in range(4)}) for m in ("normalised", "composite")})
    al = np.array([0.05, 0.1, 0.2, 0.3])
    dk = np.array([0.01, 0.02, 0.04, 0.08])
    out["residual_exponent_in_aperture"] = {L: slope(al[1:] if L > 2 else al, [sh.angular_residual(1.0, a, L) for a in (al[1:] if L > 2 else al)]) for L in range(4)}
    out["residual_exponent_in_displacement_small"] = {L: slope(dk, [sh.angular_residual(x, 0.3, L) for x in dk]) for L in range(3)}
    ks = [0.5, 1, 2, 4, 8, 16]
    out["residual_curve"] = dict(aperture=0.3, k_delta=ks, rms={L: [sh.angular_residual(x, 0.3, L) for x in ks] for L in range(4)})
    save(out, "phase1", "exp1d.json")
