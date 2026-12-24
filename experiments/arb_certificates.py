"""Rigorous numerical certificates (ball arithmetic).  Writes results/arb_certificates.json."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import flint
from flint import arb, ctx

from common import ROOT
from endogauge import arb_certs as ac

ctx.prec = 160
b = ac.ball


def band(job):
    ctx.prec = 160
    m, t = job
    M, T = ac.rad(m), ac.rad(t)
    k = 2 * T.sin() ** 2
    up = (ac.ghost_at(T, M, M.sin() ** -3 / 2, True) * k).sqrt()
    lo = (ac.ghost_at(T, M, arb(0), False) * k).sqrt()
    cl, cu = ac.band_closed_form(T, M)
    return dict(theta_max=m, theta=t, low=ac.bounds(lo, 7), up=ac.bounds(up, 7),
                closed_low=ac.bounds(cl.sqrt(), 7), closed_up=ac.bounds(cu.sqrt(), 7),
                closed_form_verified=bool(cl.sqrt() < lo) and bool(up < cu.sqrt()))


def clinical(R=20):
    inc = {f"{p}->{q}": ac.bounds((b(f"{p}/{q}") ** 2).acos() * 180 / arb.pi(), 8) for p, q in ((4, 5), (9, 10), (4, 10), (4, 11))}
    rows = []
    for m in (50, 60, 70, 80):
        M = ac.rad(m)
        ratio = lambda T: (lambda l, u: (u / l).sqrt())(*ac.band_closed_form(T, M))
        lo, hi = 1, m * 1000 - 1                       # millidegrees; ratio is increasing in theta
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if ratio(ac.rad(f"{mid}/1000")) < b("5/2"):
                lo = mid
            else:
                hi = mid
        T = ac.rad(f"{lo}/1000")
        far = ac.band_closed_form(T, M)[1].sqrt() * R / T.sin()     # farthest admissible wall at theta*
        size = 2 * (2 / far).atan() * 180 / arb.pi()
        gap = m - b(f"{lo}/1000")
        rows.append(dict(theta_max=m, theta_star_deg=f"{lo}/1000", ratio_below_2p5_up_to_theta_star=bool(ratio(T) < b("5/2")),
                         gap_deg=ac.bounds(gap, 6), smallest_angular_diameter_4mm_deg=ac.bounds(size, 6), polyp_cannot_fit=bool(size > gap)))
    rim = {str(m): ac.bounds(1 / ac.rad(m).sin().sqrt() - 1, 8) for m in (45, 60, 70)}
    return dict(incidence_deg=inc, confusion_2p5=rows, rim_bias=rim)


def scene(kind):
    R, nz, nphi = 20, 8, 16
    P = [([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0, 0, c]) for c in (0, 4, 8, 12)] if kind == "axial" else \
        [(ac.rotation(("0", "1", "0"), a), c) for a, c in (("0", [0, 0, 0]), ("0.25", [5, 2, 3]), ("-0.2", [-4, 5, 6]), ("0.15", [3, -6, 9]))]
    pts = []
    for i in range(nz):
        z = 22 + b(f"{38 * i}/{nz - 1}")
        for j in range(nphi):
            f = 2 * arb.pi() * j / nphi
            pts.append(([R * f.cos(), R * f.sin(), z], [-f.cos(), -f.sin(), arb(0)]))
    out = []
    for Rm, c in P:
        g = lambda v: [sum((b(Rm[k][i]) if isinstance(Rm, list) else Rm[k, i]) * v[k] for k in range(3)) for i in range(3)]
        out.append([(g([X[k] - c[k] for k in range(3)]), g(n)) for X, n in pts])
    return out


def leds(name, d):
    K = dict(single=1, pair=2, ring3=3, ring4=4)[name]
    return [[d * (2 * arb.pi() * j / K).cos(), d * (2 * arb.pi() * j / K).sin(), arb(0)] for j in range(K)]


def scale(job):
    ctx.prec = 160
    kind, name = job
    fr = scene(kind)
    std = {}
    for d in ("1", "3/2", "3"):
        L = leds(name, b(d) if "/" in d else arb(int(d)))
        S = [[ac.sensitivity(X, n, L, [arb(1) / len(L)] * len(L)) for X, n in f] for f in fr]
        std[d] = b("1/50") / ac.interaction_energy(S).sqrt()
    # local exponent of the error between 1 and 3/2 mm
    ex = (std["1"] / std["3/2"]).log() / b("3/2").log()
    lo, hi = (("0.9", "1.2") if name == "single" else ("1.95", "2.05"))
    return f"{kind}/{name}", dict(std_log_scale={k: ac.bounds(v, 8) for k, v in std.items()}, error_exponent=ac.bounds(ex, 8),
                                  exponent_inside=[lo, hi], verified=bool(b(lo) < ex) and bool(ex < b(hi)))


def pixels():
    out = []
    for t in (30, 45, 60):
        T = ac.rad(t); d = 20 / T.sin()
        u = [T.sin(), arb(0), T.cos()]; et = [T.cos(), arb(0), -T.sin()]
        nu = [(-u[i] - et[i] / T.tan()) / d for i in range(3)]
        def ring(K, h=arb(0)):
            return [[3 * (2 * arb.pi() * j / K).cos(), 3 * (2 * arb.pi() * j / K).sin(), 3 * h * (-1) ** j] for j in range(K)]
        s = {n: b("1/100") / ac.pixel_depth_information(u, d, nu, L).sqrt() for n, L in (("coplanar_K6", ring(6)), ("staggered_K4_h0.5", ring(4, b("1/2"))))}
        out.append(dict(theta=t, std_log_depth_sigma_1pct={k: ac.bounds(v, 8) for k, v in s.items()}, gain=ac.bounds(s["coplanar_K6"] / s["staggered_K4_h0.5"], 8)))
    return out


def harmonics():
    out = []
    for z in ("2", "6", "12"):
        for L in (0, 1, 2, 3):
            q = ac.bessel_tail(arb(int(z)), b("3/5"), L)
            out.append(dict(k_delta=z, aperture_rad="0.6", L=L, mean_square_residual_lower_bound=ac.bounds(q, 8)))
    return out


def main():
    jobs = [(m, t) for m, ts in ((60, (15, 30, 50)), (70, (30, 50)), (80, (50,))) for t in ts]
    kinds = [(k, n) for k in ("axial", "lateral") for n in ("single", "pair", "ring3", "ring4")]
    with ProcessPoolExecutor(4) as ex:
        B = ex.map(band, jobs); S = ex.map(scale, kinds)
        out = dict(meta=dict(library="Arb via python-flint", version=flint.__version__, precision_bits=160,
                             meaning="every pair [lo, hi] is an outward-rounded enclosure of the exact value"),
                   band_ratio=list(B), clinical=clinical(), scale=dict(S), pixel_depth=pixels(), harmonics=harmonics())
    flags = [r["closed_form_verified"] for r in out["band_ratio"]] + [r["verified"] for r in out["scale"].values()] + \
            [r["polyp_cannot_fit"] and r["ratio_below_2p5_up_to_theta_star"] for r in out["clinical"]["confusion_2p5"]]
    out["all_verified"] = all(flags); out["n_checks"] = len(flags)
    (ROOT / "results/arb_certificates.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print("checks", len(flags), "all verified:", all(flags))
    return 0 if all(flags) else 1


if __name__ == "__main__":
    sys.exit(main())
