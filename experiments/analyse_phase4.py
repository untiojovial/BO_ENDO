"""Evaluates the frozen hypotheses of docs/PROTOCOL_EXPERIMENTS.md -> results/phase4/summary.json."""
import json

import numpy as np

import phase4_lock
from common import ROOT, save, slope

CFG = json.loads((ROOT / "experiments/phase4_config.json").read_text())
TH, DEV = CFG["thresholds"], set(CFG["clips"]["development"])
med = lambda x: float(np.median(x))


def load(name):
    p = ROOT / "results/phase4"
    f = [p / f"{name}.json"] if (p / f"{name}.json").exists() else sorted(p.glob(f"{name}_*.json"))
    return [json.loads(q.read_text()) for q in f]


def wilson(k, n, z=1.959964):
    p = k / n; d = 1 + z * z / n
    c, h = (p + z * z / (2 * n)) / d, z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [max(c - h, 0.0), min(c + h, 1.0)]


def boot(x, seed=0, B=4000):
    x = np.asarray(x); g = np.random.default_rng(seed)
    return [float(q) for q in np.percentile(np.median(x[g.integers(0, len(x), (B, len(x)))], 1), [2.5, 97.5])]


def bench1():
    r = load("bench1")[0]; out, H = {}, {}
    rows = r["reconstruction"]; lay = ["one_known", "K2", "K3", "K4", "K4_staggered"]
    tab = {}
    for alb in (0.0, 0.1):
        for l in lay:
            q = [x for x in rows if x["layout"] == l and x["albedo_std"] == alb]
            e = np.abs([x["diameter_error"] for x in q]); t = np.array([x["true_diameter"] for x in q]); m = t * (1 + np.array([x["diameter_error"] for x in q]))
            wrong = int(np.sum((m >= 10) != (t >= 10)))
            tab[f"{l}/{alb}"] = dict(depth_error=med([x["median_abs_depth_error"] for x in q]), diameter_error=med(e), diameter_error_ci=boot(e), diameter_error_max=float(e.max()),
                                     diameter_bias=float(np.mean([x["diameter_error"] for x in q])), misclassified_at_10mm=wrong, n=len(q), misclassified_ci=wilson(wrong, len(q)))
    d = [tab[f"{l}/0.1"]["diameter_error"] for l in lay]
    H["H1.1"] = d[1] > d[2] > d[3] > d[4] and d[4] <= TH["H1.1_staggered_max"] and d[2] >= TH["H1.1_coplanar3_min"]
    b = r["certified"]; n = len(b)
    inside = sum(x["low"] <= x["true"] <= x["high"] and x["band_contains_surface"] for x in b)
    out["certified"] = dict(n=n, contained=inside, ratio_high_low=med([x["high"] / x["low"] for x in b]), upper_excess=med([x["high"] / x["true"] - 1 for x in b]), lower_deficit=med([1 - x["low"] / x["true"] for x in b]),
                            **{f"undecidable_{c}mm": float(np.mean([x["low"] < c <= x["high"] for x in b])) for c in (5, 10)},
                            **{f"undecidable_{c}mm_near": float(np.mean([x["low"] < c <= x["high"] for x in b if abs(x["true"] - c) <= 2])) for c in (5, 10)})
    H["H1.2"] = inside == n
    g = r["real_geometry"]; new = [x for x in g if x["clip"] not in DEV]
    clear = [x for x in new if x["upper_band_coverage_clear"] is not None]
    w = np.array([x["clear_fraction"] for x in clear])
    cov = float(np.sum(w * [x["upper_band_coverage_clear"] for x in clear]) / w.sum())
    out["real_geometry"] = dict(frames=len(new), clips=len({x["clip"] for x in new}), pointwise_violations=max(x["pointwise_bound_violations"] for x in new), upper_coverage=float(np.mean([x["upper_band_coverage"] for x in new])),
                                upper_coverage_min=min(x["upper_band_coverage"] for x in new), upper_coverage_clear=cov, clear_fraction=float(w.mean()), lower_coverage=float(np.mean([x["lower_band_coverage"] for x in new])),
                                maximal_bias_median=med([x["bias_median"] for x in new]), maximal_bias_p90=med([x["bias_p90"] for x in new]), below_truth=float(np.mean([x["fraction_below_truth"] for x in new])), incidence_deg=med([x["median_incidence_deg"] for x in new]))
    H["H1.3"] = out["real_geometry"]["pointwise_violations"] == 0 and cov >= TH["H1.3_coverage"] and out["real_geometry"]["lower_coverage"] >= TH["H1.3_coverage"]
    H["H1.4"] = out["real_geometry"]["upper_coverage"] < cov
    return dict(layouts=tab, **out), H


def bench2():
    r = load("bench2")[0]; H = {}
    S = [x for x in r["scale"] if not x.get("excluded")]
    clips = sorted({x["clip"] for x in S}); new = [c for c in clips if c not in DEV]; lay = ["single", "pair", "ring3", "ring3_modulated", "staggered_modulated"]
    get = lambda c, l: sorted((x for x in S if x["clip"] == c and x["layout"] == l), key=lambda x: x["delta"])
    expo = {l: {c: slope([x["delta"] for x in get(c, l)], [x["crlb"] for x in get(c, l)]) for c in clips} for l in lay}
    m = {l: med([expo[l][c] for c in new]) for l in lay}
    ok = lambda v, k: TH[k][0] <= -v <= TH[k][1]
    H["H2.1"] = ok(m["single"], "H2.1_single") and all(ok(m[l], "H2.1_balanced") for l in ("pair", "ring3")) and all(ok(m[l], "H2.1_modulated") for l in ("ring3_modulated", "staggered_modulated"))
    eff = [x["rmse"] / x["crlb"] for x in S if x["clip"] in new and x["crlb"] < TH["H2.2_crlb_max"]]
    fr = float(np.mean([(TH["H2.2_ratio"][0] <= e <= TH["H2.2_ratio"][1]) for e in eff]))
    H["H2.2"] = fr >= TH["H2.2_fraction"]
    at = lambda c, l, d: next(x for x in get(c, l) if x["delta"] == d)
    D = TH["H2.3_delta"]
    tab = {l: {k: med([at(c, l, D)[k] for c in new]) for k in ("crlb", "rmse", "crlb_known_gain", "normal_error_rmse")} | dict(specular_bias=med([abs(at(c, l, D)["specular_bias"]) for c in new])) for l in lay}
    H["H2.3"] = all(at(c, "ring3_modulated", D)["crlb"] < at(c, "ring3", D)["crlb"] for c in new)
    f4 = float(np.mean([abs(at(c, "staggered_modulated", D)["specular_bias"]) < abs(at(c, "single", D)["specular_bias"]) for c in new]))
    H["H2.4"] = f4 >= TH["H2.4_fraction"]
    F = r["single_frame"]
    one = {l: {str(e): {str(d): med([x["E_min"] for x in F if x["layout"] == l and x["eta"] == e and x["delta"] == d and x["clip"] in new]) for d in CFG["bench2"]["deltas"]} for e in CFG["bench2"]["etas"]} for l in ("single", "ring3")}
    return dict(clips=len(new), excluded=sorted({x["clip"] for x in r["scale"] if x.get("excluded")}), exponents=m, exponents_range={l: [min(expo[l][c] for c in new), max(expo[l][c] for c in new)] for l in lay},
                efficiency_fraction=fr, efficiency_n=len(eff), efficiency_median=med(eff), at_3mm=tab, specular_fraction=f4, single_frame_radius=one, mean_depth=med([at(c, "single", D)["mean_depth"] for c in new]),
                crlb_curve={l: {str(d): med([at(c, l, d)["crlb"] for c in new]) for d in CFG["bench2"]["deltas"]} for l in lay}), H


def bench3():
    r = load("bench3")[0]; H = {}
    T = r["tube"]
    ratio = lambda f, k: np.array([x[k] / x["radius"] for x in T if x["family"] == f])
    tube = {f: dict(n=len(ratio(f, "radius")), minimum_energy_max=float(ratio(f, "minimum_energy_error").max()), rigid_max=float(ratio(f, "rigid_error").max()), minimum_energy_median=med(ratio(f, "minimum_energy_error")), rigid_median=med(ratio(f, "rigid_error"))) for f in ("worst", "gaussian", "band")}
    H["H3.1"] = max(t["minimum_energy_max"] for t in tube.values()) <= 1 + 1e-6 and ratio("worst", "minimum_energy_error").min() >= 0.999
    O = {x["clip"]: x for x in r["odometry"]}
    lv = {}
    for x in O.values():
        lv.setdefault(x["level"], []).append(x)
    agg = {l: dict(n=len(v), rigid_ate=med([x["chains"]["rigid"]["ate"] for x in v]), trimmed_ate=med([x["chains"]["trimmed"]["ate"] for x in v]), rigid_drift=med([x["chains"]["rigid"]["final_drift"] for x in v]), hidden_rms=med([x["hidden_translation_rms"] for x in v]),
                   hidden_max=max(x["hidden_translation_max"] for x in v), hidden_rotation_max=max(x["hidden_rotation_max_deg"] for x in v), nonrigid_max=max(x["nonrigid_rms_max"] for x in v), path=med([x["path_length"] for x in v])) for l, v in lv.items()}
    H["H3.2"] = max(x["chains"][k]["ate"] for x in lv["rigid"] for k in ("rigid", "trimmed")) < TH["H3.2_control_mm"]
    order = []
    for w in ("w0000", "w0001"):
        a = [next(x["chains"]["rigid"]["ate"] for x in lv[l] if w in x["clip"]) for l in ("rigid", "low", "med", "high")]
        order.append(a == sorted(a))
    H["H3.3"] = all(order)
    cen = [x["hidden_translation_rms"] for x in O.values() if x["clip"] in CFG["clips"]["centreline"]]
    H["H3.4"] = med(cen) > max(x["hidden_translation_rms"] for x in lv["high"])
    C, B, a0 = r["certificates"], CFG["bench3"]["budgets"], TH["H3.5_alarm_mm"]
    clean = [x for x in C if x["error"] == "none"]
    fa = {}
    for l in sorted({x["level"] for x in clean}):
        q = [x for x in clean if x["level"] == l]
        fa[l] = dict(n=len(q), true_budget=med([x["true_budget"] for x in q]), true_budget_max=max(x["true_budget"] for x in q), alarm=[float(np.mean([x["distance"][i] >= 2 * a0 for x in q])) for i in range(len(B))])
    cover = [(x["distance"][i], x["actual_error"]) for x in C for i, b in enumerate(B) if b >= x["true_budget"]]
    viol = sum(d > e + 4 * CFG["bench3"]["noise"] for d, e in cover)
    fac = [x["distance"][i] >= 2 * a0 for x in clean for i, b in enumerate(B) if b >= x["true_budget"]]
    moving = [x for x in clean if x["level"] not in ("rigid",)]
    H["H3.5"] = viol == 0 and sum(fac) == 0 and fa["high"]["alarm"][0] >= TH["H3.5_rigid_false_alarm_min"]
    i6 = B.index(TH["H3.6_budget"]); pw = {}
    for e, m in CFG["bench3"]["errors"]:
        q = [x for x in C if x["error"] == e and x["magnitude"] == m and x["level"] == "rigid"]
        pw[f"{e}/{m}"] = dict(n=len(q), actual=med([x["actual_error"] for x in q]), detect=[float(np.mean([x["distance"][i] >= 2 * a0 for x in q])) for i in range(len(B))], detect_analytic=[float(np.mean([x["analytic_lower"][i] >= 2 * a0 for x in q])) for i in range(len(B))])
    H["H3.6"] = pw["outliers/0.1"]["detect"][i6] >= TH["H3.6_detect_min"] and pw["scale/0.1"]["detect"][i6] <= TH["H3.6_blind_max"]
    return dict(tube=tube, tube_curve=r["tube_curve"], odometry=agg, centreline_hidden_rms_median=med(cen), false_alarm=fa, budget_grid=B, certified_statements=len(cover), certified_violations=int(viol),
                false_alarms_within_budget=[int(sum(fac)), len(fac)], rigid_false_alarm_moving=[int(sum(x["distance"][0] >= 2 * a0 for x in moving)), len(moving)], power=pw), H


def bench4():
    R = [x for f in load("bench4") for x in f["runs"]]; H = {}
    key = lambda x: (x["seed"], x["baseline"], x["lit"], x["degree"])
    ref = {key(x): x for x in R if x["depth_error"] == 0 and x["pose_noise"] == 0 and x["stretch"] == 0}
    loss = lambda x, k: ref[key(x)][k] - x[k]
    cells = {}
    for b in CFG["bench4"]["baselines"]:
        for l in (False, True):
            for L in CFG["bench4"]["degrees"]:
                q = [x for x in R if x["baseline"] == b and x["lit"] == l and x["degree"] == L]
                f = lambda sel, k: med([loss(x, k) for x in q if sel(x)])
                c = dict(reference_train=med([x["train_psnr"] for x in q if x is ref[key(x)]]), reference_heldout=med([x["heldout_psnr"] for x in q if x is ref[key(x)]]))
                for d in CFG["bench4"]["depth_errors"][1:]:
                    c[f"depth{d}"] = [f(lambda x: x["depth_error"] == d, k) for k in ("train_psnr", "heldout_psnr")]
                for p in CFG["bench4"]["pose_noises"]:
                    c[f"pose{p}"] = [f(lambda x: x["pose_noise"] == p, k) for k in ("train_psnr", "heldout_psnr")]
                for s in CFG["bench4"]["stretches"]:
                    c[f"stretch{s}"] = [f(lambda x: x["stretch"] == s, k) for k in ("train_psnr", "heldout_psnr")] + [med([x["ate"] for x in q if x["stretch"] == s])]
                cells[f"B{b:g}/{'lit' if l else 'ambient'}/L{L}"] = c
    q = [loss(x, "train_psnr") for x in R if x["baseline"] == 4.0 and x["lit"] and x["degree"] == 3 and x["depth_error"] == 0.2]
    H["H4.1"] = max(q) <= TH["H4.1_loss_db"]
    inv = {k: [x[k] > ref[key(x)[:3] + (0,)][k] for x in R if x["degree"] == 3 and x["depth_error"] == 0.2] for k in ("train_psnr", "heldout_psnr")}
    H["H4.2"] = float(np.mean(inv["train_psnr"])) >= TH["H4.2_fraction"]
    p = [loss(x, "train_psnr") for x in R if x["pose_noise"] == 1.5]
    H["H4.3"] = min(p) >= TH["H4.3_loss_db"]
    return dict(cells=cells, runs=len(R), worst_loss_H41=max(q), inversion_fraction={k: float(np.mean(v)) for k, v in inv.items()}, inversion_n=len(inv["train_psnr"]), pose_loss_min=min(p),
                aperture_deg={str(b): med([x["aperture_deg"] for x in R if x["baseline"] == b]) for b in CFG["bench4"]["baselines"]}), H


if __name__ == "__main__":
    phase4_lock.verify()
    out, H = {}, {}
    for n, f in (("bench1", bench1), ("bench2", bench2), ("bench3", bench3), ("bench4", bench4)):
        if load(n):
            out[n], h = f(); H |= {k: bool(v) for k, v in h.items()}
    save(dict(hypotheses=H, **out), "phase4", "summary.json")
    for k, v in H.items():
        print(k, "supported" if v else "NOT SUPPORTED")
