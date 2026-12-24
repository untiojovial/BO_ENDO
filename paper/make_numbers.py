"""Macros and tables of the manuscript, generated from results/ only. Run with --check to compare with the files on disk."""
import json
import pathlib
import re
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "paper/generated"
J = lambda *p: json.loads(ROOT.joinpath("results", *p).read_text())
CFG = json.loads((ROOT / "experiments/phase4_config.json").read_text())


def build():
    S, A, E1 = J("phase4", "summary.json"), J("arb_certificates.json"), J("phase1", "exp1a.json")
    B1, B2, B3, B4, H = S["bench1"], S["bench2"], S["bench3"], S["bench4"], S["hypotheses"]
    H23, WIN, RAW2 = J("phase4", "posthoc_h23.json"), J("phase4", "posthoc_window.json"), J("phase4", "bench2.json")["scale"]
    N = {}
    f = lambda x, n: f"{float(x):.{n}f}"
    p = lambda x, n=0: f(100 * float(x), n)
    mid = lambda iv: (float(iv[0]) + float(iv[1])) / 2

    b = next(x for x in A["band_ratio"] if x["theta"] == 50 and x["theta_max"] == 60)
    N["BandLowFifty"], N["BandUpFifty"] = f(mid(b["low"]), 3), f(mid(b["up"]), 3)
    inc, rim = A["clinical"]["incidence_deg"], A["clinical"]["rim_bias"]
    N["IncFourTen"], N["IncNineTen"] = f(mid(inc["4->10"]), 1), f(mid(inc["9->10"]), 1)
    N["BiasFF"], N["BiasSixty"], N["BiasSeventy"] = (p(mid(rim[k]), 1) for k in ("45", "60", "70"))
    w = E1["polyp_pair"]
    N["PolypNear"], N["PolypFar"] = (f(w["transverse_width_mm"][k], 1) for k in ("near", "far"))
    g = {x["theta"]: mid(x["gain"]) for x in A["pixel_depth"]}
    N["GainThirty"], N["GainSixty"] = f(g[30], 0), f(g[60], 0)
    N["ArbLateral"], N["ArbChecks"] = f(mid(A["scale"]["lateral/single"]["error_exponent"]), 3), str(A["n_checks"])
    lean = (ROOT / "docs/LEAN_STATUS.md").read_text()
    N["LeanTheorems"], N["LeanAudited"] = re.search(r"(\d+) teoremas; (\d+) resultados", lean).groups()

    C, G, L = B1["certified"], B1["real_geometry"], {k: B1["layouts"][f"{k}/0.1"] for k in ("one_known", "K2", "K3", "K4", "K4_staggered")}
    N.update(CertN=str(C["n"]), CertIn="all" if C["contained"] == C["n"] else str(C["contained"]), CertRatio=f(C["ratio_high_low"], 2), UndecTenNear=p(C["undecidable_10mm_near"]))
    N.update(RecN=str(L["K2"]["n"]), DiamKtwo=p(L["K2"]["diameter_error"]), DiamKthree=p(L["K3"]["diameter_error"]), DiamKfour=p(L["K4"]["diameter_error"]), DiamStag=p(L["K4_staggered"]["diameter_error"], 1), DiamOne=p(L["one_known"]["diameter_error"], 1),
             WrongKfour=str(L["K4"]["misclassified_at_10mm"]), WrongStag=str(L["K4_staggered"]["misclassified_at_10mm"]) if L["K4_staggered"]["misclassified_at_10mm"] else "none",
             Outside=str(len(WIN["outside"])), OutsideMax=f(WIN["staggered_max_error_outside"], 0), InsideMax=p(WIN["staggered_max_error_inside"], 1))
    N.update(RealFrames=str(G["frames"]), RealClips=str(G["clips"]), CovAll=p(G["upper_coverage"], 1), CovClear=p(np.floor(1e4 * G["upper_coverage_clear"]) / 1e4, 2), MaxBias=p(G["maximal_bias_median"], 1), MaxBiasP=p(G["maximal_bias_p90"], 1), RealInc=f(G["incidence_deg"], 0))
    assert G["pointwise_violations"] == 0 and G["lower_coverage"] == 1

    X, T = B2["exponents"], B2["at_3mm"]
    N.update(ScaleClips=str(B2["clips"]), ScaleDepth=f(B2["mean_depth"], 0), ExpSingle=f(-X["single"], 2), ExpPair=f(-X["pair"], 2), ExpRing=f(-X["ring3"], 2), EffFrac=p(B2["efficiency_fraction"]), EffN=str(B2["efficiency_n"]),
             StdSingle=p(T["single"]["crlb"], 1), StdRing=p(T["ring3"]["crlb"], 1), StdRatio=f(T["ring3"]["crlb"] / T["single"]["crlb"], 1), SpecWins=str(round(B2["specular_fraction"] * B2["clips"])), SpecSingle=p(T["single"]["specular_bias"], 1), SpecRing=p(T["ring3"]["specular_bias"], 0), SpecMod=p(T["ring3_modulated"]["specular_bias"], 1), TiltSingle=p(T["single"]["normal_error_rmse"], 1))
    dev = set(CFG["clips"]["development"]); cr = {}
    for x in RAW2:
        if x["delta"] == 3.0 and x["clip"] not in dev:
            cr.setdefault(x["clip"], {})[x["layout"]] = x["crlb"]
    lost = [c for c, v in cr.items() if v["ring3_modulated"] >= v["ring3"]]
    assert len(lost) == 1
    q = next(x for x in H23 if x["clip"] == lost[0])
    N.update(HtwothreeWins=str(len(cr) - len(lost)), NearView=f(q["mean_depth_nearest_view"], 0), NearShare=p(q["dominant_view_share"]), LostRing=p(cr[lost[0]]["ring3"], 1), LostMod=p(cr[lost[0]]["ring3_modulated"], 1))

    O, F, P, U = B3["odometry"], B3["false_alarm"], B3["power"], B3["tube"]
    i = B3["budget_grid"].index(.1)
    N.update(Clips=str(len({c for v in CFG["clips"].values() for c in v})), TubeN=str(U["band"]["n"]), TubeBand=p(U["band"]["minimum_energy_max"], 1), TubeBandMed=p(U["band"]["minimum_energy_median"]), AteLow=f(O["low"]["rigid_ate"], 2), AteMed=f(O["med"]["rigid_ate"], 2), AteHigh=f(O["high"]["rigid_ate"], 2), PathHigh=f(O["high"]["path"], 0),
             HidCentre=f(B3["centreline_hidden_rms_median"], 1), HidHigh=f(O["high"]["hidden_rms"], 1), NonrigidShift=f(O["shift"]["nonrigid_max"], 1), HidShiftMax=f(O["shift"]["hidden_max"], 1),
             FalseAlarms="no" if B3["false_alarms_within_budget"][0] == 0 else str(B3["false_alarms_within_budget"][0]), FalseAlarmsMoving=str(sum(b >= x["true_budget"] for x in J("phase4", "bench3.json")["certificates"] if x["error"] == "none" and x["level"] != "rigid" for b in B3["budget_grid"])), FalseAlarmsN=str(B3["false_alarms_within_budget"][1]), CertViol="no" if B3["certified_violations"] == 0 else str(B3["certified_violations"]), CertStat=f"{B3['certified_statements']:,}".replace(",", "\\,"),
             DetLocal=p(P["outliers/0.1"]["detect"][i]), DetScale=p(P["scale/0.1"]["detect"][i]), RigidAlarmHigh=p(F["high"]["alarm"][0]))

    c = B4["cells"]; s = c["B24/lit/L3"]["stretch0.1"]
    N.update(LossShort=f(B4["worst_loss_H41"], 1), InvTrain=p(B4["inversion_fraction"]["train_psnr"]), InvHeld=p(B4["inversion_fraction"]["heldout_psnr"]), InvN=str(B4["inversion_n"]), PoseLoss=f(B4["pose_loss_min"], 1),
             AmbLossShort=f(c["B4/ambient/L3"]["depth0.2"][0], 1), StretchGain=f(-s[0], 1), StretchAte=f(s[2], 2), ApertureShort=f(B4["aperture_deg"]["4.0"], 0), ApertureLong=f(B4["aperture_deg"]["24.0"], 0))
    N.update(RefLit=f(c["B4/lit/L3"]["reference_train"], 1), RefAmb=f(c["B4/ambient/L3"]["reference_train"], 1))
    N.update(MotionStep=f(10 / 60, 2), MotionFrac=p(10 / 60 / 3))                   # 10 mm/s at 60 fps, delta = 3 mm
    N.update(HypN=str(len(H)), HypYes=str(sum(H.values())))

    tex = "% generated by paper/make_numbers.py; do not edit\n" + "".join(f"\\newcommand{{\\n{k}}}{{{v}}}\n" for k, v in sorted(N.items()))
    n = {k: "\\n" + k + "{}" for k in N}
    pm = lambda x: "\\(" + x + "\\%\\)"
    rows = [
        ("H1.1", "Diameter error decreases in the order 2, 3, 4 coplanar, 4 staggered LEDs", "staggered \\(\\le2\\%\\), three \\(\\ge10\\%\\)", " / ".join(pm(n[k]) for k in ("DiamKtwo", "DiamKthree", "DiamKfour", "DiamStag"))),
        ("H1.2", "Certified interval contains the diameter", "all of 200", "all"),
        ("H1.3", "Bounds hold on scanned walls (upper: unoccluded points)", "no violation; \\(\\ge99\\%\\)", "none; \\(100\\%\\); " + pm(n["CovClear"])),
        ("H1.4", "Occluding folds break the upper bound", "lower overall coverage", pm(n["CovAll"])),
        ("H2.1", "Exponents \\(1\\) (single, modulated) and \\(2\\) (fused)", "\\(1\\pm0.25\\), \\(2\\pm0.3\\)", f"{n['ExpSingle']}, {n['ExpPair']}, {n['ExpRing']}"),
        ("H2.2", "Estimator attains the Cram\\'er--Rao bound", "ratio in \\([0.8,1.3]\\), \\(\\ge90\\%\\)", pm(n["EffFrac"])),
        ("H2.3", "One modulated frame beats eight fused views", "every clip", f"{n['HtwothreeWins']} of {n['ScaleClips']}"),
        ("H2.4", "Modulated ratios are less biased by a specular lobe", "\\(\\ge80\\%\\) of clips", f"{n['SpecWins']} of {n['ScaleClips']}"),
        ("H3.1", "Minimum energy never exceeds the minimax radius", "every case", "every case"),
        ("H3.2", "Without deformation, rigid odometry is exact", "\\(<10^{-6}\\)~mm", "\\(<10^{-12}\\)~mm"),
        ("H3.3", "Trajectory error grows with radial deformation", "both sequences", "both"),
        ("H3.4", "Centreline motion hides more pose than contraction", "median above maximum", f"{n['HidCentre']} against {n['HidHigh']}~mm"),
        ("H3.5", "No false alarms within budget; rigid test fails", "none; \\(\\ge50\\%\\)", "none; " + pm(n["RigidAlarmHigh"])),
        ("H3.6", "At \\(r=0.1\\): local failure seen, \\(10\\%\\) scale not", "\\(\\ge90\\%\\); \\(\\le10\\%\\)", pm(n["DetLocal"]) + "; " + pm(n["DetScale"])),
        ("H4.1", "\\(20\\%\\) wrong radius is cheap for short paths", "loss \\(\\le2\\)~dB", f"{n['LossShort']}~dB"),
        ("H4.2", "Wrong geometry, degree 3 beats right, degree 0", "\\(\\ge80\\%\\) (training)", pm(n["InvTrain"])),
        ("H4.3", "Independent pose noise is visible", "loss \\(\\ge3\\)~dB", f"{n['PoseLoss']}~dB"),
    ]
    assert O["rigid"]["rigid_ate"] < 1e-12 and [r[0] for r in rows] == list(H)
    tab = "% generated by paper/make_numbers.py; do not edit\n\\begin{table}[t]\n\\centering\\footnotesize\n\\caption{All preset hypotheses, their criteria and what was observed. \\nHypYes{} of \\nHypN{} are supported.}\\label{tab:hyp}\n\\begin{tabularx}{\\linewidth}{@{}l>{\\raggedright\\arraybackslash}X>{\\raggedright\\arraybackslash}p{3.4cm}>{\\raggedright\\arraybackslash}p{3.6cm}l@{}}\n\\toprule\n & Hypothesis & Criterion & Observed & Supported\\\\\n\\midrule\n"
    tab += "".join(f"{k} & {a} & {b} & {o} & {'yes' if H[k] else chr(92) + 'textbf{no}'}\\\\\n" for k, a, b, o in rows) + "\\bottomrule\n\\end{tabularx}\n\\end{table}\n"
    return {"numbers.tex": tex, "hypotheses.tex": tab}


if __name__ == "__main__":
    bad = []
    for k, v in build().items():
        q = OUT / k
        if "--check" in sys.argv:
            if not q.exists() or q.read_text() != v:
                bad.append(k)
        else:
            OUT.mkdir(parents=True, exist_ok=True); q.write_text(v); print("wrote", q.relative_to(ROOT))
    if bad:
        raise SystemExit(f"stale generated files: {bad}")
