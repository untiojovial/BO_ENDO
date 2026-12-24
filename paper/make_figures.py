"""Vector figures of the manuscript, drawn from results/ and from src/endogauge only."""
import json
import pathlib
import sys

import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm, TwoSlopeNorm

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "experiments")]
from endogauge import hj, ratio_gauge as rg

OUT = ROOT / "paper/figures"
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]                   # fixed categorical order
SEQ = LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
DIV = LinearSegmentedColormap.from_list("div", ["#2370cd", "#9dc8f7", "#efefef", "#f6a9a9", "#dc3c3d"])
ORD = ["#84b9f3", "#257de0", "#0e3d7e"]                                       # ordinal ramp
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "DejaVu Sans"], "font.size": 7.5, "axes.titlesize": 8, "axes.titleweight": "bold",
                     "axes.titlelocation": "left", "axes.labelcolor": INK, "text.color": INK, "axes.edgecolor": "#b5b5b5", "axes.linewidth": .6, "xtick.color": INK2, "ytick.color": INK2,
                     "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": .5, "axes.axisbelow": True, "legend.frameon": False, "legend.fontsize": 7, "lines.linewidth": 1.5,
                     "lines.solid_capstyle": "round", "pdf.fonttype": 42, "mathtext.fontset": "dejavusans", "svg.hashsalt": "endogauge"})
load = lambda *p: json.loads(ROOT.joinpath("results", *p).read_text())
deg = np.radians


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight", pad_inches=.03, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)
    print("wrote", name)


def ref(ax, y, txt, x=1.0, **k):
    ax.axhline(y, color=INK2, lw=1, dashes=(5, 3), zorder=1.5)
    ax.annotate(txt, (x, y), xycoords=("axes fraction", "data"), xytext=(-2, 3), textcoords="offset points", ha="right", color=INK2, fontsize=6.5, bbox=dict(fc="white", ec="none", pad=.8, alpha=.85), **k)


def ghosts():
    R, amp = 20.0, 95.0
    g = lambda p: amp * np.cos(3 * p); dg = lambda p: -3 * amp * np.sin(3 * p)
    fig = plt.figure(figsize=(6.6, 2.05))
    gs = fig.add_gridspec(1, 4, width_ratios=[1.12, 1.12, 1, 1], wspace=.3)
    z, p = np.meshgrid(np.linspace(13, 52, 34), np.linspace(0, 2 * np.pi, 97), indexing="ij")
    light = matplotlib.colors.LightSource(azdeg=240, altdeg=35)
    for k, (sg, c, nm) in enumerate(((1, "#6aabf1", "(a) Lumen A"), (-1, "#f7a477", "(b) Lumen B"))):
        ax = fig.add_subplot(gs[k], projection="3d", computed_zorder=False)
        r = R / np.sqrt(1 - sg * g(p) / z**2)
        ax.plot_surface(z, r * np.cos(p), r * np.sin(p), color=c, rstride=1, cstride=1, linewidth=.15, edgecolor=c, antialiased=True, shade=True, lightsource=light)
        for z1 in (13, 26, 39, 52):
            r = R / np.sqrt(1 - sg * g(p[0]) / z1**2)
            ax.plot(z1 + 0 * p[0], r * np.cos(p[0]), r * np.sin(p[0]), color=INK, lw=.55, zorder=10)
        ax.scatter([0], [0], [0], color=INK, s=16, edgecolor="white", linewidth=.7, zorder=12, depthshade=False)
        ax.set_box_aspect((1.04, 1, 1), zoom=1.32); ax.set_axis_off(); ax.view_init(17, 222)
        ax.set_xlim(-2, 52); ax.set_ylim(-26, 26); ax.set_zlim(-26, 26)
        ax.set_title(nm, y=.98)
    fig.text(.2, .2, "dot: camera and LED", fontsize=6.5, color=INK2)
    ax = fig.add_subplot(gs[2])
    T, P = np.meshgrid(np.linspace(deg(20), deg(60), 60), np.linspace(0, 2 * np.pi, 181), indexing="ij")
    I = hj.ghost_pair_q2(T, P, g, dg, R) ** -.5
    ax.contourf(np.degrees(T) * np.cos(P), np.degrees(T) * np.sin(P), (I / I.max()) ** (1 / 2.2), 16, cmap="gray")
    ax.set_aspect("equal"); ax.set_axis_off(); ax.set_title("(c) Image of both")
    ax.text(0, -66, r"field: 20$^\circ$ to 60$^\circ$ off axis", ha="center", va="top", fontsize=6.5, color=INK2)
    ax = fig.add_subplot(gs[3])
    q, z0 = np.linspace(0, 2 * np.pi, 400), 16.0
    for s, c, n in ((1, C[0], "A"), (-1, C[1], "B")):
        r = R / np.sqrt(1 - s * g(q) / z0**2)
        ax.plot(r * np.cos(q), r * np.sin(q), color=c, label=n)
    ax.plot(R * np.cos(q), R * np.sin(q), color=INK2, lw=1, dashes=(5, 3), label="cylinder")
    ax.set_aspect("equal"); ax.set_xlabel("mm", labelpad=1); ax.set_title(f"(d) Sections at $z={z0:.0f}$ mm")
    ax.set_xticks([-20, 0, 20]); ax.set_yticks([-20, 0, 20]); ax.set_xlim(-29, 29); ax.set_ylim(-29, 29)
    ax.legend(loc="center", handlelength=1.1, labelspacing=.3, fontsize=6, handletextpad=.5)
    save(fig, "ghosts")


def band():
    fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.35), gridspec_kw=dict(width_ratios=[1, 1.25], wspace=.25))
    tm, t = 60, np.linspace(12, 59.7, 160)
    lo, up = hj.ambiguity_band(deg(t), deg(tm)); d = 1 / np.sin(deg(t))
    cl, cu = hj.band_closed_form(deg(t), deg(tm))
    a = ax[0]
    a.fill_between(t, lo / d, up / d, color=C[0], alpha=.14, lw=0)
    a.plot(t, up / d, color=C[0], label="exact band"); a.plot(t, lo / d, color=C[0])
    a.plot(t, cl, color=C[1], lw=1.1); a.plot(t, cu, color=C[1], lw=1.1, label="closed-form bounds")
    a.axhline(1, color=INK2, lw=1, dashes=(5, 3)); a.text(13, 1.012, "true cylinder", fontsize=6.5, color=INK2, va="bottom")
    a.set_ylim(0, 1.16); a.set_xlim(12, 60); a.set_xlabel(r"angle to the optical axis $\theta$ (deg), rim at 60$^\circ$"); a.set_ylabel(r"$d/d_{\rm cyl}$")
    a.legend(loc="lower left"); a.set_title("(a) Surfaces with the image of a cylinder")
    B = sorted(load("phase4", "bench1.json")["certified"], key=lambda x: x["true"])
    a = ax[1]; x = np.arange(len(B))
    a.vlines(x, [b["low"] for b in B], [b["high"] for b in B], color=C[0], alpha=.45, lw=1.0, label="certified interval from one image")
    a.plot(x, [b["true"] for b in B], color=INK, lw=1.3, label="true diameter")
    ref(a, 10, "10 mm"); ref(a, 5, "5 mm")
    a.set_xlim(-2, len(B) + 1); a.set_ylim(0, None); a.set_xlabel("simulated polyps, sorted by size"); a.set_ylabel("diameter (mm)")
    a.legend(loc="upper left"); a.set_title("(b) What one image certifies")
    save(fig, "band")


def scale():
    S = load("phase4", "summary.json")["bench2"]; F = S["single_frame_radius"]
    ds = sorted(map(float, F["single"]["0.0"])); et = sorted(map(float, F["single"])); dbar = S["mean_depth"]
    fig, ax = plt.subplots(1, 3, figsize=(6.6, 2.3), gridspec_kw=dict(wspace=.42, width_ratios=[1, 1, 1.25]))
    g = lambda q, d: str(int(d)) + ".0" if d == int(d) else str(d)
    key = {float(k): k for k in F["single"]}; kd = {float(k): k for k in F["single"]["0.0"]}
    norm = LogNorm(.05, 50)
    for a, l, nm in zip(ax, ("single", "ring3"), ("(a) One offset LED", "(b) Three fused LEDs")):
        M = np.array([[F[l][key[e]][kd[d]] for d in ds] for e in et])
        for i in range(len(et)):
            for j in range(len(ds)):
                a.add_patch(plt.Rectangle((j + .03, i + .03), .94, .94, color=SEQ(norm(M[i, j])), lw=0))
                v = np.expm1(M[i, j]) if M[i, j] < 5 else np.inf
                a.text(j + .5, i + .5, f"{M[i, j]:.2f}" if M[i, j] < 1 else f"{M[i, j]:.1f}" if M[i, j] < 10 else f"{M[i, j]:.0f}", ha="center", va="center", fontsize=5.8, color="white" if M[i, j] > .75 else INK)
        a.set_xlim(0, len(ds)); a.set_ylim(0, len(et)); a.grid(False)
        a.set_xticks(np.arange(len(ds)) + .5, [f"{100 * d / dbar:.1f}" for d in ds]); a.set_yticks(np.arange(len(et)) + .5, [f"{100 * e:g}" for e in et])
        a.set_xlabel(r"$\delta/\bar d$ (%)"); a.set_title(nm); a.tick_params(length=0, labelsize=6.3)
        for s in a.spines.values():
            s.set_visible(False)
    ax[0].set_ylabel(r"albedo variation $\eta$ (% per mm)")
    a = ax[2]
    names = [("single", "one offset LED"), ("pair", "fused pair"), ("ring3", "fused ring of 3"), ("ring3_modulated", "3 modulated, 1 frame"), ("staggered_modulated", "staggered 4, 1 frame")]
    for (l, n), c in zip(names, C):
        y = [100 * S["crlb_curve"][l][kd[d]] for d in ds]
        a.plot([100 * d / dbar for d in ds], y, color=c, label=n, marker="o", ms=3.6, mec="white", mew=.6, ls="--" if "modul" in l else "-", dashes=(4, 1.5) if "modul" in l else (None, None))
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel(r"$\delta/\bar d$ (%)"); a.set_ylabel("std of scale (%)"); a.set_title("(c) Statistical error")
    a.set_xticks([2, 5, 10], ["2", "5", "10"]); a.set_yticks([1, 10, 100], ["1", "10", "100"]); a.minorticks_off()
    a.set_ylim(None, 700); a.legend(loc="upper right", fontsize=5.8, handlelength=2.2, labelspacing=.25, borderaxespad=0)
    save(fig, "scale")


def leds():
    S = load("phase4", "summary.json")["bench1"]["layouts"]
    fig = plt.figure(figsize=(6.6, 2.3)); gs = fig.add_gridspec(1, 5, width_ratios=[.95, .4, 1.15, .5, .95], wspace=.05)
    a = fig.add_subplot(gs[0], projection="3d")
    P = rg.staggered_square(.5) @ np.array([[np.cos(.2), np.sin(.2), 0], [-np.sin(.2), np.cos(.2), 0], [0, 0, 1]]); q = np.linspace(0, 2 * np.pi, 120)
    a.plot(np.cos(q), np.sin(q), 0 * q, color="#b5b5b5", lw=1)
    a.scatter([0], [0], [0], color=INK, s=22, marker="s"); a.text(0, 0, .3, "camera", fontsize=6.5, color=INK2, va="top", ha="center")
    for i, (x, y, z) in enumerate(P):
        a.plot([x, x], [y, y], [0, z], color="#b5b5b5", lw=1); a.scatter([x], [y], [z], color=C[0], s=34, edgecolor="white", linewidth=.8, depthshade=False)
        a.text(x * 1.1, y * 1.1, z + (.16 if z > 0 else -.2), r"$+h$" if z > 0 else r"$-h$", fontsize=7, ha="center", va="center")
    a.set_axis_off(); a.view_init(26, -62); a.set_box_aspect((1, 1, .62), zoom=1.28); a.set_xlim(-1, 1); a.set_ylim(-1, 1); a.set_zlim(-.62, .62)
    a.set_title("(a) Optimal four-LED ring", y=.98)
    a = fig.add_subplot(gs[2])
    R, dl, sg = 20., 3., .01
    th = np.linspace(20, 70, 301); d = R / np.sin(deg(th))
    a.plot(th, 100 * sg * np.sqrt(2) * (d / dl) ** 2 / np.maximum(1.5 * np.abs(np.cos(2 * deg(th))), 1e-9), color=C[1], label="coplanar ring, any $K\\geq5$")
    a.plot(th, [100 * rg.staggered_depth_std(deg(x), y, dl, .5, sg) for x, y in zip(th, d)], color=C[0], label="staggered square, $h=\\delta/2$")
    for K, c in ((6, C[1]), (4, C[0])):
        L = rg.regular_ring(6) * dl if K == 6 else rg.staggered_square(.5) * dl
        for x in (25, 32, 39, 51, 58, 65):
            s = []
            for f in np.linspace(0, 2 * np.pi, 24, endpoint=False):
                u = np.array([np.sin(deg(x)) * np.cos(f), np.sin(deg(x)) * np.sin(f), np.cos(deg(x))]); D = R / np.sin(deg(x)); n = -np.array([np.cos(f), np.sin(f), 0]); nu = n / (-(n @ u) * D)
                s.append(1 / rg.depth_information(u, D, nu, L))
            a.plot(x, 100 * sg * np.sqrt(np.mean(s)), "o", ms=4.2, color=c, mec="white", mew=.7)
    a.set_yscale("log"); a.set_ylim(2, 2e4); a.set_xlim(20, 70); a.axvline(45, color=INK2, lw=1, dashes=(5, 3)); a.text(46, 2.5, "blind angle", fontsize=6.5, color=INK2)
    a.set_yticks([10, 100, 1000, 10000], ["10", "100", "1,000", "10,000"]); a.minorticks_off()
    a.set_xlabel(r"angle to the optical axis $\theta$ (deg)"); a.set_ylabel("std of depth (%)", labelpad=1); a.text(47.5, 3500, "coplanar ring,\nany $K\\geq5$", fontsize=6.5, va="center"); a.text(69.5, 14, "staggered square, $h=\\delta/2$", fontsize=6.5, ha="right"); a.set_title("(b) Depth from one pixel")
    a = fig.add_subplot(gs[4])
    names = [("K2", "2 LEDs"), ("K3", "3, coplanar"), ("K4", "4, coplanar"), ("K4_staggered", "4, staggered"), ("one_known", "1, known gain")]
    for i, (l, n) in enumerate(names[::-1]):
        s = S[f"{l}/0.1"]; c = C[0] if l == "K4_staggered" else "#8a8a8a"
        a.plot([100 * v for v in s["diameter_error_ci"]], [i, i], color=c, lw=1.6); a.plot(100 * s["diameter_error"], i, "o", color=c, ms=5.5, mec="white", mew=.9)
        a.annotate(f"{100 * s['diameter_error']:.2g}", (100 * s["diameter_error"], i), xytext=(0, 5), textcoords="offset points", ha="center", fontsize=6.5)
    a.set_yticks(range(5), [n for _, n in names[::-1]]); a.set_xscale("log"); a.set_xlim(.1, 100); a.set_xticks([.1, 1, 10, 100], ["0.1", "1", "10", "100"]); a.minorticks_off(); a.grid(axis="y", visible=False); a.set_ylim(-.5, 4.6)
    a.set_xlabel("diameter error (%)"); a.set_title("(c) Polyp size, textured wall")
    save(fig, "leds")


def deformable():
    S = load("phase4", "summary.json")["bench3"]
    fig, ax = plt.subplots(1, 3, figsize=(6.6, 2.35), gridspec_kw=dict(wspace=.8, width_ratios=[1, 1.1, 1.05]))
    a = ax[0]
    for m, c, n in ((1, C[1], "lateral load"), (0, C[0], "ring contraction")):
        for ell, dash in ((320., (None, None)),):
            q = [x for x in S["tube_curve"] if x["m"] == m and x["ell"] == ell]
            a.plot([x["amplitude"] for x in q], [x["minimum_energy"] for x in q], color=c, dashes=dash, label=n)
    a.set_xlabel("contraction of the hidden wall (mm)"); a.set_ylabel("error of best estimate (mm)"); a.set_title("(a) Anchored tube"); a.legend(fontsize=6.3, loc="upper left", labelspacing=.25, borderaxespad=0, handlelength=2); a.set_xlim(0, 8.2); a.set_ylim(0, 10.5)
    a = ax[1]; O = S["odometry"]
    lab = dict(rigid="rigid", low="radial, low", med="radial, medium", high="radial, high", shift="centreline shift", warp="centreline warp", exp_tail_warp="tail warp", exp_tail_warp_high="tail warp, high")
    ks = [k for k in lab if k in O][::-1]
    for i, k in enumerate(ks):
        a.plot(O[k]["hidden_rms"], i, "o", color=C[0], ms=5.5, mec="white", mew=.9, label="hidden pose shift" if i == 0 else None)
        a.plot(O[k]["rigid_ate"], i, "s", color=C[1], ms=4.8, mec="white", mew=.9, label="odometry ATE" if i == 0 else None)
    a.set_yticks(range(len(ks)), [lab[k] for k in ks]); a.grid(axis="y", visible=False); a.set_xlabel("position error (mm)"); a.set_title("(b) Scanned colon"); a.legend(loc="upper right", fontsize=6.3, handlelength=1, borderaxespad=0)
    a = ax[2]; B = S["budget_grid"]; F = S["false_alarm"]; P = S["power"]
    rows = [(F["high"]["alarm"], C[1], "no error, deformed"), (P["outliers/0.1"]["detect"], C[0], "local failure"), (P["scale/0.1"]["detect"], C[2], "10% scale error")]
    for y, c, n in rows:
        a.plot(B, [100 * v for v in y], color=c, marker="o", ms=4, mec="white", mew=.7, label=n)
    a.set_ylim(-4, 128); a.set_yticks([0, 50, 100]); a.set_xlabel("deformation budget $r$"); a.set_ylabel("alarms (%)"); a.set_title("(c) Cycle certificate"); a.legend(loc="upper right", fontsize=6.3, ncols=1, labelspacing=.25, borderaxespad=0)
    save(fig, "deformable")


def psnr():
    S = load("phase4", "summary.json")["bench4"]["cells"]
    fig, ax = plt.subplots(1, 4, figsize=(6.6, 1.95), sharey=True, gridspec_kw=dict(wspace=.12))
    k = 0
    for l, ln in (("lit", "moving light"), ("ambient", "ambient light")):
        for b in (4, 24):
            a = ax[k]
            for L, c in zip((0, 1, 3), ORD):
                s = S[f"B{b}/{l}/L{L}"]
                a.plot([0, 5, 10, 20], [s["reference_train"]] + [s["reference_train"] - s[f"depth{d}"][0] for d in ("0.05", "0.1", "0.2")], color=c, marker="o", ms=3.8, mec="white", mew=.6, label=f"degree {L}")
            a.set_title(f"({'abcd'[k]}) {ln}, {b} mm", fontsize=7.3); a.set_xticks([0, 10, 20]); a.set_xlabel("radius error (%)"); k += 1
    ax[0].set_ylabel("best training PSNR (dB)"); ax[0].legend(loc="lower left", fontsize=6.3, labelspacing=.25, borderaxespad=0)
    save(fig, "psnr")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True, parents=True)
    todo = sys.argv[1:] or ["ghosts", "band", "scale", "leds", "deformable", "psnr"]
    for n in todo:
        globals()[n]()
