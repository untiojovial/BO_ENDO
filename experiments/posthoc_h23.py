"""Exploratory, after the campaign: why H2.3 failed in one clip. Not part of the frozen protocol."""
import json
import os
import pathlib
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

import bench2_scale as b2
import common
from endogauge import scale_info as si

ROOT = pathlib.Path(__file__).resolve().parents[1]
cfg = json.loads((ROOT / "experiments/phase4_config.json").read_text())
B, out = cfg["bench2"], []
for clip in sorted({x["clip"] for x in json.loads((ROOT / "results/phase4/bench2.json").read_text())["scale"]}):
    cam, _, _ = b2.points(clip, B, np.random.default_rng([B["seed"], sum(map(ord, clip))]))
    d = np.array([np.linalg.norm(X, axis=1) for X, _ in cam])
    L = b2.emissions("ring3", 3.0)[0]
    S = np.stack([si.scale_sensitivity(X, n, L) for X, n in cam]); P = si.interaction(S)
    share = np.sum(P**2, 1) / np.sum(P**2)
    full = B["sigma"] / np.linalg.norm(P)
    k = int(np.argmax(share)); rest = [i for i in range(len(cam)) if i != k]
    out.append(dict(clip=clip, nearest_point_mm=float(d.min()), mean_depth_nearest_view=float(d.mean(1).min()), mean_depth_farthest_view=float(d.mean(1).max()), dominant_view_share=float(share[k]),
                    crlb_8_views=float(full), crlb_without_dominant_view=float(B["sigma"] / np.linalg.norm(si.interaction(S[rest])))))
common.save(out, "phase4", "posthoc_h23.json")
for x in out: print({k: (round(v, 4) if isinstance(v, float) else v[:34]) for k, v in x.items()})
