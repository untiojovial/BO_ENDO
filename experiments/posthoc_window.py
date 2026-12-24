"""Exploratory, after the campaign: scenes of bench 1 whose polyp edge leaves the reconstruction window."""
import json
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

import bench1_ghost as b1
import run_phase4
from common import ROOT, save

cfg = run_phase4.config("bench1")
out = {}
for s in cfg["seeds"]:
    e = b1.polyp_scene(np.random.default_rng(s), cfg)[1]
    out[s] = float(np.abs(np.array([(e[:, 0] / e[:, 2] - 1) / .45, e[:, 1] / e[:, 2] / .45])).max())
outside = [s for s, t in out.items() if t > 1]
rows = json.loads((ROOT / "results/phase4/bench1.json").read_text())["reconstruction"]
w = lambda keep: max(abs(x["diameter_error"]) for x in rows if x["layout"] == "K4_staggered" and (x["seed"] in outside) != keep)
save(dict(edge_position=out, outside=outside, staggered_max_error_inside=w(True), staggered_max_error_outside=w(False)), "phase4", "posthoc_window.json")
print(outside, w(True), w(False))
