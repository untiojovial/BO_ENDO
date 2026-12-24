"""Runs one bench of the frozen campaign: ``run_phase4.py bench1|bench2|bench3|bench4 [shard shards]``."""
import json
import os
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"  # before numpy: workers already use every core

import phase4_lock
from common import ROOT, save

CFG = json.loads((ROOT / "experiments/phase4_config.json").read_text())


def config(name):
    c = dict(CFG[name])
    for k in ("seeds", "band_seeds"):
        if k in c:
            c[k] = list(range(c[k][0], c[k][1] + 1))
    return c


if __name__ == "__main__":
    lock = phase4_lock.verify()
    name, *rest = sys.argv[1:]
    c, clips = config(name), CFG["clips"]
    if name != "bench4":
        import defcol
        for k in sorted({x for v in clips.values() for x in v}):
            defcol.verify(k)
    if name == "bench1":
        import bench1_ghost as b
        r = b.run(c, clips["development"] + clips["static"])
    elif name == "bench2":
        import bench2_scale as b
        r = b.run(c, clips["development"] + clips["static"])
    elif name == "bench3":
        import bench3_deformable as b
        r = b.run(c, clips["radial"] + clips["centreline"])
    elif name == "bench4":
        import bench4_psnr as b
        i, n = map(int, rest) if rest else (0, 1)
        r = dict(runs=b.run(c, shard=i, shards=n))
        name = f"bench4_{i}" if n > 1 else name
    save(dict(protocol_lock=lock, **r), "phase4", f"{name}.json")
