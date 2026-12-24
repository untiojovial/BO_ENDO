"""Freezes (``--freeze``) or verifies the SHA-256 of protocol, configuration and code."""
import hashlib
import json
import sys

from common import ROOT

LOCK = ROOT / "results/phase4/protocol_lock.json"
FILES = ["docs/PROTOCOL_EXPERIMENTS.md", "experiments/phase4_config.json", "experiments/defcol_manifest.json", "experiments/defcol.py", "experiments/common.py",
         "experiments/bench1_ghost.py", "experiments/bench2_scale.py", "experiments/bench3_deformable.py", "experiments/bench4_psnr.py",
         "experiments/run_phase4.py", "experiments/analyse_phase4.py", "experiments/phase4_lock.py", "uv.lock"] + \
        [f"src/endogauge/{m}.py" for m in ("hj", "reconstruct", "ratio_gauge", "radiometry", "scale_info", "elastic", "quotient", "sh_nullspace")]


def digest():
    return {f: hashlib.sha256((ROOT / f).read_bytes()).hexdigest() for f in FILES}


def verify():
    lock = json.loads(LOCK.read_text())
    bad = [f for f, h in digest().items() if lock["files"].get(f) != h]
    if bad:
        raise SystemExit(f"protocol lock violated: {bad}")
    return hashlib.sha256(LOCK.read_bytes()).hexdigest()


if __name__ == "__main__":
    if "--freeze" in sys.argv:
        if LOCK.exists():
            raise SystemExit("already frozen; amendments must be logged in docs/ERRATA_AND_KILLS.md")
        LOCK.parent.mkdir(parents=True, exist_ok=True)
        LOCK.write_text(json.dumps(dict(files=digest()), indent=1, sort_keys=True) + "\n")
    print("lock", verify())
