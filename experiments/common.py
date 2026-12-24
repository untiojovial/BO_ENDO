import json, pathlib, platform
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
deg = np.radians


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, (np.floating, float)):
        return float(f"{float(x):.10g}")
    if isinstance(x, np.integer):
        return int(x)
    return x


def save(obj, *parts):
    p = ROOT.joinpath("results", *parts)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(clean(obj), indent=1, sort_keys=True) + "\n")
    print("wrote", p.relative_to(ROOT))


def slope(x, y):
    return float(np.polyfit(np.log(x), np.log(y), 1)[0])
