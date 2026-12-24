"""Downloads the C3VD-DEFCOL clips listed in defcol_manifest.json and verifies every hash.

The data (CC BY 4.0) are not redistributed in this repository.
"""
import hashlib
import json
import pathlib
import tarfile
import tempfile
import urllib.request

from common import ROOT

M = json.loads((ROOT / "experiments/defcol_manifest.json").read_text())
OUT = ROOT / "data/defcol"

for name, c in M["clips"].items():
    if all((OUT / name / f).exists() and hashlib.sha256((OUT / name / f).read_bytes()).hexdigest() == h for f, h in c["files"].items()):
        print("present", name)
        continue
    with tempfile.TemporaryDirectory() as tmp:
        arc = pathlib.Path(tmp) / "clip.tar.gz"
        urllib.request.urlretrieve(f"{M['repository']}/resolve/{M['revision']}/{name}.tar.gz", arc)
        if hashlib.sha256(arc.read_bytes()).hexdigest() != c["archive_sha256"]:
            raise SystemExit(f"hash mismatch for {name}")
        with tarfile.open(arc) as t:
            for f in c["files"]:
                (OUT / name).mkdir(parents=True, exist_ok=True)
                (OUT / name / f).write_bytes(t.extractfile(f"{name}/{f}").read())
    print("verified", name)
