"""Reader for C3VD-DEFCOL clips (geometry and poses only) and ray casting."""
import hashlib
import json
import os

import numpy as np

from common import ROOT

MANIFEST = json.loads((ROOT / "experiments/defcol_manifest.json").read_text())
DATA = os.environ.get("DEFCOL_DIR", str(ROOT / "data/defcol"))


def verify(name):
    """Recompute the SHA-256 of the extracted files against the frozen manifest."""
    for f, h in MANIFEST["clips"][name]["files"].items():
        g = hashlib.sha256(open(os.path.join(DATA, name, f), "rb").read()).hexdigest()
        if g != h:
            raise RuntimeError(f"hash mismatch: {name}/{f}")


def load(name, check=True):
    if check:
        verify(name)
    p = os.path.join(DATA, name)
    poses = np.array([[float(q) for q in l.split(",")] for l in open(f"{p}/pose.txt") if l.strip()]).reshape(-1, 4, 4).transpose(0, 2, 1)
    U, _, Vt = np.linalg.svd(poses[:, :3, :3])
    poses[:, :3, :3] = U @ Vt                                  # remove text round-off
    v, f = [], []
    for l in open(f"{p}/aligned_model.obj"):
        if l.startswith("v "):
            v.append(l.split()[1:4])
        elif l.startswith("f "):
            f.append([int(q.split("/")[0]) - 1 for q in l.split()[1:4]])
    v, f = np.array(v, float), np.array(f)
    W = np.fromfile(f"{p}/world_vertex_positions.bin", "<f4").reshape(len(poses), len(v), 3).astype(float)
    return poses, v, f, W


def vertex_normals(V, F):
    """Area-weighted normals (sign is fixed later, towards the camera)."""
    a = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    n = np.zeros_like(V)
    for k in range(3):
        for c in range(3):
            n[:, c] += np.bincount(F[:, k], a[:, c], len(V))
    return n / np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30)


class Caster:
    def __init__(self, V, F):
        import trimesh
        from trimesh.ray.ray_pyembree import RayMeshIntersector

        self.V, self.F = V, F
        self.R = RayMeshIntersector(trimesh.Trimesh(V, F, process=False))
        self.N = vertex_normals(V, F)

    def cast(self, origin, dirs):
        """Depth, interpolated unit normal (towards origin) and hit mask."""
        loc, ir, it = self.R.intersects_location(np.repeat(origin[None], len(dirs), 0), dirs, multiple_hits=False)
        d = np.full(len(dirs), np.nan); n = np.full((len(dirs), 3), np.nan)
        d[ir] = np.linalg.norm(loc - origin, axis=1)
        T = self.V[self.F[it]]
        e0, e1, e2 = T[:, 1] - T[:, 0], T[:, 2] - T[:, 0], loc - T[:, 0]
        d00, d01, d11 = np.sum(e0 * e0, 1), np.sum(e0 * e1, 1), np.sum(e1 * e1, 1)
        d20, d21 = np.sum(e2 * e0, 1), np.sum(e2 * e1, 1)
        den = d00 * d11 - d01**2
        b1, b2 = (d11 * d20 - d01 * d21) / den, (d00 * d21 - d01 * d20) / den
        m = (self.N[self.F[it]] * np.stack([1 - b1 - b2, b1, b2], 1)[..., None]).sum(1)
        m /= np.linalg.norm(m, axis=1, keepdims=True)
        m *= -np.sign(np.sum(m * dirs[ir], 1, keepdims=True))
        n[ir] = m
        return d, n

    def visible(self, origin, idx, tol=.15):
        """Vertices of ``idx`` whose segment to the camera is unobstructed."""
        r = self.V[idx] - origin
        L = np.linalg.norm(r, axis=1)
        d, _ = self.cast(origin, r / L[:, None])
        return np.abs(d - L) < tol


def polar_dirs(theta, phi):
    A, B = np.meshgrid(theta, phi, indexing="ij")
    return np.stack([np.sin(A) * np.cos(B), np.sin(A) * np.sin(B), np.cos(A)], -1)
