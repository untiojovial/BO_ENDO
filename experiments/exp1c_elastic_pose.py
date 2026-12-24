"""Exp. 1C: camera motion hidden by an anchored elastic tube (linear Sanders-Koiter shell)."""
import numpy as np

from common import save, slope
from endogauge import elastic as el

R, h, Y, nu = 20.0, 2.0, 1.0, 0.45
out = dict(R=R, h=h, Y=Y, nu=nu)
ells = np.array([40.0, 80, 160, 320])
rows = []
for l in ells:
    Ka = el.condensed_stiffness(R, l, h, Y, nu, 0, 60)[0, 0]
    Kl = el.condensed_stiffness(R, l, h, Y, nu, 1, 60)
    b = el.beam_stiffness(R, l, h, Y, nu)
    Lam = 0.5 * (2 * np.pi * R * l * h * Y) * 0.05**2  # energy of a 5 % uniform axial strain
    rows.append(dict(ell=l, budget=Lam, axial=el.pose_radius(Ka, Lam), axial_beam=el.pose_radius(b["axial"], Lam),
                     roll_deg=float(np.degrees(el.pose_radius(b["torsion"], Lam))),
                     lateral=el.pose_radius(Kl, Lam, np.diag([1.0, 0])), lateral_beam=el.pose_radius(b["lateral"], Lam, np.diag([1.0, 0])),
                     tilt_deg=float(np.degrees(el.pose_radius(Kl, Lam, np.diag([0, 1.0]))))))
out["anchored"] = rows
L0 = 1.0
f = lambda **k: el.pose_radius(el.condensed_stiffness(k.get("R", R), k.get("l", 160.0), k.get("h", h), Y, nu, k.get("m", 0), 60), k.get("L", L0), None if k.get("m", 0) == 0 else np.diag([1.0, 0]))
ls = np.array([160.0, 240, 320, 480]); hs = np.array([0.5, 1, 2, 4]); bs = np.array([0.25, 1, 4]); Rs = np.array([10.0, 15, 20, 30])
out["exponents"] = dict(axial_budget=slope(bs, [f(L=x) for x in bs]), axial_length=slope(ls, [f(l=x) for x in ls]), axial_thickness=slope(hs, [f(h=x) for x in hs]), axial_radius=slope(Rs, [f(R=x, l=320.0) for x in Rs]),
                        lateral_length=slope(ls, [f(l=x, m=1) for x in ls]), lateral_radius=slope(Rs, [f(R=x, l=480.0, m=1) for x in Rs]))
# no anchor: rigid motions carry no elastic energy
ne, l = 40, 100.0
z = np.linspace(0, l, ne + 1); K = el.shell_stiffness(R, l, h, Y, nu, 1, ne); K0 = el.shell_stiffness(R, l, h, Y, nu, 0, ne)
v = np.zeros(6 * (ne + 1)); v[2::6] = -1; v[4::6] = 1
w = np.zeros_like(v); w[0::6] = -R; w[2::6] = -z; w[3::6] = -1; w[4::6] = z; w[5::6] = 1
a = np.zeros_like(v); a[0::6] = 1
ref = np.abs(K).max()
out["unanchored_rigid_energy"] = dict(lateral=float(abs(v @ K @ v) / ref), tilt=float(abs(w @ K @ w) / (ref * R**2)), axial=float(abs(a @ K0 @ a) / ref))
# minimax: minimum-energy pose attains the radius, other linear-in-budget choices do not
rng = np.random.default_rng(0)
Kl = el.condensed_stiffness(R, 160.0, h, Y, nu, 1, 60); Nn = np.diag([1.0, 0]); rad = el.pose_radius(Kl, 1.0, Nn)
Li = np.linalg.inv(np.linalg.cholesky(Kl)).T
t = np.linspace(0, 2 * np.pi, 20001); bd = np.sqrt(2) * Li @ np.stack([np.cos(t), np.sin(t)])
worst0 = np.abs(bd[0]).max()
shift = [float(np.abs(bd[0] - s * rad).max() / rad) for s in (0.1, 0.3, -0.5)]
out["estimator_worst_case_over_radius"] = dict(minimum_energy=float(worst0 / rad), shifted=shift)
save(out, "phase1", "exp1c.json")
