"""Exp. 1A: ghost colons with constant known albedo, ambiguity band, polyps, selection."""
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from common import deg, save, slope
from endogauge import hj, selection

R = 20.0
out = {}

# 1. closed-form pair, arbitrary azimuthal profile, 60 digits -----------------
G = lambda p: 60 * mp.cos(2 * p) + 25 * mp.sin(5 * p + 1)
dG = lambda p: -120 * mp.sin(2 * p) + 125 * mp.cos(5 * p + 1)
vp = lambda t, p: (R**2 / mp.sin(t) ** 2 + G(p) / mp.cos(t) ** 2) / 2
vm = lambda t, p: (R**2 / mp.sin(t) ** 2 - G(p) / mp.cos(t) ** 2) / 2
Q2 = lambda t, p: mp.mpf(R) ** 4 / mp.sin(t) ** 6 + G(p) ** 2 / mp.cos(t) ** 6 + dG(p) ** 2 / (4 * mp.sin(t) ** 2 * mp.cos(t) ** 4)
worst = 0
rng = np.random.default_rng(1)
for t, p in zip(rng.uniform(deg(20), deg(60), 20), rng.uniform(0, 6.28, 20)):
    for v in (vp, vm):
        with mp.workdps(60):
            worst = max(worst, abs(hj.hj_residual_mp(v, Q2, t, p) / Q2(mp.mpf(t), mp.mpf(p))))
out["closed_form_pair_max_relative_residual"] = mp.nstr(worst, 3)

# 2. axisymmetric ghost, 35 digits, against the double-precision integrator ---
tm, th = 70, 40
beta = 0.9 * hj.v_cyl(deg(tm), R)
hi = hj.ghost_axisymmetric_mp(mp.radians(th), mp.radians(tm), mp.mpf(beta), R=20, dps=35)
hi2 = hj.ghost_axisymmetric_mp(mp.radians(th), mp.radians(tm), mp.mpf(beta), R=20, dps=45)
lo = hj.ghost_axisymmetric([deg(th)], deg(tm), beta, R)[0]
out["axisymmetric_ode"] = dict(value=mp.nstr(hi, 32), self_consistency=mp.nstr(abs(hi - hi2) / hi2, 3), double_relative_error=float(abs(hi - lo) / hi))

# 3. two-dimensional Cauchy problem -------------------------------------------
tmin, tmax = deg(20), deg(65)
amp = 0.04 * hj.v_cyl(tmax, R)
g = lambda p: amp * np.cos(3 * p); dg = lambda p: -3 * amp * np.sin(3 * p)
n = 64
res = hj.characteristics_cylinder(g, dg, tmin, tmax, R, n_phi=n, n_theta=5)
k = np.fft.fftfreq(n, 1 / n)
errs = []
for j in range(1, 5):
    # check q = dv/dphi independently: v(phi0), phi(phi0) spectrally differentiated
    dv = np.real(np.fft.ifft(1j * k * np.fft.fft(res["v"][j])))
    errs.append(np.max(np.abs(dv / res["jac"][j] - res["q"][j])) / np.max(np.abs(res["v"][j])))
t = res["theta"][:, None]
H = res["p"] ** 2 + res["q"] ** 2 / np.sin(t) ** 2 + 4 * res["v"] ** 2 - hj.q_cyl(t, R) ** 2
out["cauchy_2d"] = dict(max_relative_equation_residual=float(np.max(np.abs(H) / hj.q_cyl(t, R) ** 2)),
                        max_relative_gradient_mismatch=float(max(errs)), min_jacobian=float(res["jac"].min()),
                        rim_relative_perturbation_v=0.04,
                        deviation_theta20=float(np.max(np.abs(res["v"][-1] / hj.v_cyl(tmin, R) - 1))),
                        predicted_tan2=float(0.04 * np.tan(tmin) ** 2 / np.tan(tmax) ** 2))

# 4. exact ambiguity band ------------------------------------------------------
band = []
for tm in (50, 60, 70, 80):
    ths = [x for x in (15, 30, 40, 50, 55, 60, 65, 70, 75) if x < tm]
    low, up = hj.ambiguity_band(deg(np.array(ths)), deg(tm), R, 0.0)
    low3, _ = hj.ambiguity_band(deg(np.array(ths)), deg(tm), R, 3.0)
    true = R / np.sin(deg(np.array(ths)))
    band += [dict(theta_max=tm, theta=a, low=b, low_dmin3=c, up=d) for a, b, c, d in zip(ths, low / true, low3 / true, up / true)]
out["band_ratio"] = band
ths = deg(np.linspace(5, 25, 9))
low, up = hj.ambiguity_band(ths, deg(60), R)
out["decay_exponent_width_vs_tan"] = slope(np.tan(ths), (up - low) / (R / np.sin(ths)))

# 5. diameter of a polyp under known radiometry --------------------------------
out["incidence_needed_deg"] = {f"{a}->{b}": hj.critical_incidence_deg(b / a) for a, b in ((4, 5), (4, 6), (5, 6), (9, 10), (4, 10), (4, 11))}


def chord(d1, d2, dt):
    return np.sqrt(d1**2 + d2**2 - 2 * d1 * d2 * np.cos(dt))


# widest admissible confusion inside the exact band, wall at least 3 mm from the lens:
# where does d_up/d_low reach 2.5, and does a 4 mm polyp fit between there and the rim?
fit = []
for tm in (50, 60, 70, 80):
    x = np.linspace(deg(10), deg(tm) - 1e-4, 4000)
    low, up = hj.ambiguity_band(x, deg(tm), R, 3.0)
    i = int(np.argmax(up / low >= 2.5))
    fit.append(dict(theta_max=tm, theta_star=float(np.degrees(x[i])), gap_deg=float(tm - np.degrees(x[i])),
                    angular_diameter_4mm_deg=float(np.degrees(2 * np.arctan(2 / low[i]))),
                    fits=bool(2 * np.arctan(2 / low[i]) < deg(tm) - x[i])))
out["ratio_2p5_location"] = fit

# 6. pair of colons with an actual (non-critical) polyp ------------------------
tp, pp, w, kap = deg(52), 0.0, 0.13, 0.055
tmr, tmn = deg(68), deg(20)


def base(t, p):
    c = np.sin(t) * np.sin(tp) * np.cos(p - pp) + np.cos(t) * np.cos(tp)
    B = np.exp(-(1 - c) / w**2)
    ct = np.cos(t) * np.sin(tp) * np.cos(p - pp) - np.sin(t) * np.cos(tp)
    cp_ = -np.sin(t) * np.sin(tp) * np.sin(p - pp)
    a0 = R**2 / (2 * np.sin(t) ** 2); a0t = -R**2 * np.cos(t) / np.sin(t) ** 3
    return a0 * (1 - kap * B), a0t * (1 - kap * B) - a0 * kap * B * ct / w**2, -a0 * kap * B * cp_ / w**2


bfrac = 0.8


def bfield(t, p):
    """Transport b along the flow of grad a from the rim, for one theta, many phi."""
    p = np.atleast_1d(p)
    m = p.size
    if abs(t - tmr) < 1e-15:
        return bfrac * R**2 / (2 * np.sin(tmr) ** 2) * np.ones(m)

    def rhs(s, y):
        a, at, ap = base(s, y[:m])
        return np.concatenate([ap / (np.sin(s) ** 2 * at), 4 * a / at])

    sol = solve_ivp(rhs, (t, tmr), np.concatenate([p, np.zeros(m)]), method="DOP853", rtol=1e-13, atol=1e-13)
    return bfrac * R**2 / (2 * np.sin(tmr) ** 2) * np.exp(sol.y[m:, -1])


tt = np.linspace(tmn, tmr, 400); P = np.linspace(-0.6, 0.6, 201)
T2, P2 = np.meshgrid(tt, P, indexing="ij")
at_max = float(base(T2, P2)[1].max())
c8 = np.array([1 / 280, -4 / 105, 1 / 5, -4 / 5, 0, 4 / 5, -1 / 5, 4 / 105, -1 / 280])
mism = []
for t0, p0 in ((deg(50), 0.05), (deg(53), -0.08), (deg(45), 0.02), (deg(35), 0.03)):
    h = 4e-3
    bt = sum(c * bfield(t0 + j * h, p0)[0] for j, c in zip(range(-4, 5), c8) if c) / h
    bp = c8 @ bfield(t0, p0 + h * np.arange(-4, 5)) / h
    b0 = bfield(t0, p0)[0]; a, a_t, a_p = base(t0, p0)
    I = [1 / np.sqrt((a_t + s * bt) ** 2 + (a_p + s * bp) ** 2 / np.sin(t0) ** 2 + 4 * (a + s * b0) ** 2) for s in (1, -1)]
    mism.append(abs(I[0] / I[1] - 1))
e1, e2 = tp - 1.5 * w, tp + 1.5 * w
D = {}
for nm, s in (("far", 1), ("mean", 0), ("near", -1)):
    d1, d2 = (np.sqrt(2 * (base(x, 0.0)[0] + s * bfield(x, 0.0)[0])) for x in (e1, e2))
    D[nm] = float(chord(d1, d2, e2 - e1))
# cross-section normal to the viewing meridian (free of foreshortening)
dphi = 1.5 * w / np.sin(tp)
W = {}
for nm, s in (("far", 1), ("mean", 0), ("near", -1)):
    d = np.sqrt(2 * (base(tp, dphi)[0] + s * bfield(tp, dphi)[0]))
    W[nm] = float(2 * d * np.sin(tp) * np.sin(dphi))
out["polyp_pair"] = dict(max_dadtheta=at_max, max_relative_image_mismatch=float(max(mism)), radial_extent_mm=D, transverse_width_mm=W,
                         width_ratio=W["far"] / W["near"], rim_b_over_a=bfrac, theta_polyp_deg=52, theta_max_deg=68)

# 7. selection by the smoothness term ------------------------------------------
sel = []
for tm in (45, 60, 70):
    qm = hj.q_cyl(deg(tm), R) / 2; bc = hj.v_cyl(deg(tm), R)
    betas = np.array([0.2, 0.5, 0.8, 1.0, 0.5 * (1 + qm / bc), qm / bc]) * bc
    for name, w_ in (("uniform", None), ("edge_aware", lambda t: np.exp(-np.abs(3 * np.sin(t) ** 2 * np.cos(t))))):
        c = selection.smoothness_curve(deg(15), deg(tm), betas, R, weight=w_)
        sel.append(dict(theta_max=tm, weight=name, beta_over_true=betas / bc, loss=c, strictly_decreasing=bool(np.all(np.diff(c) < 0)),
                        rim_depth_bias=float(np.sqrt(qm / bc) - 1), predicted=float(1 / np.sqrt(np.sin(deg(tm))) - 1)))
out["selection"] = sel
fa = []
for mu in (1e-4, 1e-3, 1e-2, 1e-1):
    t, h = selection.exact_free_albedo_depth(deg(15), deg(60), mu)
    u = hj.ghost_axisymmetric([deg(15), deg(60)], deg(60), hj.q_cyl(deg(60), R) / 2, R) / hj.v_cyl(np.array([deg(15), deg(60)]), R)
    fa.append(dict(mu=mu, log_shape_bias=float(h[0]), maximal_ghost=float(0.5 * np.log(u[1] / u[0]))))
out["free_albedo_limit"] = fa
save(out, "phase1", "exp1a.json")
