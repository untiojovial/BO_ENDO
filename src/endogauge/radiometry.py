"""Near-field Lambertian irradiance with point sources rigidly attached to the camera."""
from __future__ import annotations

import numpy as np
from scipy.special import eval_gegenbauer


def irradiance(X, n, led, rho=1.0, gain=1.0):
    """I = gain * rho * <n, l - X> / |X - l|^3 (no clamping of shadows)."""
    d = np.asarray(led) - X
    return gain * rho * np.sum(n * d, -1) / np.linalg.norm(d, axis=-1) ** 3


def fused_irradiance(X, n, leds, weights=None, rho=1.0, gain=1.0):
    leds = np.atleast_2d(leds)
    w = np.full(len(leds), 1 / len(leds)) if weights is None else np.asarray(weights)
    return sum(wj * irradiance(X, n, l, rho, gain) for wj, l in zip(w, leds))


def multipole_term(k, u, n, led):
    """Degree-k homogeneous term of (c + n.e)/|u - e|^3, with c = -n.u."""
    led = np.asarray(led, float)
    r = np.linalg.norm(led)
    c = -np.sum(n * u, -1)
    if k == 0:
        return c
    if r == 0:
        return np.zeros_like(c)
    mu, ne = u @ led / r, n @ led / r
    return r**k * (c * eval_gegenbauer(k, 1.5, mu) + ne * eval_gegenbauer(k - 1, 1.5, mu))


def ring(K, delta, phase=0.0, z=0.0):
    a = phase + 2 * np.pi * np.arange(K) / K
    return np.stack([delta * np.cos(a), delta * np.sin(a), np.full(K, z)], -1)


def scale_sensitivity(X, n, leds, weights=None, h=1e-5):
    """d log I / d log(lambda) at lambda = 1 for the family lambda * X (exact form)."""
    leds = np.atleast_2d(leds)
    w = np.full(len(leds), 1 / len(leds)) if weights is None else np.asarray(weights)
    num = np.zeros(X.shape[:-1]); den = np.zeros(X.shape[:-1])
    for wj, l in zip(w, leds):
        D = l - X
        r2 = np.sum(D * D, -1)
        nd = np.sum(n * D, -1)
        f = nd / r2**1.5
        # derivative of f along X -> X + tX
        df = -np.sum(n * X, -1) / r2**1.5 + 3 * nd * np.sum(D * X, -1) / r2**2.5
        num += wj * df
        den += wj * f
    return num / den
