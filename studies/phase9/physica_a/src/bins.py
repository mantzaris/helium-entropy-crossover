"""Independent integration of radial Bose masses. Energies in K."""

import numpy as np
from scipy.interpolate import PchipInterpolator, CubicHermiteSpline
from scipy.special import xlogy, ndtr
from scipy.signal import fftconvolve
from functools import lru_cache
import json
from pathlib import Path

cfg = json.loads(
    (Path(__file__).resolve().parents[1] / "configs/design.json").read_text()
)
seven = np.array(cfg["orders"], float)
orders = np.r_[1:4.01:0.125, 4.5:8.1:0.5, 10, 12, 16, 24, 32, 50, 100, np.inf]
temp = np.arange(35, 121) / 100


def score(p, a):
    m = p.max(axis=-1)
    if a == 1:
        return -xlogy(p, p).sum(-1)
    if np.isinf(a):
        return -np.log(m)
    return (a * np.log(m) + np.log(((p / m[..., None]) ** a).sum(-1))) / (1 - a)


def norm(p):
    return p / p.sum(-1, keepdims=True)


def interpolant(q, y, kind):
    if kind == "linear":
        return lambda z: np.interp(z, q, y), q
    f = PchipInterpolator(q, y)
    if kind == "quad":
        i = np.argmin(np.where((q > 1.6) & (q < 2.2), y, np.inf))
        # least squares in centered momentum, replace five values and slopes
        sl = slice(i - 3, i + 4)
        c = np.polynomial.Polynomial.fit(q[sl], y[sl], 2)
        s = slice(i - 2, i + 3)
        z = y.copy()
        v = f(q, 1)
        z[s] = c(q[s])
        v[s] = c.deriv()(q[s])
        f = CubicHermiteSpline(q, z, v)
    extra = f.derivative().roots(extrapolate=False)
    return f, np.unique(np.r_[q, extra[np.isfinite(extra)]])


@lru_cache(None)
def rule(n):
    return np.polynomial.legendre.leggauss(n)


def radial(q, y, kind, h, n=6):
    f, x = interpolant(q, y, kind)
    # Invert whole monotone arms at uniform boundaries by bracketed bisection.
    d = np.sign(np.diff(f(x)))
    turns = np.r_[0, 1 + np.where(d[:-1] != d[1:])[0], len(x) - 1]
    extra = []
    for start, end in zip(turns, turns[1:]):
        a, b = x[start], x[end]
        l, r = sorted([f(a), f(b)])
        target = np.arange(np.floor(l / h) + 1, np.ceil(r / h)) * h
        if not len(target):
            continue
        if f(a) > f(b):
            a, b = b, a
        for _ in range(46):
            m = (a + b) / 2
            sel = f(m) < target
            a, b = np.where(sel, m, a), np.where(sel, b, m)
        extra.append((a + b) / 2)
    z = np.unique(np.concatenate([x] + extra))
    z = z[np.r_[True, np.diff(z) > 1e-14]]
    m = (z[:-1] + z[1:]) / 2
    r = np.diff(z) / 2
    u, g = rule(n)
    k = m[:, None] + r[:, None] * u
    return f(k), g * r[:, None] * k**2, np.floor(f(m) / h).astype(int)


def counts(geom, T):
    E, W, i = geom
    return np.bincount(i, (W / np.expm1(E / T)).sum(1))


def group(b, w, ph):
    k = (np.arange(len(b)) + w * ph // 4) // w
    return np.bincount(k, b)


def blurry(b, h, sig, w, ph=0):
    n = int(np.ceil(9 * sig / h))
    f = np.diff(ndtr((np.arange(-n, n + 2) - 0.5) * h / sig))
    z = fftconvolve(b, f)
    return np.bincount(
        (np.arange(len(z)) - n + w * ph // 4) // w + (n + w - 1) // w, np.maximum(z, 0)
    )


def peakinfo(t, y):
    i = y.argmax()
    loc = np.flatnonzero((y >= np.r_[-np.inf, y[:-1]]) & (y >= np.r_[y[1:], -np.inf]))
    rivals = loc[loc != i]
    best = rivals[np.argmax(y[rivals])] if len(rivals) else None
    gap = y[i] - np.partition(y, -2)[-2]
    return dict(
        peak=t[i],
        value=y[i],
        gap=gap,
        ties=int((y[i] - y <= cfg["tie_nat"]).sum()),
        near=int(gap < cfg["near_nat"]),
        boundary=int(i in (0, len(t) - 1)),
        maxima=len(loc),
        rival=t[best] if best is not None else None,
        rival_gap=y[i] - y[best] if best is not None else None,
    )
