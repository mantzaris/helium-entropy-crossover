"""Post-screen sharp PCHIP check. Integrate on the cubic itself, retaining atoms."""

from witness5 import examples, data, WORK, save, W, CFG, rule
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, minimize_scalar
from multiprocessing import Pool
import pandas as pd
import numpy as np
import os


def clipped(q, e, f, x, w, n, side=1):
    low, high = np.minimum(e[:-1], e[1:]), np.maximum(e[:-1], e[1:])
    x = np.atleast_1d(x)
    spans = []
    for start in range(0, len(x), 160):
        v = x[start : start + 160, None]
        atom = (low == high) & (
            ((low > v) & (low - w <= v)) if side > 0 else ((low >= v) & (low - w < v))
        )
        i, j = np.where(atom | ((high > v) & (low - w < v) & (high > low)))
        spans.append((i + start, j))
    a, b = map(np.concatenate, zip(*spans))
    s = low[b]
    z = high[b]
    dx = np.diff(q)[b]
    rise = e[b + 1] > e[b]

    def inverse(t):
        d = np.where((t <= s) == rise, 0.0, dx)
        ix = (s < t) & (t < z)
        k = b[ix]
        goal = t[ix]
        if len(k):
            if len(k) < 16:
                d[ix] = [
                    brentq(
                        lambda h: ((c[0] * h + c[1]) * h + c[2]) * h + (c[3] - y),
                        0,
                        hmax,
                        xtol=2e-16,
                    )
                    if (((c[0] * hmax + c[1]) * hmax + c[2]) * hmax + c[3] - y)
                    * (c[3] - y)
                    < 0
                    else (
                        0
                        if abs(c[3] - y)
                        < abs(((c[0] * hmax + c[1]) * hmax + c[2]) * hmax + (c[3] - y))
                        else hmax
                    )
                    for c, hmax, y in zip(f.c[:, k].T, dx[ix], goal)
                ]
            else:
                A, B, C, D = f.c[:, k]
                l = np.zeros_like(A)
                r = dx[ix].copy()
                for _ in range(48):
                    h = (l + r) * 0.5
                    left = ((((A * h + B) * h + C) * h + (D - goal)) < 0) == rise[ix]
                    l = np.where(left, h, l)
                    r = np.where(left, r, h)
                d[ix] = (l + r) * 0.5
        return d

    left = inverse(x[a])
    right = inverse(x[a] + w)
    left[s == z] = 0
    right[s == z] = dx[s == z]
    t, g = rule(n)
    h = q[b, None] + left[:, None] + (right - left)[:, None] * t
    weights = h**2 * (abs(right - left)[:, None] * g)
    energy = f(h)

    def area(T):
        return np.bincount(
            a, weights=(weights / np.expm1(energy / T)).sum(1), minlength=len(x)
        )

    return area


def band(q, e, f, j, w, n, sub):
    l, h = CFG["bands_K"][j]
    events = np.unique(np.clip(np.r_[l, h - w, e, e - w], l, h - w))
    t = (1 - np.cos(np.arange(sub) * np.pi / sub)) / 2
    x = np.unique(
        np.r_[(events[:-1, None] + np.diff(events)[:, None] * t).ravel(), events[-1]]
    )
    flats = e[:-1][np.diff(e) == 0]
    lim = np.unique(np.r_[flats, flats - w])
    lim = lim[(lim > l) & (lim <= h - w)]
    mass = clipped(q, e, f, x, w, n)
    prev = clipped(q, e, f, lim, w, n, -1) if len(lim) else None

    def peak(T):
        z = mass(T)
        k = np.argmax(z)
        top = (z[k], x[k], "grid")
        if prev is not None:
            v = prev(T)
            i = np.argmax(v)
            top = max(top, (v[i], lim[i], "left"))
        # Interior candidates and contact values remain distinct.
        loc = 1 + np.flatnonzero(
            (z[1:-1] >= 0.997 * top[0]) & (z[1:-1] >= z[2:]) & (z[1:-1] >= z[:-2])
        )
        for i in loc:
            if x[i + 1] - x[i - 1] < 1e-13:
                continue
            # Center the scalar variable to avoid relative termination at 8.6 K.
            h = minimize_scalar(
                lambda u: -clipped(q, e, f, x[i] + u, w, n)(T)[0],
                method="bounded",
                bounds=(x[i - 1] - x[i], x[i + 1] - x[i]),
                options=dict(xatol=2e-13),
            )
            top = max(top, (-h.fun, x[i] + h.x, "refine"))
        return top

    return peak


def crossing(q, e, n, sub, w=W):
    f = PchipInterpolator(q, e)
    low, high = [band(q, e, f, j, w, n, sub) for j in range(2)]

    def ratio(t):
        return np.log(high(t)[0] / low(t)[0])

    l, r = CFG["root_K"]
    fl, fr = ratio(l), ratio(r)
    assert fl < 0 < fr
    t = brentq(ratio, l, r, xtol=2e-13)
    a, b = low(t), high(t)
    return dict(
        root=t,
        fl=fl,
        fr=fr,
        residual=np.log(b[0] / a[0]),
        lo=a[1] + w / 2,
        lo_kind=a[2],
        hi=b[1] + w / 2,
        hi_kind=b[2],
        fleft=ratio(t - 2e-10),
        fright=ratio(t + 2e-10),
    )


def job(args):
    name, q, p, m = args
    out = []
    for n, k in [(10, 8), (16, 24)]:
        a, b = [crossing(q, y, n, k) for y in [p, m]]
        out.append(
            dict(
                pair=name,
                n=n,
                sub=k,
                d0=1e3 * (a["root"] - b["root"]),
                **{
                    s + "_" + key: v
                    for s, d in [("plus", a), ("minus", b)]
                    for key, v in d.items()
                },
            )
        )
    return out


if __name__ == "__main__":
    q = data()[0]
    with Pool(int(os.getenv("P5_WORKERS", "3"))) as pool:
        rows = pool.map(
            job,
            [
                (name, q, p, m)
                for name, (p, m, tag) in examples().items()
                if tag == "native"
            ],
        )
    z = save("PHYS-P5_curved", [v for r in rows for v in r])
    print(z.pivot(index="pair", columns="sub", values="d0"))
    # Independent dense-chord check for the small PCHIP case. The complete bands
    # are searched again, with extra density near both candidate peaks.
    import spectral

    p, m, _ = examples()["native_turn"]
    u = z.query('pair=="native_turn" and sub==24').iloc[0]
    vals = []
    for fine in [48, 192, 768]:
        roots = []
        for tag, y in [("plus", p), ("minus", m)]:
            d = np.minimum(abs(y - u[tag + "_lo"]), abs(y - u[tag + "_hi"]))
            counts = np.where(np.minimum(d[1:], d[:-1]) < 0.07, fine, 12)
            i = np.repeat(np.arange(len(counts)), counts)
            j = np.arange(len(i)) - (counts.cumsum() - counts)[i]
            xx = np.r_[q[i] + np.diff(q)[i] * (j / counts[i]), q[-1]]
            yy = PchipInterpolator(q, y)(xx)
            yy[np.r_[j == 0, True]] = y
            a = spectral.crossing(xx, yy, n=9, ref=2)
            roots.append(a["root"])
        vals.append(
            dict(
                refinement=fine,
                plus=roots[0],
                minus=roots[1],
                d0=1e3 * (roots[0] - roots[1]),
                sum_error_mK=sum(
                    1e3 * abs(t - u[k + "_root"])
                    for t, k in zip(roots, ("plus", "minus"))
                ),
            )
        )
    print(save("PHYS-P5_cubic_compare", vals))
