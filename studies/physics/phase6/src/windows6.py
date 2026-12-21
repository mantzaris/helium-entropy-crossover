"""Phase 6 window calculation. Chord push-forward, independent of earlier peak solvers."""

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.signal import fftconvolve, find_peaks
from scipy.special import ndtr, expit
from numpy.polynomial.legendre import leggauss
from b6source import CONF, P5, save, read
from functools import lru_cache
import json, math

W = 1 / 64


def pairs():
    from shell5 import classes, data

    q = data()[0]
    b, A = classes()["shell"]
    v = json.loads((P5 / "results/selected.json").read_text())
    r = json.loads((P5 / "results/robust.json").read_text())
    d = {k: np.array(v[k]["coeff"]) for k in ("shell_one", "shell_turn")}
    d["mixture"] = np.array(r["coeff"])
    assert (
        np.max(
            abs(
                d["mixture"]
                - r["one_weight"] * d["shell_one"]
                - r["turn_weight"] * d["shell_turn"]
            )
        )
        < 2e-16
    )
    for k, a in d.items():
        assert a.shape == (2, 11) and np.linalg.norm(a, ord=1, axis=1).max() < 1 + 1e-13
    return q, b, A, d


def response(z, kind, density=False):
    # Standardized displacement (observed minus true).
    if kind == "logistic":
        a = math.pi / math.sqrt(3)
        v = expit(z * a)
        return a * v * expit(-z * a) if density else v
    if kind == "Laplace":
        t = np.exp(-math.sqrt(2) * abs(z))
        return t / math.sqrt(2) if density else 0.5 + 0.5 * np.sign(z) * (1 - t)

    def nr(x):
        return np.exp(-0.5 * x * x) / math.sqrt(2 * math.pi) if density else ndtr(x)

    if kind == "Gaussian":
        return nr(z)
    assert kind in ["skew", "mirror"]
    sign = 1 if kind == "skew" else -1
    return sum(
        w * nr((z - sign * m) / 0.8) for w, m in zip([0.8, 0.2], [-0.3, 1.2])
    ) / (0.8 if density else 1)


def kernel(d, s, k, der=False):
    # Stable tails via CDF on the nearer side. Mirror the density for positive d.
    if der:
        return (
            response((d + W / 2) / s, k, True) - response((d - W / 2) / s, k, True)
        ) / s

    def diff(x, j):
        return response((x + W / 2) / s, j) - response((x - W / 2) / s, j)

    if k in ("skew", "mirror"):
        return np.where(
            d <= 0, diff(d, k), diff(-d, "mirror" if k == "skew" else "skew")
        )
    return diff(-np.abs(d), k)


class Push:
    def __init__(self, q, e, n):
        d = np.diff(e)
        flat = d == 0
        self.atom = e[:-1][flat]
        self.aw = np.diff(q**3)[flat] / 3
        self.a = np.minimum(e[:-1], e[1:])[~flat]
        self.b = np.maximum(e[:-1], e[1:])[~flat]
        self.q = q[:-1][~flat]
        self.e = e[:-1][~flat]
        self.inv = np.diff(q)[~flat] / d[~flat]
        z, w = leggauss(n)
        self.z = (z + 1) / 2
        self.w = w / 2
        self.n = n

    def density(self, x):
        # Evaluate at open-interval samples.
        i, j = np.where((self.a <= x[:, None]) & (self.b > x[:, None]))
        v = (self.q[j] + (x[i] - self.e[j]) * self.inv[j]) ** 2 * abs(self.inv[j])
        return np.bincount(i, weights=v, minlength=len(x))

    def grid(self, lo, hi, pan=None):
        i, j = np.where((self.b > lo[:, None]) & (self.a < hi[:, None]))
        a = np.maximum(lo[i], self.a[j])
        length = np.minimum(hi[i], self.b[j]) - a
        if pan is not None:
            n = np.maximum(1, np.ceil(length / pan)).astype(int)
            length /= n
            ix = np.repeat(np.arange(len(i)), n)
            a = a[ix] + length[ix] * (
                np.arange(len(ix)) - np.repeat(np.cumsum(n) - n, n)
            )
            length = length[ix]
            i = i[ix]
            j = j[ix]
        E = a[:, None] + length[:, None] * self.z
        g = self.q[j, None] + (E - self.e[j, None]) * self.inv[j, None]
        w = g * g * abs(self.inv[j, None]) * length[:, None] * self.w
        return np.repeat(i, self.n), E.ravel(), w.ravel()

    def sharp(self, left, side=1):
        i, E, v = self.grid(left, left + W)
        if len(self.atom):
            X = self.atom[None, :]
            z = left[:, None]
            a, b = np.where(
                ((z < X) & (z >= X - W)) if side == 1 else ((z <= X) & (z > X - W))
            )
            i = np.r_[i, a]
            E = np.r_[E, self.atom[b]]
            v = np.r_[v, self.aw[b]]
        return lambda T: np.bincount(
            i, weights=v / np.expm1(E / T), minlength=len(left)
        )

    def sharp_band(self, band, fine):
        a, b = band
        b -= W
        knot = np.r_[self.a, self.b, self.atom]
        x = np.unique(np.clip(np.r_[a, b, knot, knot - W], a, b))
        at = np.unique(np.r_[self.atom, self.atom - W])
        at = at[(at > a) & (at <= b)]
        fixed = self.sharp(x)
        lim = self.sharp(at, -1)
        # Test open pieces with edge densities. Also maximize the leading piece
        # without derivatives to check contacts against nearby smooth extrema.
        grid = x[:-1, None] + np.diff(x)[:, None] * np.linspace(
            1e-7, 1 - 1e-7, 9 if fine else 4
        )

        def density(u):
            return np.concatenate(
                [
                    self.density(v)
                    for v in np.array_split(u.ravel(), max(1, u.size // 300))
                ]
            ).reshape(u.shape)

        l = density(grid)
        r = density(grid + W)

        def best(T):
            def slope(z):
                h = np.array([z, z + W])
                t = self.density(h) / np.expm1(h / T)
                return t[1] - t[0]

            sign = r / np.expm1((grid + W) / T) - l / np.expm1(grid / T)
            k, j = np.where((sign[:, :-1] > 0) & (sign[:, 1:] <= 0))
            extra = []
            for i, v in zip(k, j):
                s, t = grid[i, v : v + 2]
                if s > 0 and slope(s) * slope(t) <= 0:
                    extra.append(brentq(slope, s, t, xtol=2e-14))
            c = fixed(T)
            j = np.argmax(c)
            for i in (j - 1, j):
                if 0 <= i < len(x) - 1:
                    res = minimize_scalar(
                        lambda u: -self.sharp(np.array([u]))(T)[0],
                        bounds=(x[i], x[i + 1]),
                        method="bounded",
                        options=dict(xatol=2e-13),
                    )
                    if -res.fun > c[j] * (1 + 1e-12):
                        extra.append(res.x)
            a = np.array(extra)
            return rank(
                np.r_[x, at, a] + W / 2,
                np.r_[c, lim(T), self.sharp(a)(T)],
                ["contact"] * len(x)
                + ["left_limit"] * len(at)
                + ["stationary"] * len(a),
            )

        return best

    def blur(self, band, s, kind, fine):
        a, b = band[0] + W / 2, band[1] - W / 2
        # Histogram used only to locate candidate neighborhoods. Integrals below
        # use continuous energies at both moving edges, including Laplace cusps.
        step = min(0.001, s / 11) / (3 if fine else 1)
        count = int(np.ceil((b - a) / step))
        step = (b - a) / count
        margin = 46 if kind in ("logistic", "Laplace") else 15
        pad = math.ceil((W / 2 + margin * s) / step)
        start = a - pad * step
        end = b + pad * step
        n = count + 1 + 2 * pad
        pan = min(0.05, s * (0.48 if fine else 0.85))
        _, en, we = self.grid(np.array([start]), np.array([end]), pan)
        sel = (self.atom > start) & (self.atom < end)
        en = np.r_[en, self.atom[sel]]
        we = np.r_[we, self.aw[sel]]
        i = np.argsort(en)
        en = en[i]
        we = we[i]
        u = (en - start) / step
        ix = np.clip(u.astype(int), 0, n - 2)
        p = u - ix
        profile = kernel(step * np.arange(-pad, pad + 1), s, kind)

        def best(T):
            ht = we / np.expm1(en / T)
            binmass = np.bincount(ix, weights=ht * (1 - p), minlength=n) + np.bincount(
                ix + 1, weights=ht * p, minlength=n
            )
            guess = fftconvolve(binmass, profile, mode="valid")
            maxima = find_peaks(guess)[0]

            def direct(c, der=False):
                if kind == "Laplace":
                    slices = np.array([start, c - W / 2, c + W / 2, end])
                    _, z, w = self.grid(slices[:-1], slices[1:], pan)
                    z = np.r_[z, self.atom]
                    w = np.r_[w, self.aw]
                    mass = w / np.expm1(z / T)
                else:
                    z, mass = en, ht
                return mass @ kernel(c - z, s, kind, der)

            loc = [a, b]
            values = [direct(a), direct(b)]
            for u in maxima:
                l = max(a, a + (u - 5) * step)
                r = min(b, a + (u + 5) * step)
                # Coarse binning can generate extra shoulders near the low peak.
                # Expand until stationary or an end of the band is reached.
                for _ in range(5):
                    if direct(l, True) >= 0 >= direct(r, True):
                        break
                    l, r = max(a, l - (r - l)), min(b, r + (r - l))
                if direct(l, True) > 0 > direct(r, True):
                    x = brentq(lambda x: direct(x, True), l, r, xtol=3e-14)
                else:
                    x = minimize_scalar(
                        lambda x: -direct(x),
                        bounds=(l, r),
                        method="bounded",
                        options={"xatol": 1e-13},
                    ).x
                loc.append(x)
                values.append(direct(x))
            assert max(values) > 0 and abs(guess.max() / max(values) - 1) < 0.015
            return rank(
                np.array(loc),
                np.array(values),
                ["boundary"] * 2 + ["interior"] * len(maxima),
            )

        return best


def rank(x, val, kind):
    i = val.argmax()
    sep = np.abs(x - x[i]) > 1e-7
    return dict(
        center=x[i],
        mass=val[i],
        kind=kind[i],
        trials=len(val),
        runner_gap=1 - val[sep].max() / val[i] if any(sep) else 1.0,
    )


def crossing(q, e, k, sigma, fine):
    tool = Push(q, e, 14 if fine else 8)
    bands = [
        tool.blur(b, sigma / 1000, k, fine) if sigma else tool.sharp_band(b, fine)
        for b in CONF["bands"]
    ]

    def ratio(T, full=False):
        l, h = [g(T) for g in bands]
        a = math.log(h["mass"] / l["mass"])
        return (a, l, h) if full else a

    l, h = CONF["bracket_K"]
    fl = ratio(l)
    fh = ratio(h)
    assert fl < 0 < fh
    t = brentq(ratio, l, h, xtol=1e-14)
    r, lo, hi = ratio(t, True)
    dt = 2e-10
    f, g = ratio(t - dt), ratio(t + dt)
    assert f < 0 < g and abs(r) < 5e-10
    return dict(
        T=t,
        left=fl,
        right=fh,
        residual=r,
        fminus=f,
        fplus=g,
        **{"low_" + j: v for j, v in lo.items()},
        **{"high_" + j: v for j, v in hi.items()},
    )


def run():
    q, b, A, d = pairs()
    rows = []
    shifts = []

    def measure(name, k, s):
        tt = []
        err = []
        for side, a in zip(["plus", "minus"], d[name]):
            z = b + A @ a
            chk = []
            for n in [0, 1]:
                v = crossing(q, z, k, s, n)
                chk.append(v["T"])
                rows.append(dict(pair=name, side=side, kernel=k, rms_mK=s, fine=n, **v))
            tt.append(chk[-1])
            err.append(max(2e-7, abs(chk[0] - chk[1]) * 1000))
        y = (tt[0] - tt[1]) * 1000
        shifts.append(
            dict(
                pair=name,
                kernel=k,
                rms_mK=s,
                plus=tt[0],
                minus=tt[1],
                delta_mK=y,
                err_plus=err[0],
                err_minus=err[1],
                error_mK=sum(err),
                resolved=abs(y) > sum(err),
            )
        )
        print(name, k, s, y, sum(err), flush=True)
        save("window_roots", rows)
        save("window_shifts", shifts)
        return y

    for name in ["mixture", "shell_one"]:
        for k in ["sharp", "Gaussian", "logistic"] + (
            ["skew", "mirror", "Laplace"] if name == "mixture" else []
        ):
            measure(name, k, 0 if k == "sharp" else 50)
    for s in [10, 15, 19.94890, 19.95890, 25, 35, 45]:
        measure("mixture", "Gaussian", s)
    a, b0 = 19.94890, 19.95890
    fa, fb = (next(r["delta_mK"] for r in shifts if r["rms_mK"] == s) for s in [a, b0])
    assert fa > 4e-7 and fb < -4e-7
    root = (a * fb - b0 * fa) / (fb - fa)
    fc = measure("mixture", "Gaussian", root)
    assert abs(fc) < 4e-7
    save(
        "zero_bracket",
        [dict(left=a, right=b0, sign_left=fa, sign_right=fb, secant=root, residual=fc)],
    )


if __name__ == "__main__":
    run()
