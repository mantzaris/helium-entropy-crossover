from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from phase3_common import *

BASE, OUT, CFG = start("physics")
from baseline import grid, split, KB, C, HB
from scipy.interpolate import PchipInterpolator, CubicSpline
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr
from scipy.signal import fftconvolve
from numpy.polynomial.legendre import leggauss
from math import pi

Tobs = np.arange(35, 86) / 100
bands = ((0, 5), (7, 10))


@lru_cache(None)
def rules(n):
    x, w = leggauss(n)
    return (x + 1) / 2, w / 2


def quadrature(q, e, n=8, step=1, kind="linear"):
    # Independent quadrature on each original cell, optionally subdivided by energy.
    r = np.maximum(1, np.ceil(abs(np.diff(e)) / step).astype(int))
    i = np.repeat(np.arange(len(r)), r)
    part = np.arange(len(i)) - np.repeat(np.cumsum(r) - r, r)
    x, w = rules(n)
    t = (part[:, None] + x) / r[i, None]
    y = q[i, None] + np.diff(q)[i, None] * t
    u = e[i, None] + np.diff(e)[i, None] * t if kind == "linear" else kind(y)
    v = y * y * (np.diff(q)[i] / r[i])[:, None] * w
    return y.ravel(), u.ravel(), v.ravel()


def thermal(q, e, T=Tobs, n=6, kind="linear"):
    Q, E, V = quadrature(q, e, n, 0.3, kind)
    ans = []
    for t in np.atleast_1d(T):
        x = E / t
        f = np.exp(-x) / (-np.expm1(-x)) ** 2
        ans.append(
            [
                np.sum(V * f * x * x) * C * KB * 27.578e-6,
                np.sum(V * Q * Q * f) * C * (HB * 1e10) ** 2 / (3 * KB * t),
            ]
        )
    return np.array(ans)


def compensated(q, e, amp, anchor=0.85, scale=0.06):
    i, j = split(q, e)
    g = np.where(q > q[i], (e - e[j]) / scale, 0)
    f = amp * scale * g * np.exp(-g)

    def value(a):
        return thermal(q, a, [anchor], 8)[0, 0]

    target = value(e)
    c = (
        brentq(lambda t: value(e + f * (1 - t * g)) / target - 1, -1, 4, xtol=1e-12)
        if amp
        else 0.0
    )
    y = e + f * (1 - c * g)
    assert np.all(np.sign(np.diff(y)) == np.sign(np.diff(e)))
    return y, c


def response(d, w, s, k):
    a, b = (d + w / 2) / s, (d - w / 2) / s
    if k == "Gaussian":
        return ndtr(a) - ndtr(b)
    if k == "Laplace":

        def cdf(z):
            return 0.5 + 0.5 * np.sign(z) * (-np.expm1(-np.sqrt(2) * abs(z)))

    if k == "skew":
        # Equal-mixture normals, common rms s, positive skew with weights 4:1.
        def cdf(z):
            return 0.8 * ndtr((z + 0.30) / 0.8) + 0.2 * ndtr((z - 1.20) / 0.8)

    if k == "logistic":
        from scipy.special import expit

        def cdf(z):
            return expit(pi * z / np.sqrt(3))

    return cdf(a) - cdf(b)


class Blur:
    def __init__(self, q, e, w, s, k="Gaussian", kind="linear", n=10, ref=1):
        _, E, V = quadrature(q, e, n, s * (1 if k == "Laplace" else 2.8) / ref, kind)
        ix = E.argsort()
        self.E = E[ix]
        self.V = V[ix]
        self.s, self.w, self.k = s, w, k
        self.dx = dx = min(s / 5, 0.003) / ref
        self.pad = pad = int(
            np.ceil((w / 2 + (25 if k in ("Laplace", "logistic") else 11) * s) / dx)
        )
        self.kernel = response(np.arange(-pad, pad + 1) * dx, w, s, k)
        self.x = np.arange(0, 10 + (pad + 3) * dx, dx)
        self.j = np.minimum((self.E / dx).astype(int), len(self.x) - 2)
        self.frac = np.clip(self.E / dx - self.j, 0, 1)

    def ratio(self, T):
        m = self.V / np.expm1(self.E / T)
        h = np.bincount(
            self.j, m * (1 - self.frac), minlength=len(self.x)
        ) + np.bincount(self.j + 1, m * self.frac, minlength=len(self.x))
        z = fftconvolve(h, self.kernel, mode="same")
        w, s, dx = self.w, self.s, self.dx

        def mass(x):
            l, r = np.searchsorted(self.E, [x - self.pad * dx, x + self.pad * dx])
            return m[l:r] @ response(x - self.E[l:r], w, s, self.k)

        peaks = []
        for l, r in bands:
            l += w / 2
            r -= w / 2
            lo, hi = np.searchsorted(self.x, [l, r])
            t = z[lo:hi]
            j = (
                np.flatnonzero(
                    (t >= np.r_[-np.inf, t[:-1]])
                    & (t >= np.r_[t[1:], -np.inf])
                    & (t > 0.94 * t.max())
                )
                + lo
            )
            opts = [(mass(l), l), (mass(r), r)]
            for p in self.x[j]:
                a = minimize_scalar(
                    lambda y: -mass(y),
                    bounds=(max(l, p - 3 * dx), min(r, p + 3 * dx)),
                    method="bounded",
                    options={"xatol": 2e-10},
                )
                opts.append((-a.fun, a.x))
            peaks.append(max(opts))
        self.peaks = peaks
        return np.log(peaks[1][0] / peaks[0][0])


class Sharp:
    """Push each chord separately to sorted energies and integrate all contact intervals.
    Use both simultaneous one-sided limits at atoms. No monotone branch decomposition."""

    def __init__(self, q, e, w, n=8, ref=1):
        self.w = w
        self.n = n
        self.q = q
        self.e = e
        # Refine between cell contacts for possible stationary maxima.
        arr = []
        for lo, hi in bands:
            a = np.unique(np.clip(np.r_[lo, hi - w, e, e - w], lo, hi - w))
            a = np.unique(np.r_[a, np.arange(lo, hi - w, 0.01 / ref)])
            if ref > 1:
                a = np.unique(np.r_[a, (a[:-1] + a[1:]) / 2])
            arr.append(a)
        self.N = len(arr[0])
        self.a = x = np.concatenate(arr)
        self.u = u = np.unique(np.r_[0, e[e <= 10], x, x + w])
        self.lo = np.searchsorted(u, x)
        self.hi = np.searchsorted(u, x + w)
        idx = np.flatnonzero((np.diff(e) != 0) & (np.minimum(e[1:], e[:-1]) < 10))
        l = np.searchsorted(u, np.minimum(e[idx], e[idx + 1]))
        h = np.searchsorted(u, np.maximum(e[idx], e[idx + 1])).clip(max=len(u) - 1)
        i = np.repeat(idx, h - l)
        self.b = (
            np.repeat(l, h - l)
            + np.arange(len(i))
            - np.repeat(np.cumsum(h - l) - (h - l), h - l)
        )
        b = self.b
        z, g = rules(n)
        self.evals = u[b, None] + np.diff(u)[b, None] * z
        slopes = np.diff(q)[i] / np.diff(e)[i]
        Q = q[i, None] + (self.evals - e[i, None]) * slopes[:, None]
        self.wvals = g * Q**2 * (np.diff(u)[b] * abs(slopes))[:, None]
        atom = (np.diff(e) == 0) & (e[:-1] <= 10)
        self.Ea = e[:-1][atom]
        self.Ma = np.diff(q**3)[atom] / 3
        self.hit = []
        for t in [x, x + w]:
            self.hit.append(
                [np.searchsorted(np.sort(self.Ea), t + sgn * 2e-13) for sgn in [-1, 1]]
            )
        self.ord = self.Ea.argsort()

    def direct(self, x, t):
        q, e = self.q, self.e
        a, b = e[:-1], e[1:]
        sel = (np.maximum(a, b) > x) & (np.minimum(a, b) <= x + self.w)
        a, b = a[sel], b[sel]
        m = b == a
        den = np.where(m, 1, b - a)
        p, r = np.clip(((x - a) / den, (x + self.w - a) / den), 0, 1)
        p[m] = 0
        r[m] = 1
        z, g = rules(self.n)
        f = p[:, None] + (r - p)[:, None] * z
        Q = q[:-1][sel, None] + np.diff(q)[sel, None] * f
        E = a[:, None] + (b - a)[:, None] * f
        return np.sum(
            (abs(r - p) * np.diff(q)[sel])[:, None] * Q**2 * g / np.expm1(E / t)
        )

    def ratio(self, T):
        mass = (self.wvals / np.expm1(self.evals / T)).sum(1)
        f = np.r_[0, np.cumsum(np.bincount(self.b, mass, minlength=len(self.u) - 1))]
        c = f[self.hi] - f[self.lo]
        aa = np.r_[0, np.cumsum((self.Ma / np.expm1(self.Ea / T))[self.ord])]
        val = np.maximum(
            c + aa[self.hit[1][1]] - aa[self.hit[0][1]],
            np.where(
                (self.a == 0) | (self.a == 7),
                -np.inf,
                c + aa[self.hit[1][0]] - aa[self.hit[0][0]],
            ),
        )
        peaks = []
        for seg in (slice(None, self.N), slice(self.N, None)):
            z, x = val[seg], self.a[seg]
            j = np.argmax(z)
            opts = [(z[j], x[j] + self.w / 2)]
            # Resolve broad acoustic maxima between contacts; sharp edge extrema
            # at knots are retained even when one-sided.
            for k in (
                np.flatnonzero(
                    (z[1:-1] >= z[2:]) & (z[1:-1] >= z[:-2]) & (z[1:-1] > 0.9999 * z[j])
                )
                + 1
            ):
                if x[k + 1] - x[k - 1] < 1e-10:
                    continue
                a = minimize_scalar(
                    lambda y: -self.direct(y, T),
                    bounds=(x[k - 1], x[k + 1]),
                    method="bounded",
                    options={"xatol": 1e-10},
                )
                opts.append((-a.fun, a.x + self.w / 2))
            peaks.append(max(opts))
        self.peaks = peaks
        return np.log(peaks[1][0] / peaks[0][0])


def crossing(q, e, w=1 / 64, s=0, k="Gaussian", kind="linear", n=10, ref=1):
    if not s and kind != "linear":
        # chordal refinement of smooth interpolants, separately checked
        g = np.arange(12 * ref) / (12 * ref)
        sub = np.r_[(q[:-1, None] + np.diff(q)[:, None] * g).ravel(), q[-1]]
        q, e = sub, kind(sub)
    a = Blur(q, e, w, s, k, kind, n, ref) if s else Sharp(q, e, w, n, ref)
    if a.ratio(0.35) > 0 or a.ratio(1.2) < 0:
        return dict(
            root=float("nan"), rate=float("nan"), low=float("nan"), high=float("nan")
        )
    t = brentq(a.ratio, 0.35, 1.2, xtol=2e-10)
    rate = (a.ratio(t + 2e-5) - a.ratio(t - 2e-5)) / 4e-5
    a.ratio(t)
    return dict(root=t, rate=rate, low=a.peaks[0][1], high=a.peaks[1][1])
