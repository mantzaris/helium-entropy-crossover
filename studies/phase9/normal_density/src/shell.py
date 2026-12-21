"""Independent integration after inversion and comparison by Jacobian pullback."""

from pathlib import Path
import hashlib, json
import numpy as np
from scipy.interpolate import PchipInterpolator, CubicSpline, PPoly
from scipy.special import roots_legendre
from math import pi

cfg = json.loads(
    (Path(__file__).resolve().parents[1] / "configs/design.json").read_text()
)
kb = 1.380649e-23
hb = 6.62607015e-34 / (2 * pi)
conv = 1.602176634e-22 / kb
T = np.array(cfg["temperatures"])


def read(m=False):
    p = Path(".external/public/anc") / (
        "DispersionAllPressures.txt" if m else "DispersionP0allRange.txt"
    )
    assert (
        hashlib.sha256(p.read_bytes()).hexdigest()
        == cfg["measured" if m else "composite"]
    )
    a = np.genfromtxt(
        p,
        encoding="utf16" if m else "latin1",
        skip_header=3 if m else 2,
        delimiter="\t",
        usecols=(1, 2, 3) if m else (0, 1),
    )
    a = a[np.isfinite(a).all(1)]
    a[:, 1:] *= conv
    assert len(a) == (1010 if m else 1727) and np.all(np.diff(a[:, 0]) > 0)
    return a.T


def field(kind="linear"):
    k, e = read()
    assert k[0] == e[0] == 0 and k[-1] == 3.6
    if kind == "linear":
        return PPoly(np.stack([np.diff(e) / np.diff(k), e[:-1]]), k)
    return (PchipInterpolator if kind == "pchip" else CubicSpline)(k, e)


class Map:
    def __init__(
        self, f, s, band=cfg["band"], n=3, segment=cfg["segment"], pins=(), power=2
    ):
        self.f = f
        self.s = s
        self.L, self.R = segment
        self.n = n
        a, b = band
        assert min(f(self.L), f(self.R)) > b and 0 < self.L < self.R
        self.knots = np.unique(np.r_[a, b, [v for v in pins if a < v < b]])
        self.power = power
        self.width = b - a

    def bump(self, e, der=0):
        j = np.clip(self.knots.searchsorted(e) - 1, 0, len(self.knots) - 2)
        h = np.diff(self.knots)[j]
        u = np.clip((e - self.knots[j]) / h, 0, 1)
        v = 4 * u * (1 - u)
        n = self.n
        scale = (h / self.width) ** self.power
        if der == 0:
            return scale * v**n
        if der == 1:
            return scale * n * v ** (n - 1) * 4 * (1 - 2 * u) / h
        return (
            scale * n * v ** (n - 2) * ((n - 1) * 16 * (1 - 2 * u) ** 2 - 8 * v) / h**2
        )

    def B(self, k, der=0):
        return np.where((k >= self.L) & (k <= self.R), self.bump(self.f(k), der), 0.0)

    def K(self, k):
        b = self.s * self.B(k)
        return np.where(b == 0, k, np.cbrt(k**3 + b))

    def inverse(self, K):
        j = (K > self.L) & (K < self.R)
        lo = np.full(j.sum(), self.L)
        hi = np.full(j.sum(), self.R)
        for i in range(52):
            k = (lo + hi) / 2
            sel = self.K(k) < K[j]
            lo[sel] = k[sel]
            hi[~sel] = k[~sel]
        q = K.copy()
        q[j] = (lo + hi) / 2
        return q

    def cuts(self):
        # Split at each extremum and every preimage of a support boundary.
        f = self.f
        a = f.derivative().roots(extrapolate=False)
        z = np.unique(np.r_[self.L, self.R, f.x, a[np.isfinite(a)]])
        y = f(z)
        extra = []
        for v in self.knots:
            i = np.where((y[:-1] - v) * (y[1:] - v) < 0)[0]
            i = i[(z[i] >= self.L) & (z[i + 1] <= self.R)]
            lo = z[i]
            hi = z[i + 1]
            for _ in range(47):
                mid = (lo + hi) / 2
                sel = (f(mid) < v) == (y[i] < v)
                lo, hi = np.where(sel, mid, lo), np.where(sel, hi, mid)
            extra.extend((lo + hi) / 2)
        z = np.unique(np.r_[z, extra])
        return z[np.r_[True, np.diff(z) > 1e-13]]

    def margin(self):
        f = self.f
        z = np.unique(np.r_[self.L, self.R, f.x[(f.x > self.L) & (f.x < self.R)]])
        if f.c.shape[0] > 2:
            roots = f.derivative(2).roots(extrapolate=False)
            z = np.r_[z, roots[(roots > self.L) & (roots < self.R)]]
        d = max(np.max(abs(f(z, 1))), np.max(abs(f(np.nextafter(z, -np.inf), 1))))
        v = 1 / np.sqrt(2 * self.n - 1)
        dh = (
            4
            * self.n
            * v
            * (1 - v * v) ** (self.n - 1)
            * np.max(
                (np.diff(self.knots) / self.width) ** self.power / np.diff(self.knots)
            )
        )
        # lower bound for d(K^3)/d(k^3), including both one-sided slopes
        return 1 - abs(self.s) * dh * d / (3 * self.L**2)


def thermal(k, e, w, T=T):
    t = np.atleast_1d(T)[:, None]
    y = e / t
    v = np.exp(-y) / np.expm1(-y) ** 2
    heat = kb * 1e30 / (2 * pi**2) * ((y * y * v) @ w)
    rho = hb**2 * 1e50 / (6 * pi**2 * kb) * ((v / t) @ (k * k * w))
    return np.stack([heat, rho], axis=-1)


def integrate(m, n, back=False, T=T):
    assert m.margin() > 0
    z = m.cuts()
    if not back:
        z = m.K(z)
    assert np.min(np.diff(z)) > 0
    u, g = roots_legendre(n)
    k = (z[:-1, None] + np.diff(z)[:, None] * (1 + u) / 2).ravel()
    w = (np.diff(z)[:, None] * g / 2).ravel()
    if back:
        W = k * k + m.s / 3 * m.B(k, 1) * m.f(k, 1)
        return thermal(m.K(k), m.f(k), w * W, T)
    return thermal(k, m.f(m.inverse(k)), w * k**2, T)
