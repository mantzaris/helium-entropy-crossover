"""Cumulative branch masses and independent direct integration of a window."""

from forecast import *
from scipy.interpolate import PchipInterpolator, CubicHermiteSpline, PPoly
from scipy.signal import fftconvolve
from functools import lru_cache


@lru_cache(None)
def rule(n):
    return np.polynomial.legendre.leggauss(n)


class Spectrum:
    def __init__(self, q, e, kind="linear", cut=None, weight=1, boltz=False):
        self.kind = kind
        i, j = split(q, e)
        self.cut = q[i] if cut is None else cut
        self.weight = weight
        self.boltz = boltz
        self.fn = lambda x: np.interp(x, q, e)
        self.q0 = q.copy()
        self.e0 = e.copy()
        if kind != "linear":
            self.fn = PchipInterpolator(q, e)
            if kind == "joined":
                g = fit(q, e)
                y = e.copy()
                v = self.fn.derivative()(q)
                ix = abs(q - q[j]) <= 0.051
                y[ix] = g["gap"] + g["a"] * (q[ix] - g["qr"]) ** 2
                v[ix] = 2 * g["a"] * (q[ix] - g["qr"])
                self.fn = CubicHermiteSpline(q, y, v)
            roots = self.fn.derivative().roots(extrapolate=False)
            q = np.unique(np.r_[q, roots[np.isfinite(roots)]])
        q = np.unique(np.r_[q, self.cut])
        q = q[np.r_[True, np.diff(q) > 1e-11]]
        e = self.fn(q)
        self.q = q
        self.e = e
        # Split at every turning point, genuine flat piece and sector cut.
        signs = np.sign(np.diff(e))
        ids = np.unique(
            np.r_[
                0,
                np.where(np.diff(signs) != 0)[0] + 1,
                np.argmin(abs(q - self.cut)),
                len(q) - 1,
            ]
        )
        self.branches = []
        for l, r in zip(ids, ids[1:]):
            flip = e[l] > e[r]
            s = slice(l, r + 1)
            a, b = q[s], e[s]
            self.branches.append(
                (
                    a[::-1] if flip else a,
                    b[::-1] if flip else b,
                    flip,
                    q[l] >= self.cut - 1e-10,
                )
            )
        self.knots = np.unique(e)

    def inverse(self, a, b, x):
        if b[0] == b[-1]:
            return np.where(x >= b[0], a[-1], a[0])
        if self.kind == "linear":
            return np.interp(x, b, a)
        k = np.clip(np.searchsorted(b, x), 1, len(b) - 1)
        l = a[k - 1]
        r = a[k]
        for _ in range(42):
            t = (l + r) * 0.5
            up = self.fn(t) < x
            l = np.where(up, t, l)
            r = np.where(up, r, t)
        return np.where(x <= b[0], a[0], np.where(x >= b[-1], a[-1], (l + r) * 0.5))

    def quad(self, z, n):
        g, m = rule(n)
        dq = np.diff(z)
        Q = (z[:-1, None] + dq[:, None] * (g + 1) / 2).ravel()
        E = self.fn(Q)
        V = (
            (dq[:, None] * m / 2).ravel()
            * Q**2
            * np.where(Q >= self.cut, self.weight, 1)
        )
        return Q, E, V

    def occ(self, E, t):
        return np.exp(-E / t) if self.boltz else 1 / np.expm1(E / t)

    def direct(self, x, w, s, t, n=24, sector=-1, adaptive=False):
        z = [self.q]
        edges = x + np.array([-0.5, 0.5]) * w
        if s:
            edges = (edges[:, None] + s * np.arange(-12, 13, 2)).ravel()
        for a, b, flip, upper in self.branches:
            z.append(np.atleast_1d(self.inverse(a, b, edges)))
        z = np.unique(np.concatenate(z))
        z = z[np.r_[True, np.diff(z) > 2e-14]]
        mid = (z[1:] + z[:-1]) / 2
        pick = abs(self.fn(mid) - x) <= w / 2 + 12 * s + 1e-14
        if not s:
            edge_values = self.fn(mid)
            pick = (edge_values > x - w / 2) & (edge_values <= x + w / 2)
        if sector >= 0:
            pick &= (mid >= self.cut) == sector
        if adaptive:

            def f(y):
                E = self.fn(y)
                return (
                    y
                    * y
                    * self.occ(E, t)
                    * (self.weight if y >= self.cut else 1.0)
                    * (kernel(E - x, w, s) if s else 1.0)
                )

            return sum(
                quad(f, l, r, epsabs=1e-22, epsrel=3e-12)[0]
                for l, r in zip(z[:-1][pick], z[1:][pick])
            )
        if not pick.any():
            return 0.0
        g, m = rule(n)
        Q = (mid[pick, None] + np.diff(z)[pick, None] * g / 2).ravel()
        E = self.fn(Q)
        return np.sum(
            Q**2
            * self.occ(E, t)
            * np.where(Q >= self.cut, self.weight, 1)
            * (np.diff(z)[pick, None] * m / 2).ravel()
            * (kernel(E - x, w, s) if s else 1.0)
        )

    def prepare(self, t, n=16):
        # Gauss quadrature cumulative polynomial, one per monotone input cell.
        self.t = t
        q = self.q
        Q, E, V = self.quad(q, n)
        f = (self.occ(E, t) * V).reshape(-1, n)
        self.F = np.r_[0, np.cumsum(f.sum(axis=1))]
        # partial-cell integrals by direct Gauss rule, avoiding inferring new nodes
        self.n = n
        return self

    def primitive(self, y):
        i = np.clip(np.searchsorted(self.q, y) - 1, 0, len(self.q) - 2)
        g, m = rule(self.n)
        h = (y - self.q[i]) / 2
        Q = self.q[i, None] + h[:, None] * (g + 1)
        v = Q**2 * self.occ(np.maximum(self.fn(Q), 1e-100), self.t)
        return self.F[i] + h * (v @ m) * np.where(
            self.q[i] >= self.cut - 1.0e-10, self.weight, 1.0
        )

    def cdf(self, x, sector=-1):
        x = np.asarray(x).reshape(-1)
        s = np.zeros(len(x))
        for a, b, flip, upper in self.branches:
            if sector >= 0 and sector != upper:
                continue
            mask = x > b[0]
            if b[0] == b[-1]:
                mask = x >= b[0]
            if not mask.any():
                continue
            y = self.inverse(a, b, x[mask])
            s[mask] += (-1 if flip else 1) * (
                self.primitive(y) - self.primitive(a[:1])[0]
            )
        return s

    def convolution(self, x, w, s, n=16, pad=10):
        if not s:
            return self.sample(np.array([x]), w, 0)[0]
        cuts = np.unique(
            np.clip(
                np.r_[
                    (self.knots - x - w / 2) / s,
                    (self.knots - x + w / 2) / s,
                    np.arange(-pad, pad + 1),
                ],
                -pad,
                pad,
            )
        )
        g, m = rule(n)
        u = (g + 1) * np.pi / 2
        v = (cuts[:-1, None] + np.diff(cuts)[:, None] * (1 - np.cos(u)) / 2).ravel()
        a = (np.diff(cuts)[:, None] * np.pi / 4 * np.sin(u) * m).ravel()
        return np.dot(
            a * np.exp(-v * v / 2) / np.sqrt(2 * np.pi), self.sample(x + s * v, w, 0)
        )

    def sample(self, x, w, s, sector=-1, refine=1):
        if not s:
            return self.cdf(x + w / 2, sector) - self.cdf(x - w / 2, sector)
        # Convolve the sharp cumulative difference. Local refinement uses direct q.
        dx = min(s / 5, 0.004) / refine
        pad = int(np.ceil(10 * s / dx))
        grid = np.arange(min(x) - pad * dx, max(x) + (pad + 2) * dx, dx)
        vals = self.cdf(grid + w / 2, sector) - self.cdf(grid - w / 2, sector)
        W = np.exp(-0.5 * (np.arange(-pad, pad + 1) * dx / s) ** 2)
        W /= W.sum()
        return np.interp(x, grid, fftconvolve(vals, W, mode="same"))

    def peak(self, band, w, s, sector=-1, phase=None, refine=1):
        l, r = band
        lo = l + w / 2
        hi = r - w / 2
        if phase is not None:
            x = (
                np.arange(np.ceil(l / w + phase), np.floor(r / w + phase)) + 0.5 - phase
            ) * w
        else:
            dx = min(0.022, max(w / 2, s / 2, 0.003)) / refine
            x = np.r_[
                lo, hi, np.arange(lo, hi, dx), self.knots - w / 2, self.knots + w / 2
            ]
            # A true flat cell is an atom. With (left,right] the supremum
            # can be the one-sided limit at, rather than the value on, a contact.
            if not s:
                atoms = np.unique(self.e[:-1][np.diff(self.e) == 0])
                contacts = np.r_[atoms - w / 2, atoms + w / 2]
                delta = 64 * np.spacing(np.maximum(abs(contacts), 1.0))
                x = np.r_[x, contacts - delta, contacts + delta]
            x = np.unique(x[(x >= lo) & (x <= hi)])
        y = self.sample(x, w, s, sector, refine)
        ids = np.flatnonzero(
            (y >= np.r_[-np.inf, y[:-1]]) & (y >= np.r_[y[1:], -np.inf])
        )
        ids = ids[y[ids] >= y.max() * (0.84 if s else 0.995)]
        ids = ids[np.argsort(-y[ids])]
        if not len(ids):
            ids = [np.argmax(y)]
        # Vectorized exact contact search for sharp linear cells. In the low band,
        # q^2 n(E) is smooth between slope jumps. Refine every competitive lobe.
        candidates = []
        if not s:
            candidates.append((y.max(), x[y.argmax()]))
            if self.kind == "linear" and phase is not None:
                return candidates[0] + (1,)
        fun = lambda z: self.direct(z, w, s, self.t, self.n, sector)
        for i in ids:
            if phase is None:
                left = x[max(i - 1, 0)]
                right = x[min(i + 1, len(x) - 1)]
                if s:
                    left = max(lo, min(left, x[i] - s * 0.4))
                    right = min(hi, max(right, x[i] + s * 0.4))
                if right - left > 1e-10 and (s or self.kind != "linear" or band[0] < 5):
                    a = minimize_scalar(
                        lambda u: -fun(u),
                        bounds=(left, right),
                        method="bounded",
                        options={"xatol": 1e-10},
                    )
                    candidates.append((-a.fun, a.x))
            if s or self.kind != "linear":
                candidates.append((fun(x[i]), x[i]))
        m, z = max(candidates)
        ties = len(set(round(u, 7) for h, u in candidates if h >= m * (1 - 1e-9)))
        return m, z, ties


def fixtures2(out):
    rows = []
    for name in ("smooth", "cusp", "flat", "shifted"):
        q = np.linspace(0, 3, 301)
        e = np.minimum(20 * q, 8.5 + 36 * (q - 1.9) ** 2)
        if name == "cusp":
            e = np.minimum(20 * q, 8.5 + 12 * abs(q - 1.9))
        if name == "flat":
            e[abs(q - 1.9) < 0.015] = 8.5
        if name == "shifted":
            e = np.minimum(20 * q, 8.5 + 36 * (q - 1.904) ** 2)
        a = Spectrum(q, e, "pchip" if name == "smooth" else "linear").prepare(0.70, 24)
        for w in [2 / 256, 16 / 256]:
            for s in (0, 0.02):
                x = 8.5 + w * 0.4
                exact = a.direct(x, w, s, 0.70, 32, adaptive=True)
                direct = a.direct(x, w, s, 0.70, 16)
                sample = (
                    a.sample(np.array([x]), w, s, refine=4)[0]
                    if s
                    else a.sample(np.array([x]), w, s)[0]
                )
                rows.append(
                    dict(
                        case=name,
                        w=w,
                        s=s,
                        qerr=direct / exact - 1,
                        scan_err=sample / exact - 1,
                        energy_err=a.convolution(x, w, s) / exact - 1,
                    )
                )
    print("fixture errors", pd.DataFrame(rows)[["qerr", "energy_err"]].abs().max())
    assert max(abs(r["energy_err"]) for r in rows) < 1e-7
    csv(out / "integration_fixtures.csv", rows)
    return ["integration_fixtures.csv"]
