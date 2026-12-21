"""Independent maximization in q. No imports from past crossover implementations."""

from lab import *
from scipy.special import ndtr, expit
from scipy.sparse import csr_matrix


def direct(q, e, x, w, n, side=1):
    # All windows in x are evaluated by clipping each contributing q interval.
    a, b = e[:-1], e[1:]
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    z, h = rule(n)
    x = np.atleast_1d(x)
    spans = []
    for k in range(0, len(x), 160):
        l = x[k : k + 160, None]
        # Compare the atom to the *translated contact* to avoid adding w twice.
        intersects = (lo < l + w) & (hi > l) & (lo < hi)
        atom = ((lo > l) & (lo - w <= l) if side == 1 else (lo >= l) & (lo - w < l)) & (
            lo == hi
        )
        u, j = np.where(intersects | atom)
        spans.append((u + k, j))
    i, j = map(np.concatenate, zip(*spans))
    d = b[j] - a[j]
    s = np.where(d == 0, 1, d)
    left = np.clip((x[i] - a[j]) / s, 0, 1)
    right = np.clip((x[i] + w - a[j]) / s, 0, 1)
    left[d == 0], right[d == 0] = 0, 1
    t = left[:, None] + (right - left)[:, None] * z
    dq = np.diff(q)[j]
    Q = q[j, None] + dq[:, None] * t
    E = a[j, None] + d[:, None] * t
    weights = (dq * abs(right - left))[:, None] * h * Q**2

    def integrate(T):
        return np.bincount(
            i, weights=(weights / np.expm1(E / T)).sum(axis=1), minlength=len(x)
        )

    return integrate


def densities(q, e, a, b):
    # Density at a+u(b-a) is a quadratic in u on each open contact interval.
    m = (a + b) * 0.5
    i, j = np.where(
        (np.minimum(e[:-1], e[1:]) < m[:, None])
        & (m[:, None] < np.maximum(e[:-1], e[1:]))
    )
    slope = np.diff(q)[j] / np.diff(e)[j]
    l = q[j] + slope * (a[i] - e[j])
    d = slope * (b[i] - a[i])
    return np.stack(
        [
            np.bincount(i, abs(slope) * v, minlength=len(m))
            for v in (l * l, 2 * l * d, d * d)
        ]
    )


def pol(p, z):
    return p[0] + z * (p[1] + p[2] * z)


def extrema(p, q, beta, T0):
    """Isolate zeros of P + Q exp(-beta u) recursively by Rolle, 0 < u < 1.
    T0 contains exp(-left/T). Floating point root isolation, not an interval proof.
    """
    stack = []
    for k in range(4):
        stack.append((p, q))
        p = np.array([p[1], 2 * p[2], 0.0])
        q = np.array([q[1], 2 * q[2], 0.0]) - beta * q
    q = stack[-1][1]
    pts = (
        []
        if not q.any()
        else sorted(
            x.real for x in np.roots(q[::-1]) if abs(x.imag) < 1e-10 and 0 < x.real < 1
        )
    )
    for p, q in stack[2::-1]:

        def f(z):
            return pol(p, z) + pol(q, z) * T0 * np.exp(-beta * z)

        new = []
        for l, r in zip([0.0] + pts, pts + [1.0]):
            v = f(l)
            if l and abs(v) <= 1e-12 * (abs(p).sum() + abs(q).sum()):
                new.append(l)
            if v * f(r) < 0:
                new.append(brentq(f, l, r, xtol=1e-13))
        pts = sorted(set(new))
    return pts


def leaders(loc, val, kinds):
    order = np.argsort(-val, kind="stable")
    j = order[0]
    # Distinct center, ignoring duplicated left and right representations.
    keep = order[abs(loc[order] - loc[j]) > 1e-8]
    alt = keep[0] if len(keep) else j
    return dict(
        mass=val[j],
        center=loc[j],
        kind=kinds[j],
        second=loc[alt],
        gap=1 - val[alt] / val[j] if len(keep) else np.nan,
        ties=int(np.sum(abs(val[keep] / val[j] - 1) < 1e-10)) + 1,
        candidates=len(order),
        near=int(np.sum(val[keep] / val[j] > 1 - 1e-5)),
    )


class Contacts:
    def __init__(self, q, e, band, w, n):
        self.q, self.e, self.w, self.n = q, e, w, n
        a, b = band
        x = np.unique(np.clip(np.r_[a, b - w, e, e - w], a, b - w))
        self.x = x
        flat = e[:-1][np.diff(e) == 0]
        y = np.unique(np.r_[flat, flat - w])
        self.lim = y[(a < y) & (y <= b - w)]
        self.fixed = direct(q, e, x, w, n)
        self.limit = (
            direct(q, e, self.lim, w, n, -1)
            if len(self.lim)
            else lambda T: np.array([])
        )
        self.a = x[:-1]
        self.d = np.diff(x)
        self.l = densities(q, e, x[:-1], x[1:])
        self.h = densities(q, e, x[:-1] + w, x[1:] + w)

    def best(self, t, full=False):
        x = self.x
        H = self.h
        L = self.l
        p = H - L * np.exp(self.w / t)
        q = L - H
        c = np.exp(-self.a / t)
        b = self.d / t

        def score(u, k):
            return pol(p[:, k], u) + c[k] * np.exp(-b[k] * u) * pol(q[:, k], u)

        # Bernstein enclosures of each edge density, combined with monotone
        # Bose factors, rule out all strictly one-sign derivatives.
        def bounds(P):
            coef = np.array([P[0], P[0] + P[1] / 2, P.sum(0)])
            return coef.min(0), coef.max(0)

        l, u = bounds(L)
        h, v = bounds(H)
        J = np.expm1(self.a / t)
        K = np.expm1((self.a + self.d) / t)
        possible = (h * J <= u * np.expm1((self.a + self.d + self.w) / t)) & (
            v * K >= l * np.expm1((self.a + self.w) / t)
        )
        ids = np.where(possible & (self.d > 1e-13) & (u + v > 0))[0]
        stationary = []
        if full:
            for k in ids:
                stationary.extend(
                    self.a[k] + self.d[k] * z
                    for z in extrema(p[:, k], q[:, k], b[k], c[k])
                )
        else:
            z = np.linspace(0, 1, 7)
            vals = score(z[:, None], ids)
            for j, k in zip(*np.where((vals[:-1] >= 0) & (vals[1:] < 0))):
                k = ids[k]
                r = brentq(score, z[j], z[j + 1], args=(k,), xtol=1e-12)
                stationary.append(self.a[k] + r * self.d[k])
        y = np.array(stationary)
        v = direct(self.q, self.e, y, self.w, self.n)(t) if len(y) else []
        loc = np.r_[x, self.lim, y] + self.w / 2
        val = np.r_[self.fixed(t), self.limit(t), v]
        kinds = ["edge"] * len(x) + ["left"] * len(self.lim) + ["stationary"] * len(v)
        return leaders(loc, val, kinds)


class Smooth:
    """Find extrema from a sparse, unbinned derivative scan and scalar zeros."""

    def __init__(self, q, e, band, w, s, n, ref, kernel="normal", interp=None):
        self.w = w
        self.s = s
        self.kernel = kernel
        self.a, self.b = band[0] + w / 2, band[1] - w / 2
        self.half = (11 if kernel == "normal" else 24) * s + w / 2
        _, en, wt = nodes(q, e, n, min(0.12, 2.5 * s / ref), interp)
        ix = np.argsort(en)
        cut = (en[ix] >= self.a - self.half) & (en[ix] <= self.b + self.half)
        self.u = en[ix[cut]]
        self.v = wt[ix[cut]]
        delta = min(s / 2, 0.012) / ref
        self.grid = x = np.linspace(
            self.a, self.b, int(np.ceil((self.b - self.a) / delta)) + 1
        )
        lo = np.searchsorted(self.u, x - self.half)
        hi = np.searchsorted(self.u, x + self.half)
        ptr = np.r_[0, np.cumsum(hi - lo)]
        j = np.repeat(lo - ptr[:-1], hi - lo) + np.arange(ptr[-1])
        arg = np.repeat(x, hi - lo) - self.u[j]
        self.matrix = csr_matrix(
            (self.density(arg), j, ptr), shape=(len(x), len(self.u))
        )

    def density(self, d):
        a = (d + self.w / 2) / self.s
        b = (d - self.w / 2) / self.s
        if self.kernel == "normal":
            return np.exp(-a * a / 2) - np.exp(-b * b / 2)
        k = np.pi / np.sqrt(3)
        return expit(k * a) * expit(-k * a) - expit(k * b) * expit(-k * b)

    def best(self, t, full=False):
        weights = self.v / np.expm1(self.u / t)
        sign = self.matrix @ weights

        def at(x, deriv=True):
            l, r = np.searchsorted(self.u, [x - self.half, x + self.half])
            d = x - self.u[l:r]
            if deriv:
                return weights[l:r] @ self.density(d)
            # Use symmetry to avoid cancellation in the upper tail.
            z = -abs(d)
            a = (z + self.w / 2) / self.s
            b = (z - self.w / 2) / self.s
            f = (
                ndtr(a) - ndtr(b)
                if self.kernel == "normal"
                else expit(np.pi / np.sqrt(3) * a) - expit(np.pi / np.sqrt(3) * b)
            )
            return weights[l:r] @ f

        ids = np.where((sign[:-1] >= 0) & (sign[1:] < 0))[0]
        loc = [self.a, self.b]
        for k in ids:
            a, b = self.grid[k : k + 2]
            if at(a) * at(b) <= 0:
                loc.append(brentq(at, a, b, xtol=2e-13))
            else:
                loc.append(
                    minimize_scalar(
                        lambda x: -at(x, False), bounds=(a, b), method="bounded"
                    ).x
                )
        return leaders(
            np.array(loc),
            np.array([at(x, False) for x in loc]),
            ["boundary"] * 2 + ["stationary"] * len(ids),
        )


def root(q, e, sigma, w=W, n=12, ref=1, kernel="normal", full=True, interp=None):
    s = sigma * 0.001
    bands = [
        Smooth(q, e, b, w, s, n, ref, kernel, interp)
        if sigma
        else Contacts(q, e, b, w, n)
        for b in CFG["bands_K"]
    ]

    def ratio(t, details=False):
        l, h = [b.best(t, details) for b in bands]
        f = np.log(h["mass"] / l["mass"])
        return (f, l, h) if details else f

    a, b = CFG["root_K"]
    lo, hi = ratio(a), ratio(b)
    result = dict(fl=lo, fr=hi, root=np.nan)
    if not lo <= 0 <= hi:
        return result
    r = brentq(ratio, a, b, xtol=7e-14)
    f, l, h = ratio(r, full) if full else ratio(r, True)
    if abs(f) > 1e-10:
        r = brentq(lambda x: ratio(x, True)[0], a, b, xtol=7e-14)
        f, l, h = ratio(r, True)
    eps = 2e-10
    result.update(
        root=r,
        ratio=f,
        left=r - eps,
        right=r + eps,
        fleft=ratio(r - eps),
        fright=ratio(r + eps),
    )
    for label, item in [("low", l), ("high", h)]:
        for key, v in item.items():
            result[label + "_" + key] = v
    return result
