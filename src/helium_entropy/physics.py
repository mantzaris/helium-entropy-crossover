"""Isotropic one-branch Bose integrals. q in inverse angstroms, E/kB in K."""

from functools import lru_cache
from types import SimpleNamespace
import numpy as np
from scipy.interpolate import PchipInterpolator, CubicHermiteSpline
from scipy.special import entr, ndtr
from scipy.sparse import csr_matrix
from .sources import curve

KB = 1.380649e-23
HB = 6.62607015e-34 / (2 * np.pi)
C = 1e30 / (2 * np.pi**2)
R = HB**2 * 1e20 / (3 * KB)


@lru_cache(None)
def gauss(n):
    return np.polynomial.legendre.leggauss(n)


def split(q, y):
    m = np.where((q >= 0.8) & (q <= 1.5))[0]
    i = m[y[m].argmax()]
    j = i + 1 + y[i + 1 :].argmin()
    return i, j


def params(q, y, k=3):
    _, j = split(q, y)
    z = (q > 0) & (q <= 0.10000001)
    b = q[z] @ y[z] / (q[z] @ q[z])
    sl = slice(j - k, j + k + 1)
    a, v, d = np.polyfit(q[sl] - q[j], y[sl], 2)
    r = q[j] - v / (2 * a)
    if a <= 0 or not q[j - k] < r < q[j + k]:
        raise ValueError("no resolved well")
    return dict(b=b, a=a, qr=r, gap=d - v * v / (4 * a))


def model(P, t, split_id="development", change="base"):
    q, y = curve(P, 35 if change == "frozen" else t, split_id)
    i, j = split(q, y)
    cut = q[i]
    weight = 1.0
    if change.startswith("gap"):
        shift = float(change[3:])
        z = np.clip((abs(q - q[j]) - 0.05) / 0.2, 0, 1)
        y2 = y + shift * (1 - z**3 * (10 - 15 * z + 6 * z * z))
        if np.any(np.sign(np.diff(y)) != np.sign(np.diff(y2))):
            raise ValueError("extra extremum")
        y = y2
    if change.startswith("wt"):
        weight = float(change[2:])
    if change.startswith("low"):
        if change == "lowfixed":
            ref = curve(P, 35, split_id)
            cut = q[split(*ref)[0]]
        elif change != "low":
            cut = q[i + int(change[3:])]
        weight = 0.0
    return q, y, cut, weight


def window(edges, width=1 / 16, overlap=0.5):
    if not width:
        return csr_matrix(np.eye(len(edges) - 1))
    step = width * (1 - overlap)
    starts = np.arange(-round(width / step) + 1, int(np.ceil(edges[-1] / step))) * step
    lo, hi = edges[:-1], edges[1:]
    a = np.searchsorted(starts, lo - width, "right")
    b = np.searchsorted(starts, hi, "left")
    col = np.repeat(np.arange(len(lo)), b - a)
    row = np.arange(len(col)) + np.repeat(a - np.r_[0, np.cumsum(b - a)[:-1]], b - a)
    v = (
        np.minimum(hi[col], starts[row] + width) - np.maximum(lo[col], starts[row])
    ) / np.diff(edges)[col]
    return csr_matrix(
        (v / np.bincount(col, v)[col], (row, col)), shape=(len(starts), len(lo))
    )


def geometry(q, y, edges, kind, cut):
    x = q
    if kind == "linear":
        fn = lambda x: np.interp(x, q, y)
    else:
        fn = PchipInterpolator(q, y)
        if kind == "quad":
            fit = params(q, y)
            j = split(q, y)[1]
            v = fn.derivative()(q)
            y = y.copy()
            s = slice(j - 2, j + 3)
            y[s] = fit["gap"] + fit["a"] * (q[s] - fit["qr"]) ** 2
            v[s] = 2 * fit["a"] * (q[s] - fit["qr"])
            fn = CubicHermiteSpline(q, y, v)
        x = np.unique(np.r_[q, fn.derivative().roots(extrapolate=False)])
        x = x[np.isfinite(x)]
        y = fn(x)
    a, b = y[:-1], y[1:]
    start = np.searchsorted(edges, np.minimum(a, b), side="right")
    size = np.maximum(0, np.searchsorted(edges, np.maximum(a, b)) - start)
    i = np.repeat(np.arange(len(size)), size)
    e = edges[
        np.arange(len(i)) + np.repeat(start - np.r_[0, np.cumsum(size)[:-1]], size)
    ]
    lo = x[i]
    hi = x[i + 1]
    if kind == "linear":
        new = lo + (hi - lo) * (e - a[i]) / (b[i] - a[i])
    else:
        for _ in range(46):
            mid = (lo + hi) / 2
            right = (fn(mid) < e) == (b[i] > a[i])
            lo = np.where(right, mid, lo)
            hi = np.where(right, hi, mid)
        new = (lo + hi) / 2
    z = np.unique(np.r_[x, new, cut])
    z = z[(z >= q[0]) & (z <= q[-1])]
    return z[:-1], z[1:], fn


def integrate(
    q,
    y,
    T,
    cut,
    weight=1.0,
    width=4,
    phase=0,
    kind="linear",
    order=32,
    direct=False,
    sigma=0.0,
    details=False,
):
    w = width / 256
    end = max(27.75, np.ceil(y.max() / w) * w)
    edges = np.r_[0, np.arange(w * (1 - phase % 1), end + w * 0.999999, w)]
    if edges[-1] < y.max() - 1e-10:
        edges = np.r_[edges, edges[-1] + w]
    if direct:
        edges = np.array([0.0, end + 1])
    a, b, fn = geometry(q, y, edges, kind, cut)
    x, g = gauss(order)
    mid = (a + b) / 2
    half = (b - a) / 2
    high = mid >= cut
    Q = mid[:, None] + half[:, None] * x
    E = fn(Q)
    u = E / T
    mult = C * np.where(high, weight, 1.0)
    m = mult[:, None] * half[:, None] * g * Q**2
    n = np.exp(-u) / (-np.expm1(-u))
    cnt = m * n
    response = R / T * cnt * Q**2 * (1 + n)
    D0 = mult * (b - a) * (a * a + a * b + b * b) / 3
    A0 = mult * (b - a) * (a**4 + a**3 * b + a * a * b * b + a * b**3 + b**4) / 5
    counts = cnt.sum(1)
    N = counts.sum()
    rho = response.sum()
    if N <= 0 or not np.isfinite(N):
        raise ValueError("zero or invalid count")
    idx = np.clip(np.searchsorted(edges, fn(mid), "right") - 1, 0, len(edges) - 2)
    bins = lambda v: np.bincount(idx, v, minlength=len(edges) - 1)
    D = bins(D0)
    A = bins(A0)
    low = bins(counts * (~high))
    hi = bins(counts * high)
    p = (low + hi) / N
    mb = bins((m * np.exp(-u)).sum(1))
    z = SimpleNamespace(
        T=T,
        edges=edges,
        E=(edges[:-1] + edges[1:]) / 2,
        D=D,
        A=A,
        p=p,
        lo=low,
        hi=hi,
        N=N,
        rho=rho,
        fr=hi.sum() / N,
        rr=response[high].sum() / rho,
        s=KB * np.sum(m * (u * n - np.log(-np.expm1(-u)))),
        cv=KB * np.sum(cnt * u * u * (1 + n)),
        energy=KB * np.sum(cnt * E),
        mb_tv=0.5 * abs(mb / mb.sum() - p).sum(),
        mb_ratio=mb.sum() / N,
        mb_rho=R / T * np.sum(m * np.exp(-u) * Q**2),
        maxon=[np.sum(cnt * (abs(Q - cut) <= r)) / N for r in [0.1, 0.15, 0.2]],
    )
    if sigma:
        # Integrate the Gaussian conditional CDF at each quadrature point, retaining tails.
        flat = E.ravel()
        idx0 = np.searchsorted(edges, flat)
        low = np.maximum(0, idx0 - int(np.ceil(9 * sigma / w)) - 2)
        upper = np.minimum(len(edges), idx0 + int(np.ceil(9 * sigma / w)) + 2)
        z.blurred = np.zeros((3, len(edges) + 1))
        for j in range(0, len(flat), 3000):
            sl = slice(j, j + 3000)
            jj = np.arange(len(flat))[sl]
            M = max(upper[sl] - low[sl])
            ii = low[sl, None] + np.arange(M)
            ii = np.minimum(ii, len(edges) - 1)
            c = ndtr((edges[ii] - flat[sl, None]) / sigma)
            pr = np.diff(c, prepend=0.0, append=1.0, axis=1)
            dest = np.minimum(low[sl, None] + np.arange(M + 1), len(edges))
            for k, vec in enumerate((cnt * (~high[:, None]), cnt * high[:, None], m)):
                z.blurred[k] += np.bincount(
                    dest.ravel(),
                    (pr * vec.ravel()[jj, None]).ravel(),
                    minlength=len(edges) + 1,
                )
        np.testing.assert_allclose(
            z.blurred.sum(1), [z.lo.sum(), z.hi.sum(), D.sum()], rtol=1e-11
        )
    if details:
        bar = np.divide(N * p, D, out=np.zeros_like(D), where=D > 0)
        meanQ = np.divide(A, D, out=np.zeros_like(D), where=D > 0)
        diff = n - bar[idx, None]
        z.var = R / T * meanQ * bins((m * diff**2).sum(1))
        z.cov = (
            R
            / T
            * bins(
                (m * (Q**2 - meanQ[idx, None]) * diff * (1 + n + bar[idx, None])).sum(1)
            )
        )
        z.truerho = bins(response.sum(1))
        z.sectorR = 0.0
        for side in [high, ~high]:
            d = bins(D0 * side)
            occ = np.divide(bins(counts * side), d, out=np.zeros_like(d), where=d > 0)
            z.sectorR += R / T * (bins(A0 * side) @ (occ * (1 + occ)))
    return z


def state(P, t, w=4, split_id="development", change="base", **kw):
    q, y, cut, weight = model(P, t, split_id, change)
    return integrate(q, y, t / 100, cut, weight, w, **kw)


def entropy(p):
    a = p[p > 0]
    return dict(
        H1=entr(a).sum(),
        Hinf=-np.log(a.max()),
        **{
            "H" + str(x).replace(".", "_"): np.log(np.sum(a**x)) / (1 - x)
            for x in (0.5, 1.5, 2, 3, 5, 10)
        },
    )


def response(z, r):
    n = np.divide(z.N * r, z.D, out=np.zeros_like(z.D), where=z.D > 0)
    return R / z.T * z.A * n * (1 + n)
