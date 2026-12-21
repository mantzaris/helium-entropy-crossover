"""Trace-order tests. Binary prefix comparisons and integer/rational TV extremizers."""

from phase4_core import *
from fractions import Fraction as F
from math import ceil, floor, gcd
from itertools import accumulate
from collections import Counter

Q = 10**16
MBOX = [("default", F(1, 2), F(3, 2)), ("wide", F(1, 5), F(6))]


def ints(x):
    z = [float(t).as_integer_ratio() for t in x]
    d = max(v for _, v in z)
    return sorted([a * (d // v) for a, v in z], reverse=True)


def prefix(p, q):
    a = ints(p)
    b = ints(q)
    sa, sb = sum(a), sum(b)
    assert len(a) == len(b) and sa * sb
    v = [u * sb - w * sa for u, w in zip(accumulate(a), accumulate(b))]
    assert v.pop() == 0
    signs = Counter((t > 0) - (t < 0) for t in v)
    mx = max(v)
    mn = min(v)
    den = sa * sb
    return dict(
        order="tie"
        if mx == mn == 0
        else "peak"
        if mn >= 0
        else "later"
        if mx <= 0
        else "cross",
        min_prefix=mn / den,
        max_prefix=mx / den,
        min_k=v.index(mn) + 1,
        max_k=v.index(mx) + 1,
        smallest_abs=min([abs(t) for t in v if t] or [0]) / den,
        negative=signs[-1],
        positive=signs[1],
        equal=signs[0],
        below14=sum(t * 10**14 < -den for t in v),
        below10=sum(t * 10**10 < -den for t in v),
    )


def rounded(x):
    # Integer largest remainders with exact binary numerator ratios, total Q.
    a = ints(x)
    s = sum(a)
    z = [divmod(t * Q, s) for t in a]
    v = [u for u, _ in z]
    for i in sorted(range(len(x)), key=lambda i: -z[i][1])[: Q - sum(v)]:
        v[i] += 1
    v.sort(reverse=True)
    error = F(sum(abs(i * Q - j * s) for i, j in zip(a, v)), 2 * s * Q)
    assert sum(v) == Q and error <= F(len(v), 2 * Q)
    return v, error


def flat(v, b):
    # Exact clipping and filling. Result represented by common total Q * scale.
    n = len(v)
    if not b:
        return v, 1
    if sum(max(z * n - Q, 0) for z in v) <= n * b:
        return [Q] * n, n

    def level(z):
        s = 0
        for j, t in enumerate(z, 1):
            s += t
            if j == n or s - b >= z[j] * j:
                return s - b, j

    a, i = level(v)
    c, j = level([-x for x in v[::-1]])
    v1 = [max(-c * i, min(x * i * j, a * j)) for x in v]
    assert (
        sum(v1) == Q * i * j
        and sum(abs(a * i * j - y) for a, y in zip(v, v1)) == 2 * b * i * j
    )
    return v1, i * j


def steep(v, b):
    u = v.copy()
    b = min(Q - u[0], b)
    u[0] += b
    for i in range(len(u) - 1, 0, -1):
        if b == 0:
            break
        r = min(u[i], b)
        u[i] -= r
        b -= r
    assert sum(u) == Q
    return u


def areas(p, q, d):
    # A change in the slope of C at a probability knot equals its multiplicity.
    k = Counter(p)
    k.subtract(q)
    x = 0
    y = 0
    s = k.get(0, 0)
    plus = 0
    minus = 0
    negative_len = 0
    positive_len = 0
    for t in sorted(u for u, w in k.items() if u and w):
        h = t - x
        z = y + s * h
        if min(y, z) >= 0:
            plus += (y + z) * h
            if y + z:
                positive_len += h
        elif max(y, z) <= 0:
            minus -= (y + z) * h
            negative_len += h
        else:
            a, b = max(y, z), -min(y, z)
            plus += F(a * a, abs(s))
            minus += F(b * b, abs(s))
            positive_len += F(a, abs(s))
            negative_len += F(b, abs(s))
        x = t
        y = z
        s += k[t]
    assert y == s == 0
    assert plus - minus == sum(z * z for z in p) - sum(z * z for z in q)
    return (
        F(plus, 2 * d * d),
        F(minus, 2 * d * d),
        F(positive_len, d),
        F(negative_len, d),
    )


def extremal(v, w, b, c):
    f, m = flat(v, b)
    return areas(f, [t * m for t in steep(w, c)], Q * m)


def limits(A, m, L):
    plus, minus, pos, neg = A
    price = m * plus - L * minus
    # Place the remaining curvature in the zero set if possible.
    sharp = neg <= (1 - m) / (L - m) <= 1 - pos
    return price, sharp


def radii(tv_a, tv_b, mult, d1, d2, slack=F(1, 10**10), inside=False):
    def r(x, d):
        val = F(str(x)) * F(str(mult)) / 100
        return max(
            0, floor((val - d - slack) * Q) if inside else ceil((val + d + slack) * Q)
        )

    return r(tv_a, d1), r(tv_b, d2)


def looser(p, q, b, c):
    # Independent dimension-free envelope, always valid even with unknown trailing support.
    # C_p' >= (C_p-b)+. C_q' <= C_q+c up to qmax+c and zero after it.
    def pos(x, u):
        x = np.sort(np.array(x, dtype=np.longdouble))
        j = x.searchsorted(u, side="right")
        s = np.r_[np.cumsum(x[::-1])[::-1], np.longdouble(0)]
        return np.maximum(s[j] - (len(x) - j) * u, 0)

    u = np.unique(np.r_[0.0, p, q, q.max() + c, 1.0]).astype(np.longdouble)
    A = pos(p, u)
    B = pos(q, u)
    x = A - b
    w = u[1:] - u[:-1]
    k = (x[:-1] > 0) & (x[1:] < 0)
    if k.any():
        u = np.unique(np.r_[u, u[:-1][k] + w[k] * x[:-1][k] / (x[:-1][k] - x[1:][k])])
    y = np.maximum(pos(p, u) - b, 0) - pos(q, u)
    w = np.diff(u)
    left = y[:-1].copy()
    right = y[1:].copy()
    active = u[:-1] < q.max() + c
    left[active] -= c
    right[active] -= c
    z = (left + right) * w / 2
    cross = left * right < 0
    posarea = z[(left >= 0) & (right >= 0)].sum() + np.sum(
        w[cross]
        * np.maximum(left[cross], right[cross]) ** 2
        / (2 * abs(left[cross] - right[cross]))
    )
    return float(posarea), float(posarea - z.sum())


def trace(p, q, m, L, b, c):
    a, da = rounded(p)
    u, du = rounded(q)
    return limits(
        extremal(a, u, ceil((F(str(b)) + da) * Q), ceil((F(str(c)) + du) * Q)), m, L
    )


def run(bench=False):
    sc = scores().set_index(["P", "method", "t"])
    z = data(P, "peaks").sort_values(["P", "method", "ordinal"])
    base = []
    bounds = []
    sens = []
    t0 = time.perf_counter()
    if bench:
        z = z.query("P==1500")
    for r in z.itertuples():
        p, t, u = r.P, r.peak, r.next_t
        arr = np.load(SCR / f"p{p}.npy", mmap_mode="r")
        x, y = [np.array(arr[j - 10]) for j in [t, u]]
        pre, post = [sc.loc[(p, r.method, j)] for j in [t, u]]
        common = dict(
            P=p,
            method=r.method,
            peak=t,
            next_t=u,
            selected=r.selected,
            ordinal=r.ordinal,
        )
        for mask in ["raw", "cut"]:
            a, b = (x, y) if mask == "raw" else (cut(x), cut(y))
            d, e = tv(a, x), tv(b, y)
            v, dv = rounded(a)
            w, dw = rounded(b)
            drift = 0
            drift2 = 0
            if p == 250:
                f = path(r.method)["forward"]
                drift = abs(f[t - 10].sum() - 1) / 2
                drift2 = abs(f[u - 10].sum() - 1) / 2
            pert = F(str(d)) + dv + F(str(drift))
            pert2 = F(str(e)) + dw + F(str(drift2))
            noerr = areas(v, w, Q)
            row = dict(
                **common,
                mask=mask,
                **prefix(a, b),
                lost_a=d,
                lost_b=e,
                normalization_a=drift,
                normalization_b=drift2,
                round_a=float(dv),
                round_b=float(dw),
                tv_a=pre.native_TV_pct / 100,
                tv_b=post.native_TV_pct / 100,
                pure_default=float(limits(noerr, F(1, 2), F(3, 2))[0]),
                pure_wide=float(limits(noerr, F(1, 5), F(6))[0]),
            )
            base.append(row)
            for factor in [1, 1.25, 1.5, 2]:
                ba, bb = radii(
                    pre.native_TV_pct, post.native_TV_pct, factor, pert, pert2
                )
                A = extremal(v, w, ba, bb)
                inner = extremal(
                    v,
                    w,
                    *radii(
                        pre.native_TV_pct,
                        post.native_TV_pct,
                        factor,
                        pert,
                        pert2,
                        inside=True,
                    ),
                )
                ca, cb = looser(a, b, ba / Q, bb / Q)
                for label, m, L in MBOX:
                    lower, sharp = limits(A, m, L)
                    witness, attained = limits(inner, m, L)
                    ex = (
                        min(inner[0] - inner[1], witness)
                        if attained
                        else inner[0] - inner[1]
                    )
                    coarse = ca * float(m) - cb * float(L)
                    assert coarse <= float(lower) + 1e-13
                    bounds.append(
                        dict(
                            **common,
                            mask=mask,
                            mult=factor,
                            box=label,
                            budget_a=ba / Q,
                            budget_b=bb / Q,
                            positive_area=float(A[0]),
                            negative_area=float(A[1]),
                            negative_length=float(A[3]),
                            positive_length=float(A[2]),
                            lower=float(lower),
                            exact_sign=int(lower > 0) - int(lower < 0),
                            sharp_relaxed=int(sharp),
                            protected=int(lower > F(1, 10**12)),
                            witness=float(ex),
                            negative_example=int(ex < -F(1, 10**12)),
                            simple_lower=coarse,
                            quadratic=float(inner[0] - inner[1]),
                        )
                    )
            if r.selected and mask == "raw":
                for slack in [0, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4]:
                    a0 = extremal(
                        v,
                        w,
                        *radii(
                            pre.native_TV_pct,
                            post.native_TV_pct,
                            1,
                            pert,
                            pert2,
                            slack=F(str(slack)),
                        ),
                    )
                    sens.append(
                        dict(
                            **common,
                            slack=slack,
                            lower=float(limits(a0, F(1, 2), F(3, 2))[0]),
                        )
                    )
    print(
        "pairs, seconds, projected seconds",
        len(z),
        time.perf_counter() - t0,
        (time.perf_counter() - t0) * len(data(P, "peaks")) / len(z),
    )
    if bench:
        return
    df = save(M, "majorization", base)
    B = save(M, "bounds", bounds)
    save(M, "slack", sens)
    print(df.query("mask=='raw' and P!=250 and selected==1").order.value_counts())
    stats = []
    for (mask, mult, box), a in B.groupby(["mask", "mult", "box"]):
        for sel, b in [
            ("highest", a.query("P!=250 and selected==1")),
            ("all", a.query("P!=250")),
            ("fine", a.query("P==250 and selected==1")),
        ]:
            for key, col in [
                ("total", None),
                ("method", "method"),
                ("pressure", "P"),
                ("peak", "peak"),
            ]:
                for level, sub in [("all", b)] if col is None else b.groupby(col):
                    u = sub.groupby(["P", "peak"]).protected
                    f = sub.protected == 1
                    stats.append(
                        dict(
                            mask=mask,
                            mult=mult,
                            box=box,
                            subset=sel,
                            group=key,
                            value=level,
                            rows=len(sub),
                            protected=f.sum(),
                            negative=sub.negative_example.sum(),
                            undecided=len(sub) - f.sum() - sub.negative_example.sum(),
                            sharp=sub.sharp_relaxed.sum(),
                            simple_positive=(sub.simple_lower > 1e-12).sum(),
                            unique_pairs=u.ngroups,
                            any_method=u.max().sum(),
                            every_method=u.min().sum(),
                            pressures=sub.P.nunique(),
                            pressures_any=sub[f].P.nunique(),
                            smallest_positive=sub[f].lower.min(),
                        )
                    )
    print(
        save(M, "bound_counts", stats)
        .query("mask=='raw' and subset=='highest' and group=='total'")
        .to_string(index=False)
    )


if __name__ == "__main__":
    run("--bench" in sys.argv)
