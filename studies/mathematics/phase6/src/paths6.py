"""Exact peak-location tests from independent ordered integer hinge arithmetic."""

from m6 import *
from functools import lru_cache
from collections import Counter, defaultdict
from itertools import accumulate
import math
import numpy as np

N = 1930
D = 10**16
RES = Q(1, 10**8)


def dyadic(x):
    rows = [float(z).as_integer_ratio() for z in x]
    den = max(b for a, b in rows)
    assert all(a >= 0 for a, b in rows)
    v = sorted([a * (den // b) for a, b in rows], reverse=True)
    assert sum(v) > 0
    return v, sum(v)


def order(a, b):
    p, sa = dyadic(a)
    q, sb = dyadic(b)
    v = [x * sb - y * sa for x, y in zip(accumulate(p), accumulate(q), strict=True)]
    assert v.pop() == 0
    return (
        "tie"
        if not any(v)
        else "peak"
        if min(v) >= 0
        else "later"
        if max(v) <= 0
        else "cross",
        min(v) / (sa * sb),
        max(v) / (sa * sb),
    )


def project(x):
    p, s = dyadic(x)
    v, r = zip(*(divmod(y * D, s) for y in p))
    diff = D - sum(v)
    out = list(v)
    for i in sorted(range(len(v)), key=r.__getitem__, reverse=True)[:diff]:
        out[i] += 1
    tv = Q(sum(abs(a * D - b * s) for a, b in zip(p, out)), 2 * s * D)
    out.sort(reverse=True)
    assert sum(out) == D and min(out) >= 0 and tv <= Q(len(x), 2 * D)
    return out, tv


def flatten(p, b):
    n = len(p)
    if sum(max(0, v * n - D) for v in p) <= b * n:
        return [D] * n, n * D
    for k, s in enumerate(accumulate(p), 1):
        if s - b >= k * p[k]:
            break
    for j, t in enumerate(accumulate(reversed(p)), 1):
        if t + b <= j * p[-j - 1]:
            break
    assert k + j <= n
    d = math.lcm(k, j)
    v = (
        [(s - b) * (d // k)] * k
        + [z * d for z in p[k : n - j]]
        + [(t + b) * (d // j)] * j
    )
    assert sorted(v, reverse=True) == v and sum(v) == D * d
    assert sum(abs(vv - pp * d) for vv, pp in zip(v, p)) == 2 * b * d
    return v, D * d


def concentrate(p, b):
    # Differentiate the clipped upper envelope of attainable prefixes.
    t = min(b, D - p[0])
    y = [p[0] + t]
    y.extend(p[1:])
    left = t
    for i in range(len(y) - 1, 0, -1):
        a = min(left, y[i])
        y[i] -= a
        left -= a
        if not left:
            break
    assert left == 0 and sum(y) == D and sum(abs(v - w) for v, w in zip(p, y)) == 2 * t
    return y, D


def radius(value, pct=100, outer=True, res=RES):
    v = Q(value) * pct / 10000 + (res if outer else -res)
    assert 0 <= v < 1
    return up(v.numerator * D, v.denominator) if outer else int(v * D)


def area(terms, return_trace=False):
    # Signed sum of hinge functions. Descend the full union of knots in exact
    # mass units. Only intervals crossing zero need rational divisions.
    scale = math.lcm(*(d for w, (p, d) in terms))
    counts = defaultdict(int)
    assert sum(w for w, p in terms) == 0
    for w, (p, d) in terms:
        k = scale // d
        for x in p:
            if x:
                counts[x * k] += w
    pos = neg = u = v = s = last = cur = 0
    xp = xn = Q(0)
    lp = ln = Q(0)
    last = scale
    trace = []
    for x in sorted(counts, reverse=True) + [0]:
        h = last - x
        y = cur + s * h
        if return_trace:
            trace.append((x / scale, y / scale))
        if y >= 0 and cur >= 0:
            pos += (cur + y) * h
            if cur + y > 0:
                u += h
        elif y <= 0 and cur <= 0:
            neg -= (cur + y) * h
            v += h
        else:
            a = max(cur, y)
            b = -min(cur, y)
            xp += Q(a * a, abs(s))
            xn += Q(b * b, abs(s))
            lp += Q(a, abs(s))
            ln += Q(b, abs(s))
        s += counts[x]
        last = x
        cur = y
    assert cur == 0
    div = 2 * scale * scale
    p = (pos + xp) / div
    n = (neg + xn) / div
    assert p - n == Q(
        sum(w * (scale // d) ** 2 * sum(t * t for t in z) for w, (z, d) in terms), div
    )
    if return_trace:
        return p, n, trace
    return p, n, (lp + u) / scale, (ln + v) / scale


def bound(p, q, wide=False):
    pos, neg, u, v = area([(1, p), (-1, q)])
    alpha = Q(4, 29) if wide else Q(1, 2)
    lo = (pos - 30 * neg) / 5 if wide else (pos - 3 * neg) / 2
    return lo, pos, neg, v <= alpha <= 1 - u


def rule(jumps):
    # The tuples specify the integrated step function without a free intercept.
    first = Q(3, 2) if len(jumps) == 2 else Q(1, 2)
    x = Q(0)
    value = first
    integral = Q(0)
    d0 = Q(0)
    pieces = []
    for end in list(jumps) + [25000]:
        z = Q(end, 100000)
        integral += value * (z - x)
        d0 += value * (z - x) * (1 - (x + z) / 2)
        pieces.append((str(x), str(z), str(value)))
        x = z
        value = 2 - value
    last = (1 - integral) * 4 / 3
    assert Q(1, 2) <= last <= Q(3, 2)
    d0 += last * (1 - x) ** 2 / 2
    pieces.append((str(x), "1", str(last)))
    return dict(
        pieces=pieces,
        tail=str(last),
        d0=str(d0),
        d1=str(d0 - 1),
        integral=str(integral + last * (1 - x)),
    )


def score(v, jumps):
    x, d = v
    assert d % 100000 == 0 and 4 * max(x) < d
    # Value of S minus d(0) for one fixed kappa.
    z = sum(a * a for a in x) * (3 if len(jumps) == 2 else 1)
    for i, t in enumerate(jumps):
        u = d * t // 100000
        change = 2 if (len(jumps) + i) % 2 else -2
        z += change * sum((a - u) ** 2 for a in x if a > u)
    return Q(-z, 4 * d * d)


def read_states():
    r = read(SRC / "scores_and_betas.csv")

    def key(l):
        return (
            round(float(l["P_atm"]) * 100),
            l["method"],
            round(float(l["T_K"]) * 100),
        )

    states = defaultdict(dict)
    old = {key(l): l for l in read(SRC / "original_survey/entropy_traces.csv")}
    assert len(old) == 1449
    for v in r:
        p, k, t = key(v)
        assert t not in states[p, k]
        ok = bool(int(v["accepted"]))
        assert all(
            bool(v[u]) == ok
            for u in ["score", "normalized", "native_TV_pct", "window_TV_pct"]
            + [k for k in v if k.startswith("beta_")]
        )
        if p != 250:
            z = old[p, k, t]
            assert v["accepted"] == z["accepted"]
            if ok:
                assert abs(Q(v["native_TV_pct"]) - Q(z["TV_pct"])) < Q(
                    1, 10**11
                ) and abs(Q(v["score"]) - Q(z["entropy"])) < Q(1, 10**13)
        states[p, k][t] = (Q(v["score"]), v["native_TV_pct"]) if ok else None
    assert len(states) == 66
    return states


def select(states):
    out = []
    rows = []
    for (p, m), q in sorted(states.items()):
        step = 1 if p == 250 else 5
        assert sorted(q) == list(range(10, 211 if p == 250 else 121, step))
        ok = {t: v for t, v in q.items() if v is not None}
        peaks = [
            t
            for t in ok
            if 30 <= t <= 110
            and all(z in ok and ok[z][0] < ok[t][0] for z in [t - step, t + step])
        ]
        peaks.sort(key=lambda t: -ok[t][0])
        if peaks:
            assert (
                sum(abs(ok[t][0] - ok[peaks[0]][0]) <= Q(1, 10**12) for t in peaks) == 1
            )
            if step == 5:
                assert ok[peaks[0]][0] == max(z[0] for z in ok.values())
        for i, t in enumerate(peaks):
            out.append((p, m, t, t + step, int(i == 0)))
        rows.append(
            dict(
                P=p,
                method=m,
                total=len(q),
                accepted=len(ok),
                missing=" ".join(str(t) for t in sorted(q) if not q[t]),
                local=len(peaks),
                chosen=peaks[0] if peaks else "",
                global_t=max(ok, key=lambda x: ok[x][0]),
            )
        )
    a = read(PHYS / "results/peaks.csv")
    assert set(out) == set(
        (int(r["P"]), r["method"], int(r["peak"]), int(r["next_t"]), int(r["selected"]))
        for r in a
    )
    save("selection", rows)
    return out


def cut(x):
    x = x / x.sum()
    y = x.copy()
    y[x < 1e-13] = 0
    return y / y.sum()


@lru_cache(None)
def targets(p):
    f = DATA / f"p{p}.npy"
    v = np.load(f, mmap_mode="r", allow_pickle=False)
    assert (
        v.shape == (201, N)
        and np.min(v) >= 0
        and np.max(abs(v.sum(axis=1) - 1)) < 1e-14
    )
    return v


@lru_cache(None)
def center(p, t, mask="raw"):
    a = targets(p)[t - 10]
    v = cut(a) if mask == "cut" else a
    z, eps = project(v)
    loss = Q(str(float(abs(a - v).sum() / 2)))
    assert eps + loss + Q(1, 10**10) + Q(1, 10**15) < RES
    return z, eps, loss


def local(states, peaks):
    rows = []
    earlier = {
        (int(r["P"]), r["method"], int(r["peak"]), r["mask"]): r
        for r in read(P4 / "results/majorization.csv")
    }
    old = {
        (int(r["P"]), r["method"], int(r["peak"]), r["mask"]): r
        for r in read(P4 / "results/bounds.csv")
        if r["mult"] == "1" and r["box"] == "default"
    }
    for p, k, t, u, sel in peaks:
        if p == 250:
            continue
        a, b = [targets(p)[j - 10] for j in [t, u]]
        for tag, x, y in [("raw", a, b), ("cut", cut(a), cut(b))]:
            order0, mn, mx = order(x, y)
            oid = (p, k, t, tag)
            assert order0 == earlier[oid]["order"]
            vals = []
            for temp in [t, u]:
                v, eps, delmass = center(p, temp, tag)
                r = states[p, k][temp][1]
                slack = eps + delmass + Q(1, 10**10)
                vals.append((v, r, slack))

            def calc(first, second, out):
                return bound(
                    flatten(first[0], radius(first[1], 100, out, first[2])),
                    concentrate(second[0], radius(second[1], 100, out, second[2])),
                )

            lo, A, B, sharp = calc(*vals, True)
            assert abs(float(lo) - float(old[oid]["lower"])) < 5e-13
            assert (lo > Q(1, 10**12)) == (old[oid]["protected"] == "1")
            il, a1, b1, s1 = calc(*vals, False)
            ih, a2, b2, s2 = calc(*vals[::-1], False)
            mn1 = min(il, a1 - b1) if s1 else a1 - b1
            mx1 = -min(ih, a2 - b2) if s2 else b2 - a2
            rows.append(
                dict(
                    P=p,
                    method=k,
                    peak=t,
                    next_t=u,
                    selected=sel,
                    mask=tag,
                    order=order0,
                    min_prefix=mn,
                    max_prefix=mx,
                    required=floor(lo),
                    inner_min=ceil(mn1),
                    inner_max=floor(mx1),
                    forced=lo > Q(1, 10**12),
                    both=mn1 < 0 < mx1,
                    delta=float(lo) - float(old[oid]["lower"]),
                )
            )
    save("next_pairs", rows)
    return rows


def direct(states, peaks):
    rows = []
    old = {
        (r["method"], r["box"]): r
        for r in read(P4 / "results/actual_forward_order.csv")
        if r["selected"] == "1"
    }
    for p, k, t, u, sel in peaks:
        if p != 250 or not sel:
            continue
        folder = (
            "occupation_chebyshev_minimum_variation"
            if k == "chebyshev"
            else "occupation_minimum_variation_full"
        )
        src = np.load(
            ARC / folder / "paths" / f"w00625_zero_{k}.npz", allow_pickle=False
        )
        a = src["forward"]
        ok = src["available"].astype(bool)
        assert a.shape == (201, 1776)
        err = []
        for i, v in enumerate(a):
            assert bool(states[p, k][i + 10]) == ok[i]
            if not ok[i]:
                continue
            h = cut(targets(250)[i, :1776])
            err.append(abs(abs(h - v).sum() / 2 - float(states[p, k][i + 10][1]) / 100))
        assert max(err) < 1e-10
        X, Y = a[t - 10], a[u - 10]
        aa, bb = dyadic(X), dyadic(Y)
        P, N, _, _ = area([(1, aa), (-1, bb)])
        for tag, v in [("default", (P - 3 * N) / 2), ("wide", (P - 30 * N) / 5)]:
            assert v > 0 and abs(float(v) - float(old[k, tag]["lower"])) < 2e-12
            rows.append(
                dict(
                    method=k,
                    peak=t,
                    next_t=u,
                    box=tag,
                    n=int(sum(ok)),
                    max_native_difference=max(err),
                    order=order(X, Y)[0],
                    lower=floor(v),
                    exact=str(v),
                )
            )
    assert len(rows) == 6
    save("fine_pairs", rows)


rules = {"common": (250, 1400), "separate": (725,), "separate90": (705,)}


def whole(states, peaks):
    rows = []
    tests = []
    proof = []
    conflicts = []
    traces = []
    totals = []
    census = []
    old = {
        (int(r["P"]), r["method"]): r
        for r in read(PHYS / "results/paired.csv")
        if r["grid"] == "reported" and r["selected"] == "1" and int(r["P"]) != 250
    }
    assert len(old) == 61
    for p, t in sorted({(p, t) for p, k in states if p != 250 for t in states[p, k]}):
        x = targets(p)[t - 10]
        z, eps, _ = center(p, t)
        _, ce, loss = center(p, t, "cut")
        census.append(
            dict(
                P=p,
                t=t,
                nonzero=np.count_nonzero(x),
                mass_error=x.sum() - 1,
                quantization=float(eps),
                cut_quantization=float(ce),
                deleted=float(loss),
            )
        )
    save("centers", census)
    dump("curvature", {name: rule(j) for name, j in rules.items()})
    for pct in CONF["scales_pct"]:
        summary = []
        cert = {}
        for p, k, t, u, sel in peaks:
            if p == 250 or not sel:
                continue
            data = {s: v for s, v in states[p, k].items() if v}

            def ext(v, peak, out):
                a = center(p, v)[0]
                return (flatten if peak else concentrate)(
                    a, radius(data[v][1], pct, out)
                )

            ip = ext(t, True, False)
            op = ext(t, True, True)
            scores = {n: score(ip, j) for n, j in rules.items()}
            hits = []
            ivs = {n: [] for n in rules}
            for s in sorted(set(data) - {t}):
                ir = ext(s, False, False)
                orr = ext(s, False, True)
                lo, A, B, sharp = bound(op, orr)
                hits.append((lo, s, A, B, sharp))
                delta = {n: scores[n] - score(ir, j) for n, j in rules.items()}
                for n, v in delta.items():
                    ivs[n].append((v, s))
                tests.append(
                    dict(
                        pct=pct,
                        P=p,
                        method=k,
                        peak=t,
                        rival=s,
                        relative_drop=float(1 - data[s][0] / data[t][0]),
                        peak_budget=radius(data[t][1], pct, True),
                        rival_budget=radius(data[s][1], pct, True),
                        rival_floor=floor(lo),
                        **{n: floor(v) for n, v in delta.items()},
                    )
                )
            v, s, A, B, sharp = max(hits)
            nxt = next(h[0] for h in hits if h[1] == u)
            choose = max(ivs, key=lambda n: min(ivs[n]))
            val, other = min(ivs[choose])
            witness = next((n for n in rules if min(ivs[n])[0] > Q(1, 10**12)), None)
            ok = v > Q(1, 10**12)
            assert ok != bool(witness), (p, k, pct, float(v), float(val))
            if ok:
                assert v > 0
            name = witness or choose
            val, other = min(ivs[name])
            row = dict(
                pct=pct,
                P=p,
                method=k,
                peak=t,
                next_t=u,
                accepted=len(data),
                n_rivals=len(hits),
                next_lower=floor(nxt),
                strongest=s,
                rival_floor=floor(v),
                excluded=ok,
                rule=witness or "",
                nearest=other if witness else "",
                margin=floor(v if ok else val),
                **{n: floor(min(ivs[n])[0]) for n in rules},
                bracket=old[p, k]["inside"],
            )
            rows.append(row)
            summary.append(row)
            proof.append(
                dict(
                    pct=pct,
                    P=p,
                    method=k,
                    peak=t,
                    rival=s,
                    positive=str(A),
                    negative=str(B),
                    lower=str(v),
                    normalizable=sharp,
                    **{n: str(min(ivs[n])[0]) for n in rules},
                )
            )
        for name, choices in [
            ("nominal", [(4, 200, "chebyshev", 55, 70), (1, 500, "bspline", 110, 55)]),
            ("small", [(25, 1200, "bspline", 50, 60), (7, 1700, "bspline", 85, 55)]),
        ]:
            terms = []
            for w, p, m, t, s in choices:

                def outer(i):
                    return radius(states[p, m][i][1], pct, True)

                assert any(
                    r["P"] == p and r["method"] == m and r["peak"] == t for r in summary
                )
                terms.extend(
                    [
                        (w, concentrate(center(p, s)[0], outer(s))),
                        (-w, flatten(center(p, t)[0], outer(t))),
                    ]
                )
            P, B, trace = area(terms, True)
            den = sum(y[0] for y in choices)
            adv = (3 * P - B) / (2 * den)
            eligible = all(
                not next(
                    r["excluded"] for r in summary if (r["P"], r["method"]) == (p, m)
                )
                for _, p, m, _, _ in choices
            )
            cert[name] = adv < 0 and eligible
            conflicts.append(
                dict(
                    pct=pct,
                    id=name,
                    eligible=eligible,
                    weight=den,
                    positive=str(P),
                    negative=str(B),
                    upper=str(adv),
                    ceiling=ceil(adv),
                    used=cert[name],
                )
            )
            if (pct, name) in [(100, "nominal"), (90, "small")]:
                # Release only a coarse derived contrast curve, not support knots.
                a, b = zip(*trace[::-1])
                for x in np.linspace(0, 0.06, 241):
                    traces.append(
                        dict(pct=pct, id=name, x=x, hinge=np.interp(x, a, b) / den)
                    )
        indiv = sum(not r["excluded"] for r in summary)
        common = sum(r["common"] > 1e-12 for r in summary)
        top = indiv - sum(cert.values())
        assert common == top, (pct, indiv, common, cert)
        totals.append(
            dict(
                pct=pct,
                selected=len(summary),
                rivals=sum(r["n_rivals"] for r in summary),
                next_forced=sum(r["next_lower"] > 1e-12 for r in summary),
                excluded=61 - indiv,
                individual=indiv,
                shared=common,
                smallest_margin=min(r["margin"] for r in summary),
                common_slack=min(r["common"] for r in summary if r["common"] > 0),
            )
        )
        print(totals[-1], flush=True)
    save("path_checks", rows)
    save("all_competitors", tests)
    save("decisive_areas", proof)
    save("conflicts", conflicts)
    save("conflict_curves", traces)
    save("sensitivity", totals)


def run():
    s = read_states()
    p = select(s)
    local(s, p)
    print("local OK", flush=True)
    direct(s, p)
    print("fine OK", flush=True)
    whole(s, p)


if __name__ == "__main__":
    run()
