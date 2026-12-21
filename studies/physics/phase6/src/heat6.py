"""All source combinations, finite witnesses and challenge of the supplied functional."""

from b6source import *
from certificate import dual, parameters, primal, upper, lower
import numpy as np
from itertools import combinations
from scipy.optimize import linprog, brentq
import mpmath as mp

groups = [(2,), (3,), (4,), (2, 3), (2, 4), (3, 4), (2, 3, 4)]
letters = {2: "G", 3: "W", 4: "P"}


def name(g):
    return "".join(letters[x] for x in g)


def arrays(data, g, case, scale=1):
    use = [r for r in data if r["source"] in g]
    shift = CONF["shifts_mK"] if case == "offset" else [0, 0, 0]
    t = np.array([float(r["T"]) + 0.001 * shift[r["source"] - 2] for r in use])
    i = t.argsort()
    y, h, u, k = np.array(
        [(float(r["Y"]), float(r["h"]), r["pct"] / 100.0, r["i"]) for r in use]
    ).T[:, i]
    b = 0.0025 if case == "shared" else 0.0
    return (
        t[i],
        y,
        h * scale,
        (np.full_like(u, 0.02) if case == "uniform2" else u) - b,
        k.astype(int),
        -b,
    )


def triples(data, g, case, scale):
    t, y, h, u, ids, gain = arrays(data, g, case, scale)
    tr = np.array(list(combinations(range(len(t)), 3)))
    i, j, k = tr.T
    # Same condition in linear temperature coordinates, with transformed weights.
    w = t[i] * (t[k] - t[j]) / (t[j] * (t[k] - t[i]))
    z = np.log(t * t * y)

    def gap(L):
        a = z + np.log1p(gain - h - L * u)
        b = z + np.log1p(gain - h + L * u)
        return a[j] - b[k] - w * (b[i] - b[k])

    v = gap(1)
    ix = v.argmax()
    m = brentq(lambda L: np.max(gap(L)), 0, 10, xtol=1e-14) if gap(0).max() > 0 else 0.0
    a, b, c = ids[tr[gap(m).argmax()]]
    rec = dict(
        group=name(g),
        case=case,
        path=scale,
        n=len(t),
        triples=len(i),
        failed=int((v > 0).sum()),
        worst_log=max(v),
        closest_to_zero=min(abs(v)),
        required=m,
        first=a,
        middle=b,
        last=c,
    )
    bad = []
    for n in np.flatnonzero(v > 0):
        r = ids[tr[n]]
        keys = [data[l]["source"] for l in r]
        bad.append(
            dict(
                case=case,
                path=scale,
                first=r[0],
                middle=r[1],
                last=r[2],
                order="".join(letters[x] for x in keys),
                span=name(sorted(set(keys))),
                gap=v[n],
                weight=w[n],
            )
        )
    return rec, bad


def propose(data, g, case):
    t, y, h, u, ids, gain = arrays(data, g, case)
    levels = np.arange(1, 37) / 2
    X = levels[None, :] / t[:, None]
    A = (X / 2 / np.sinh(X / 2)) ** 2 / y[:, None]
    z = 1 + gain - h
    total = 27.578e-6 * 1.380649e-23 * 1e30 * 3.6**3 / (6 * np.pi**2)
    # Balance each observation before the primal-dual interior-point solve.
    M = A / u[:, None]
    v = z / u
    eq = np.r_[np.ones(len(levels)), 0.0][None, :]
    fit = linprog(
        np.r_[np.zeros(36), 1.0],
        np.column_stack([np.vstack([M, -M]), -np.ones(2 * len(v))]),
        np.r_[v, -v],
        eq,
        [total],
        bounds=(0, None),
        method="highs-ipm",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
            "ipm_optimality_tolerance": 1e-11,
        },
    )
    if not fit.success:
        raise ValueError(fit.message)
    # These finite decimals define the witness. No use of the primal solver in verification.
    return dict(
        case=case,
        name=name(g) + "_" + case,
        sources=list(g),
        gain=str(gain),
        count=len(t),
        proposed=float(fit.fun),
        atoms=[
            [str(e), format(w, ".16g")] for e, w in zip(levels, fit.x[:-1]) if w > 0
        ],
    )


def extrema(p):
    mp.mp.dps = 65
    beta = [1 / mp.mpf(v["T"]) for v in p]
    c = [mp.mpf(Q(v["c"]).numerator) / Q(v["c"]).denominator for v in p]

    def func(x, df=False):
        if not x:
            return 0 if df else sum(c)
        return mp.fsum(
            v
            * (b / beta[-1] * mp.sinh(beta[-1] * x / 2) / mp.sinh(b * x / 2)) ** 2
            * (
                (beta[-1] * mp.coth(beta[-1] * x / 2) - b * mp.coth(b * x / 2))
                if df
                else 1
            )
            for b, v in zip(beta, c)
        )

    # Independently seek every derivative sign change plus near-stationary samples.
    b = np.array(list(map(float, beta)))
    v = np.array(list(map(float, c)))
    x = np.arange(1, 50001) / 1000
    w = x[:, None] * b / 2
    terms = v * ((b / b[-1]) * np.sinh(w[:, [-1]]) / np.sinh(w)) ** 2
    r = b / np.tanh(w)
    d = (terms * (r[:, [-1]] - r)).sum(1)
    roots = [mp.mpf(0), mp.mpf(50)]
    for j in np.where(d[1:] * d[:-1] < 0)[0]:
        roots.append(
            mp.findroot(lambda z: func(z, True), (float(x[j]), float(x[j + 1])))
        )
    return [
        dict(
            E=mp.nstr(a, 25),
            H=mp.nstr(func(a), 24),
            derivative=mp.nstr(func(a, True), 8),
        )
        for a in sorted(roots)
    ]


def run():
    data = extract()
    save("source_crosswalk", [{k: v for k, v in r.items() if k != "Y"} for r in data])
    counts = []
    fail = []
    wits = []
    checks = []
    for case in ["fixed", "offset", "uniform2", "shared"]:
        for g in groups if case == "fixed" else [groups[-1]]:
            for s in [0, 1, 2]:
                line, bad = triples(data, g, case, s)
                counts.append(line)
                if len(g) == 3:
                    fail.extend(bad)
            m = propose(data, g, case)
            m["upper"], rec = primal(data, m)
            wits.append(m)
            checks.extend(rec)
            print(
                m["name"],
                counts[-2]["failed"],
                counts[-2]["required"],
                m["upper"],
                len(m["atoms"]),
                flush=True,
            )
    nominal = [v for v in fail if v["path"] == 1 and v["case"] == "fixed"]
    active = []
    for r in data:
        i = r["i"]
        last = {k: sum(v[k] == i for v in nominal) for k in ["first", "middle", "last"]}
        active.append(
            dict(
                i=i,
                series=letters[r["source"]],
                T=r["T"],
                uses=sum(last.values()),
                **last,
            )
        )
    save("source_tests", counts)
    save("failed_triples", fail)
    save("row_participation", active)
    save("atom_checks", checks)
    save(
        "positive_atoms",
        [
            dict(model=m["name"], E_K=e, weight_J_molK=w)
            for m in wits
            for e, w in m["atoms"]
        ],
    )
    p = parameters(data)
    proof, grid = dual(p)
    save("dual_nodes", grid)
    save("dual_stationary", extrema(p))
    for k in ("zero", "cauchy_M", "upper_closed", "tail_upper"):
        print(k, float(Q(proof[k])))
    bounds = []
    for k, v in proof["bounds"].items():
        w = next(m for m in wits if m["case"] == k and len(m["sources"]) == 3)
        assert v["floor"] < w["upper"]
        bounds.append(
            dict(
                case=k, lower=v["floor"], upper=w["upper"], gap=w["upper"] - v["floor"]
            )
        )
    save("certified_bounds", bounds)
    t = [Q(data[i]["T"]) for i in [23, 25, 26]]
    a, b, c = [Q(data[i]["Y"]) * t[j] ** 2 for j, i in enumerate([23, 25, 26])]
    wt = t[0] * (t[2] - t[1]) / (t[1] * (t[2] - t[0]))
    z = a * wt + c * (1 - wt)
    q = (999 * b - 1000 * z) / (20 * b + 10 * z)
    assert q > Q(1236, 1000)
    dump(
        "certificate",
        dict(coeff=p, continuum=proof, witnesses=wits, adverse_rational=str(q)),
    )
    print(bounds)


if __name__ == "__main__":
    run()
