"""Independent spin grid. Energies and field coefficients are exact twentieths."""

from m6 import *
import numpy as np
from functools import lru_cache
from decimal import Decimal, localcontext

U = 10**28
N = np.array([1, -3, 3, -1])


def probabilities(exps):
    # Normalized ratios via differences of exponent numerators. Each argument
    # is >=0 after subtracting the maximum. Alternating terms decrease after k=4.
    weights = []
    for k in exps:
        z = Q(k - max(exps), 80)
        assert -4 < z <= 0
        t = s = Q(1)
        for j in range(1, 75):
            t *= z / j
            s += t
        weights.append((s - t, s))
    lo = sum(l for l, h in weights)
    hi = sum(h for l, h in weights)
    res = []
    for p, q in weights:
        x = p * U / hi
        y = q * U / lo
        a = x.numerator // x.denominator
        assert a > 0 and y < a + 2
        res.append(a)
    return res


def grid():
    a = []
    for b in CONF["beta_twentieths"]:
        for h in CONF["field_twentieths"]:
            ex = [-b * z * z + 2 * h * z for z in [-3, -1, 1, 3]]
            key = tuple(sorted(k - min(ex) for k in ex))
            v = probabilities(ex)
            if min(v) < U // 20:
                continue
            x = np.array([p / U for p in v])
            H = -x @ np.log(x)
            a.append(dict(b=b, h=h, key=key, p=v, H=H))
    # Retain historical within-tie label order, and reconstruct the ordering separately.
    a.sort(key=lambda t: -round(t["H"], 13))
    ref = read(P3 / "results/spin.csv")
    assert len(a) == 87
    for i, t in enumerate(a):
        k = ref[min(i, 85)]
        j = "0" if i < 86 else "1"
        assert abs(float(k["H" + j]) - t["H"]) < 2e-14
        assert (
            round(20 * float(k["beta" + j])) == t["b"]
            and round(20 * float(k["field" + j])) == t["h"]
        )
    return a


import math
from scipy import sparse
import clarabel


def nullspace_repair(E):
    # Exact sparse elimination of the integer constraints on cumulative drops.
    basis = {}
    for row in E:
        a = {j: Q(int(row[j])) for j in np.flatnonzero(row)}
        for k, b in basis.items():
            if k not in a:
                continue
            w = a.pop(k)
            for j, v in b.items():
                a[j] = a.get(j, 0) - w * v
                if not a[j]:
                    del a[j]
        if not a:
            continue
        k = min(a, key=lambda j: abs(a[j]))
        v = a.pop(k)
        basis[k] = {j: x / v for j, x in a.items()}

    def repair(x):
        for k, y in reversed(list(basis.items())):
            x[k] = -sum((v * x[j] for j, v in y.items()), Q(0))
        return x

    return repair, len(basis)


def problem(rows):
    groups = {}
    nodes = {0, U}
    for a in rows:
        for j, p in enumerate(a["p"]):
            # Identical differences give identical exact normalized probabilities.
            tag = tuple(v - (a["key"][list(sorted(a["p"])).index(p)]) for v in a["key"])
            if p in groups:
                assert groups[p] == tag
            groups[p] = tag
            nodes.add(p)
    nodes = sorted(nodes)
    pos = {v: i for i, v in enumerate(nodes)}
    gap = [b - a for a, b in zip(nodes, nodes[1:])]
    assert min(gap) > 4
    M = np.zeros((len(rows), len(nodes)), dtype=int)
    for i, r in enumerate(rows):
        for p, n in zip(r["p"], N):
            M[i, pos[p]] += n
    M = M[(abs(M).sum(1) > 0)]
    repair, rank = nullspace_repair(M)
    assert rank == len(M)
    B = np.vstack([np.ones(len(gap), int), np.cumsum(M[:, ::-1], 1)[:, ::-1][:, 1:]])
    supports = [[(int(i), int(v[i])) for i in np.flatnonzero(v)] for v in M]
    price_columns = [[(int(i), int(v[i])) for i in np.flatnonzero(v)] for v in B.T]
    h = np.array([g / U for g in gap])
    d = np.array(nodes, dtype=float) / U
    c = 0.2
    tail = (1 - c * np.log(d[-2] / d[1])) / (1 - d[-2] + d[1])
    safe = np.r_[tail, c * np.diff(np.log(d[1:-1])) / h[1:-1], tail]
    assert safe.min() > 0.21 and safe.max() < 5.99
    A = B * h
    y = np.r_[1.0, np.zeros(rank)]
    assert np.max(abs(A @ safe - y)) < 1e-13
    return nodes, gap, B, h, A, y, safe, repair, supports, price_columns


def kernel(rows, nodes, j):
    p, q = rows[j]["p"], rows[j + 1]["p"]
    # S(p)-S(q) = integral (C_q-C_p) kappa.
    return [
        sum(max(v - x, 0) for v in q) - sum(max(v - x, 0) for v in p) for x in nodes
    ]


def validate(pr, k, cert):
    nodes, gap, B, h, A, y, safe, repair, equations, columns = pr
    # Cumulative drop, denominator J. All quantities below are integers or
    # fractions. Knot displacement < 2/U. Endpoints and KKT are exact.
    J = cert["J"]
    cum = cert["cum"]
    p = cert["dual"]
    sg = cert["sign"]
    assert J % U == 0 and len(cum) == len(nodes) and cum[0] == 0 and cum[-1] == J
    assert len(p) == len(B) and sg in [-1, 1] and max(map(abs, p)) < 10**6 * U
    assert all(sum(cum[i] * v for i, v in row) == 0 for row in equations)
    # Work in coordinates of 29J. Excess block length is (5*drop-h)/29.
    # Integral error due to true rather than rounded node locations is bounded
    # separately, including the change to block length. No grid approximation to kappa.
    sp = 0
    sd = 0
    frac = Q(0)
    factor = J // U
    left = sg * k[0]
    for i, g in enumerate(gap):
        right = sg * k[i + 1]
        s, r = divmod(right - left, g)
        assert r == 0 and abs(s) <= 4
        shift = 5 * (cum[i + 1] - cum[i]) - g * factor
        assert shift > 10 * factor and 29 * g * factor - shift > 130 * factor
        # K rise is linear in each gap. Place excess adjacent to its larger endpoint.
        width = 29 * g * factor
        sp += width * (left + right) * 29 * factor + 29 * shift * (
            2 * max(left, right) * 29 * factor - abs(s) * shift
        )
        price = sum(p[j] * v for j, v in columns[i])
        a, b = left - price, right - price
        sd += g * (a + b)
        if min(a, b) >= 0:
            sd += 29 * g * (a + b)
        elif max(a, b) > 0:
            frac += Q(29 * g * max(a, b) ** 2, abs(a - b))
        left = right
    inner = Q(sp, 10 * (29 * J) ** 2)
    outer = Q(p[0], U) + (sd + frac) / (10 * U * U)
    # At most 317 gaps, |K|<=1 at true knots, |Delta K|<=16/U on the line.
    # The fixed error cushions dominate the explicit triangle estimates (A24).
    inner -= Q(1, 10**19)
    outer += Q(1, 10**15)
    assert inner <= outer
    return inner, outer


def solve(pr, k, sg):
    nodes, gap, B, h, A, y, safe, repair, eq, _ = pr
    val = np.array([sg * v / U for v in k])
    mid = (val[1:] + val[:-1]) / 2
    m, L = 0.2, 6.0
    R = L - m
    coeff = mid * h
    quad = np.abs(np.diff(val)) * h
    norm = np.max(abs(A), axis=1)
    dim = len(h)
    scale = 1e4
    P = sparse.diags(quad / R * scale, format="csc")
    c = -scale * (coeff + quad * (m + L) / (2 * R))
    mat = sparse.vstack(
        [sparse.csc_matrix(A / norm[:, None]), sparse.eye(dim), -sparse.eye(dim)],
        format="csc",
    )
    rhs = np.r_[y / norm, np.full(dim, L), np.full(dim, -m)]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_iter = 300
    settings.max_threads = 1
    settings.tol_gap_abs = 1e-10
    settings.tol_gap_rel = 1e-11
    settings.tol_feas = 1e-11
    res = clarabel.DefaultSolver(
        P,
        c,
        mat,
        rhs,
        [clarabel.ZeroConeT(len(A)), clarabel.NonnegativeConeT(dim * 2)],
        settings,
    ).solve()
    x = np.array(res.x)
    lam = np.array(res.z[: len(A)]) / norm / scale
    err = max(abs(A @ x - y).max(), m - x.min(), x.max() - L)
    assert np.isfinite(x).all() and np.isfinite(lam).all()
    # The solver only proposes numbers. Compression toward a strict reference
    # and exact elimination make a primal candidate eligible for certification.
    for w in [1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 0.01]:
        target = np.cumsum(h * ((1 - w) * x + w * safe))
        cum = repair([Q(0)] + [Q(round(t * U), U) for t in target[:-1]] + [Q(1)])
        J = math.lcm(U, *(v.denominator for v in cum))
        cert = dict(
            J=J,
            cum=[int(z * J) for z in cum],
            dual=[round(t * U) for t in lam],
            sign=sg,
        )
        try:
            inner, outer = validate(pr, k, cert)
            break
        except AssertionError:
            if w == 0.01:
                raise
    return (
        inner,
        outer,
        cert,
        dict(status=str(res.status), raw_feas=err, blend=w, iters=res.iterations),
    )


def one(a, pr, j):
    k = kernel(a, pr[0], j)
    if a[j]["key"] == a[j + 1]["key"]:
        assert not any(k)
        return dict(
            lo=0.0,
            inner_lo=0.0,
            inner_hi=0.0,
            hi=0.0,
            tag="tie",
            gap=0.0,
            raw_feas=0.0,
            blend=0.0,
            status="permutation",
            iters=0,
        ), []
    pos, neg = [solve(pr, k, s) for s in (1, -1)]
    l, u = -neg[1], pos[1]
    x, y = -neg[0], pos[0]
    tol = Q(1, 10**9)
    tag = (
        "reversible"
        if x < -tol and y > tol
        else "protected"
        if l > tol
        else "unresolved"
    )
    return dict(
        lo=floor(l),
        inner_lo=ceil(x),
        inner_hi=floor(y),
        hi=ceil(u),
        tag=tag,
        gap=ceil(max(x - l, u - y)),
        raw_feas=max(a[3]["raw_feas"] for a in [pos, neg]),
        blend=max(a[3]["blend"] for a in [pos, neg]),
        status="/".join(a[3]["status"] for a in [pos, neg]),
        iters=max(a[3]["iters"] for a in [pos, neg]),
    ), [pos[2], neg[2]]


def run():
    a = grid()
    pr = problem(a)
    rows = []
    certs = {}
    old = read(P3 / "results/spin.csv")
    save(
        "spin_grid",
        [
            dict(
                i=i,
                beta=r["b"] / 20,
                field=r["h"] / 20,
                H=r["H"],
                **{"p" + str(j): v / U for j, v in enumerate(r["p"])},
            )
            for i, r in enumerate(a)
        ],
    )
    for j in range(86):
        left, pc = one(a[j : j + 2], problem(a[j : j + 2]), 0)
        right, ac = one(a, pr, j)
        assert (
            left["tag"]
            == dict(reversal="reversible", protected="protected", open="tie")[
                old[j]["tag"]
            ]
        )
        rows.append(
            dict(
                case=j,
                shannon=a[j]["H"] - a[j + 1]["H"],
                **{"pair_" + k: v for k, v in left.items()},
                **{"all_" + k: v for k, v in right.items()},
                changed=left["tag"] != right["tag"],
            )
        )
        certs[str(j)] = dict(pair=pc, all=ac)
        if j in [0, 10, 36, 50, 68, 85]:
            print(rows[-1], flush=True)
    save("spin_intervals", rows)
    dump("spin_proof", certs)
    for arm in ("pair", "all"):
        print(
            arm,
            {
                tag: sum(r[arm + "_tag"] == tag for r in rows)
                for tag in ["protected", "reversible", "tie", "unresolved"]
            },
            "max gap",
            max(r[arm + "_gap"] for r in rows),
        )


def check(folder):
    a = grid()
    pr = problem(a)
    z = json.loads((folder / "spin_proof.json").read_text())
    rows = read(folder / "spin_intervals.csv")
    assert len(rows) == len(z) == 86
    for j, r in enumerate(rows):
        for label, pb, sel, index in [
            ("pair", problem(a[j : j + 2]), a[j : j + 2], 0),
            ("all", pr, a, j),
        ]:
            k = kernel(sel, pb[0], index)
            pair = z[str(j)][label]
            if not pair:
                assert a[j]["key"] == a[j + 1]["key"] and r[label + "_tag"] == "tie"
                continue
            (x, y), (w, v) = [validate(pb, k, c) for c in pair]
            assert [t["sign"] for t in pair] == [1, -1]
            assert (floor(-v), ceil(-w), floor(x), ceil(y)) == tuple(
                float(r[label + "_" + s]) for s in ["lo", "inner_lo", "inner_hi", "hi"]
            )
            assert r[label + "_tag"] == (
                "reversible"
                if min(x, w) > Q(1, 10**9)
                else "protected"
                if -v > Q(1, 10**9)
                else "unresolved"
            )
    print("All signed primal and dual certificates checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    if len(sys.argv) == 1:
        run()
    else:
        check(OUT)
