"""Rational support certificates and experimental design on known derivative knots."""

from inverse_baseline import *
from solver import *
from scipy.optimize import brentq


def poslin(l, r):
    if l >= 0 and r >= 0:
        return (l + r) / 2
    if l <= 0 and r <= 0:
        return F(0)
    return max(l, r) ** 2 / (2 * abs(l - r))


def support(p, q, alpha, beta, mu, eps=F(0)):
    # dual: adjusted Green contrast, total curvature shadow price, residual support
    X = sorted(set(p + q + [F(0), F(1)]))
    ans = mu + eps * sum(map(abs, alpha + beta))
    for l, r in zip(X, X[1:]):
        correction = sum(z for k, z in zip(p + q, alpha + beta) if k >= r) - mu
        a, b = [
            sum(min(u, x) - min(v, x) for u, v in zip(p, q)) + correction
            for x in (l, r)
        ]
        ans += (r - l) * ((a + b) / 4 + poslin(a, b))
    return ans


def latent(e):
    b = max(F(0), (4 - 256 * e) / 10)
    x = [0, 1, 3, 5, 7, 9, 11, 13, 15, 32]
    length = [F(1, 2), b, 0, 3 * b, 1, 2 - 3 * b, 2, 2 - b, F(17, 2)]
    seg = []
    for i, (l, r, k) in enumerate(zip(x, x[1:], length)):
        start = r - k if i in (3, 5) else l
        for a, z, c in [(l, start, 1), (start, start + k, 3), (start + k, r, 1)]:
            if z > a:
                seg.append((F(a) / 32, F(z) / 32, F(c, 2)))
    p, q = pair()
    n = [1, -3, 3, -1]
    assert sum(k * (r - l) for l, r, k in seg) == 1
    for v in [p, q]:
        assert abs(sum(h * deriv(u, seg) for u, h in zip(v, n))) <= 8 * e
    alpha = [b * i / 32 for i in n]
    gain = sum(integ(t, seg) - integ(u, seg) for t, u in zip(p, q))
    assert (
        gain
        == support(p, q, alpha, [-a for a in alpha], F(0), e)
        == (8 - 10 * b * b) / 1024
    )
    return seg, gain


def protected():
    p, q = [[F(a, 16) for a in row] for row in [[1, 2, 3, 10], [1, 1, 5, 9]]]
    u, v = [[F(a, 432) for a in row] for row in [[2, 3, -6, 1], [12, 12, -48, 24]]]
    for w, a in ((p, u), (q, v)):
        assert sum(a) == sum(i * j for i, j in zip(w, a)) == 0
    bound = support(p, q, u, v, -F(1, 216))
    # Unit curvature in [0,1/16] and [10/16,1] can be changed subject to the integral.
    free = [
        (F(a, 16), F(b, 16), F(k, 2))
        for a, b, k in [(0, 1, 1), (1, 4, 3), (4, 10, 1), (10, 15, 3), (15, 16, 1)]
    ]
    diff = sum(integ(i, free) - integ(j, free) for i, j in zip(p, q))
    assert bound < 0 < diff and diff == F(1, 512)
    return float(bound), str(bound), str(diff)


def envelope(out):
    p, q = np.array(pair(), float)
    f = np.vander(np.arange(4.0), 3, increasing=True)
    traces = []
    data = {}
    vals = []
    for m, L in [(1, 1), (0.9, 1.1), (0.5, 1.5), (0.1, 3), (0.01, 10)]:
        for e in (0, 1e-8, 1e-6, 0.0001, 0.01, 0.015625, 0.02):
            v = F(str(e))
            seg, sharp = latent(v)
            row = dict(m=m, L=L, eps=e, exact=str(sharp) if m == 0.5 else "", truth=0.0)
            if m == 1:
                vals.append(
                    dict(
                        **row,
                        lower=0.0,
                        upper=0.0,
                        violation=0.0,
                        regret=0.0,
                        gap=0.0,
                        tol=0.0,
                        status="quadratic",
                        sign=1,
                    )
                )
                continue
            for sign in (-1, 1):
                for tol in [1.0e-9, 1.0e-11] if m == 0.5 else [1.0e-10]:
                    r = conic([p, q], [f, f], [sign, -sign], m, L, e, tol)
                    name = f"{m}:{e}:{sign}:{tol}"
                    data[name] = r
                    vals.append(
                        dict(
                            **row,
                            tol=tol,
                            sign=sign,
                            **{
                                k: y
                                for k, y in r.items()
                                if np.isscalar(y) and k != "eps"
                            },
                        )
                    )
                    if m == 0.5:
                        assert (
                            abs(float(sharp) - r["lower"]) < 2e-7
                            and abs(float(sharp) - r["upper"]) < 2e-7
                        )
    dump(out / "cone_witnesses.json", data)
    csv(out / "cone.csv", vals)
    # Shared concatenations. The middle table loses to the average for every strict generator.
    A = np.r_[p * 0.4, p * 0.4, 0.1, 0.1]
    B = np.r_[q * 0.4, q * 0.4, 0.1, 0.1]
    S = np.r_[p * 0.4, q * 0.4, 0.11, 0.09]
    tables = [A, S, B]
    x, c = counts(tables)
    l, u = box(x, 0.5 - x)
    rec = []
    witness = {}
    for i in range(3):
        for j in list(range(3)) + [3]:
            if i == j:
                continue
            rivals = np.delete(c, i, axis=0) if j == 3 else c[[j]]
            v, b, g, z = lp(c[i] - rivals, l, u)
            rec.append(dict(state=i, rival=j, margin=v, upper=b, gap=b - v))
            witness[f"{i}>{j}"] = dict(x=x, v=g, dual=z)
    assert min(a["margin"] for a in rec if a["state"] == 1 and a["rival"] != 3) > 0
    assert max(a["upper"] for a in rec if a["state"] == 1 and a["rival"] == 3) < 0
    csv(out / "joint.csv", rec)
    for idx in itertools.permutations(range(3)):
        v, b, g, z = lp(-np.diff(c[list(idx)], axis=0), l, u)
        traces.append(
            dict(order="".join(map(str, idx)), margin=v, upper=b, possible=v > 1e-10)
        )
    csv(out / "orders.csv", traces)
    dump(out / "joint_witnesses.json", witness)
    a, b, c = protected()
    csv(out / "protection.csv", [dict(dual=a, rational=b, free=c)])
    return [
        "cone_witnesses.json",
        "cone.csv",
        "joint.csv",
        "orders.csv",
        "joint_witnesses.json",
        "protection.csv",
    ]


def anchor(p, q, cap):
    x, c = counts([p, q], [cap, cap / 2])
    l, u = box(x, 0.5 - x)
    den = (x[:-1] < cap / 2) * 1.0 - 0.5 * (x[:-1] < cap)
    z = c[0] - c[1]
    assert greedy(-den, l, u)[0] < 0
    return brentq(lambda b: greedy(z - b * den, l, u)[0], -100, 100)


def probes(out):
    p, q = np.array(pair(), float)
    rows = []
    dens = []
    caps = []
    for cap in [15 / 32, 0.5, 0.6, 0.75, 1.0]:
        caps.append(
            dict(
                a=cap,
                minJ=-anchor(q, p, cap),
                maxJ=anchor(p, q, cap),
                den_floor=0.5 * cap**2 / 8,
            )
        )
    csv(out / "anchors.csv", caps)
    for ref in (1, 2, 4, 8, 16, 32, 64):
        for typ in ("uniform", "targeted", "hole"):
            v = (
                np.arange(1, ref) / ref
                if typ == "uniform"
                else np.array(
                    [
                        (k + j / ref * 2) / 32
                        for k in ([1, 5, 9, 13] if typ == "targeted" else [1, 5, 9])
                        for j in range(1, ref)
                    ]
                )
            )
            x, c = counts([p, q], v)
            l, u = box(x, 0.5 - x)
            b = c[0] - c[1]
            width = greedy(b, l, u)[0] + greedy(-b, l, u)[0]
            dens.append(
                dict(
                    design=typ,
                    n=ref,
                    width=width,
                    bound=sum(abs(b) * (u - l)),
                    maxgap=max(np.diff(x)),
                )
            )
    csv(out / "mesh.csv", dens)
    for name, pts in [
        ("none", []),
        ("widest", [47 / 64]),
        ("minimax", [2 / 32]),
        ("middle", [0.5]),
        ("four uniform", np.arange(1, 5) / 5),
        ("four minimax", np.array([2, 6, 10, 14]) / 32),
        ("new optimizer", [0.25]),
        ("calibrated", []),
    ]:
        x, c = counts([p, q], pts)
        lo, hi = box(x, 0.5 - x)
        b = c[0] - c[1]
        width = greedy(b, lo, hi)[0] + greedy(-b, lo, hi)[0]
        if name == "calibrated":
            width = 0.0
        rows.append(
            dict(
                design=name,
                width=width,
                possible=2 if name != "calibrated" else 1,
                queries=len(pts) or int(name == "calibrated"),
                meaning="strict, away from calibrated zero",
            )
        )
    csv(out / "probes.csv", rows)
    # exact family of convex mixtures of the two opposite tails, 0 <= raw budget
    w = np.array([0.2, 0.35, 0.3, 0.15])
    v = np.array([0.045, 0.045, -0.105, 0.045])
    cost = w @ v**2
    path = []
    for budget in sorted(
        set(
            [0, 1.0e-5, 0.0001, 0.001, 0.01, 0.016, 4 * cost]
            + list(np.linspace(0, 4 * cost, 32))
        )
    ):
        z = min(2, np.sqrt(budget / cost))
        path.append(
            dict(
                budget=budget,
                maximum=-0.016 + 0.045 * z,
                minimum=-0.016 - 0.045 * z,
                full_cost=cost,
                observed_cost=0,
                threshold=cost * (0.016 / 0.045) ** 2,
                observed_maximum=0.074,
                anchored=-0.016 / 0.02,
            )
        )
    csv(out / "path.csv", path)
    # Moment perturbations. Set each new pair of moments by adding a feasible direction,
    # then reoptimize along the remaining null vector for either fixed witness.
    rng = np.random.default_rng(27019)
    pert = []
    direction = np.array([1.0, -3, 3, -1])
    for rad in [1e-5, 1e-4, 0.001, 0.003, 0.01]:
        for sample in range(100):
            U = []
            for z in [p, q]:
                change = rng.uniform(-1, 1, 4)
                change -= change.mean()
                change *= rad / max(abs(change))
                U.append(z + change)
            row = dict(radius=rad, sample=sample)
            for sign in [-1, 1]:
                seg = example(sign, True)
                left = np.array([float(a) for a, b, k in seg])
                k = np.array([float(k) for a, b, k in seg])

                def score(v):
                    def fun(t):
                        zz = v + t * direction
                        a = np.maximum(zz[:, None] - left, 0)
                        return ((a * a - np.maximum(a - 1 / 32, 0) ** 2) @ k).sum() / 2

                    opt = minimize_scalar(
                        fun,
                        bounds=(
                            max(-v[direction > 0] / direction[direction > 0]),
                            min(-v[direction < 0] / direction[direction < 0]),
                        ),
                        method="bounded",
                        options={"xatol": 1e-13},
                    )
                    return -opt.fun

                row[str(sign)] = score(U[0]) - score(U[1])
            row["opposite"] = row["-1"] * row["1"] < 0
            pert.append(row)
    csv(out / "perturb.csv", pert)
    return ["anchors.csv", "mesh.csv", "probes.csv", "path.csv", "perturb.csv"]
