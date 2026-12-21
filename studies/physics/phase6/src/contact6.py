"""Challenge complementary slackness at the eight supplied signed rows."""

from b6source import CONF, extract, Q, save, dump, OUT
from certificate import primal, upper, lower, parameters, expbox, S, up
import math, json, sys
import mpmath as mp


def run():
    mp.mp.dps = 60
    data = extract()
    rec = [data[i] for i in CONF["rows"]]
    t, y, h, u, sg = zip(
        *[
            (
                mp.mpf(r["T"]),
                mp.mpf(r["Y"]),
                mp.mpf(r["h"]),
                mp.mpf(r["pct"]) / 100,
                mp.sign(a),
            )
            for r, a in zip(rec, CONF["integers"])
        ]
    )

    def f(x):
        return (x / 2 / mp.sinh(x / 2)) ** 2 if x else mp.mpf(1)

    def eq(*x):
        return [
            sum(w * f(e / t[i]) for e, w in zip([0, *x[:3]], x[3:7])) / y[i]
            - 1
            + h[i]
            + sg[i] * x[7] * u[i]
            for i in range(8)
        ]

    x = mp.findroot(
        eq, (2.537, 7.262, 11.412, 0.002, 0.05, 6, 170, 1.3785), maxsteps=60
    )
    print([float(r) for r in x])
    model = dict(
        name="GWP_contact",
        case="fixed",
        count=66,
        gain="0",
        sources=[2, 3, 4],
        atoms=[
            [mp.nstr(e, 29), mp.nstr(w, 29)]
            for e, w in zip([mp.mpf(0), *x[:3]], x[3:7])
        ],
    )
    model["upper"], rows = primal(data, model, 10**14)
    print(model)
    save("contact_rows", rows)
    A = mp.matrix(
        [[f(e / t[j]) / y[j] for j in range(8)] for e in [0, *x[:3]]]
        + [[mp.diff(lambda z: f(z / t[j]), e) / y[j] for j in range(8)] for e in x[:3]]
        + [[s * w for s, w in zip(sg, u)]]
    )
    z = mp.lu_solve(A, mp.matrix([0] * 7 + [1]))
    assert all(s * a > 0 for a, s in zip(z, sg))
    # Round the tangent proposal and subtract a strict margin on the constant term.
    p = parameters(data)
    for j, r in enumerate(p):
        a = Q(mp.nstr(z[j], 30)) - (Q(1, 10**13) if j == 7 else 0)
        r["c"] = str(Q(r["c"]) * a / Q(r["a"]))
        r["a"] = str(a)
    proof, rows = enclose(p)
    assert proof["lower"] < model["upper"] < 1.3785889
    save("contact_cells", rows)
    dump("contact", dict(atoms=model, coeff=p, proof=proof))
    print(
        proof["lower"],
        model["upper"],
        max(r["depth"] for r in rows),
        max(r["bound"] for r in rows),
    )


D = 12
K = 32
UNIT = 10**42


def transform():
    # Inverse of Bernstein collocation, integer numerator and one denominator.
    n = D + 1
    A = [
        [Q(math.comb(D, j) * i**j * (D - i) ** (D - j), D**D) for j in range(n)]
        + [Q(i == j) for j in range(n)]
        for i in range(n)
    ]
    for i in range(n):
        p = A[i][i]
        A[i] = [v / p for v in A[i]]
        for j in range(n):
            if j != i:
                A[j] = [v - A[j][i] * w for w, v in zip(A[i], A[j])]
    den = math.lcm(*(v.denominator for row in A for v in row[n:]))
    return [[int(v * den) for v in row[n:]] for row in A], den


def certify(b, rem, depth=0):
    # Upward-rounded de Casteljau subdivision. Its new controls are convex averages.
    if max(b) + rem < 0:
        return max(b) + rem, depth, 1
    assert depth < 34
    l = []
    r = []
    while b:
        l.append(b[0])
        r.append(b[-1])
        b = [(a + c + 1) // 2 for a, c in zip(b, b[1:])]
    x, y = [certify(s, rem, depth + 1) for s in [l, r[::-1]]]
    return max(x[0], y[0]), max(x[1], y[1]), x[2] + y[2]


def enclose(p):
    assert [r["id"] for r in p] == CONF["rows"]
    beta = [1 / Q(r["T"]) for r in p]
    a = [Q(r["a"]) for r in p]
    c = [Q(r["c"]) for r in p]
    assert all(0 < y < x < 3 for x, y in zip(beta, beta[1:])) and c[-1] == a[-1] < 0
    t = [y * (x / beta[-1]) ** 2 for x, y in zip(beta, c)]
    M = sum(map(abs, t))
    err = M * Q(1, K) ** (D + 1)
    err_up = up(err.numerator * UNIT, err.denominator)
    exp = [expbox(x / (K * D)) for x in beta]
    l = [S] * 8
    h = l.copy()

    def node():
        for i, (a, b) in enumerate(exp):
            l[i] = l[i] * a // S
            h[i] = up(h[i] * b, S)
        assert l[0] > 0 and max(h) < S
        # Get both endpoints, since interpolation controls have mixed signs.
        v = w = 0
        for i, z in enumerate(t):
            num = z.numerator * UNIT
            den = z.denominator
            x, y = (h[i], l[-1]) if z > 0 else (l[i], h[-1])
            w += up(num * x * (S - y) ** 2, den * y * (S - x) ** 2)
            x, y = (l[i], h[-1]) if z > 0 else (h[i], l[-1])
            v += num * x * (S - y) ** 2 // (den * y * (S - x) ** 2)
        assert v <= w
        return v, w

    z = sum(c)
    pair = (z.numerator * UNIT // z.denominator, up(z.numerator * UNIT, z.denominator))
    A, den = transform()
    rows = []
    for i in range(50 * K):
        box = [pair] + [node() for _ in range(D)]
        pair = box[-1]
        u = [
            up(sum(q * (hi if q > 0 else lo) for q, (lo, hi) in zip(row, box)), den)
            for row in A
        ]
        b, d, n = certify(u, err_up)
        rows.append(dict(i=i, left=i / K, depth=d, leaves=n, scaled=b, bound=b / UNIT))
    tail = c[-1] + sum(
        v * Q(expbox((b - beta[-1]) * 50)[1], S) for b, v in zip(beta, t) if v > 0
    )
    assert z < 0 and tail < 0
    num = sum(x * (1 - Q(r["h"])) for x, r in zip(a, p))
    width = sum(
        abs(x) * Q(CONF["source_width_pct"][r["source"] - 2], 100) for x, r in zip(a, p)
    )
    return dict(
        degree=D,
        panels_per_K=K,
        scaled_by=UNIT,
        zero=str(z),
        M=str(M),
        interpolation=str(err),
        tail=str(tail),
        largest_integer=max(r["scaled"] for r in rows),
        leaves=sum(r["leaves"] for r in rows),
        ratio=str(num / width),
        lower=lower(num / width, 10**14),
    ), rows


def check(folder, source=None):
    obj = json.loads((folder / "contact.json").read_text())
    nominal = json.loads((folder / "certificate.json").read_text())["coeff"]
    p = obj["coeff"]
    m = obj["atoms"]
    for x, y in zip(p, nominal, strict=True):
        assert all(x[k] == y[k] for k in y if k not in ("a", "c"))
        assert (
            Q(x["a"]) * Q(y["c"]) == Q(y["a"]) * Q(x["c"]) and Q(x["a"]) * Q(y["a"]) > 0
        )
    proof, rows = enclose(p)
    from b6source import read

    assert proof == obj["proof"] and rows[-1]["i"] == 1599
    assert [{k: str(v) for k, v in r.items()} for r in rows] == read(
        folder / "contact_cells.csv"
    )
    assert (
        m["case"] == "fixed"
        and m["count"] == 66
        and m["sources"] == [2, 3, 4]
        and all(Q(e) >= 0 and Q(w) > 0 for e, w in m["atoms"])
    )
    assert proof["lower"] < m["upper"] and m["upper"] - proof["lower"] < 2e-13
    if source:
        data = extract(source)
        assert parameters(data) == nominal
        val, rec = primal(data, m, 10**14)
        assert val == m["upper"] and [
            {k: str(v) for k, v in r.items()} for r in rec
        ] == read(folder / "contact_rows.csv")
    print(
        "Continuum lower",
        proof["lower"],
        "upper",
        m["upper"],
        "(recalculated)" if source else "(upper receipt)",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    if len(sys.argv) == 1:
        run()
    else:
        from pathlib import Path

        check(OUT, Path(sys.argv[2]) if len(sys.argv) > 2 else None)
