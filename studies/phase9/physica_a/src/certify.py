"""Proof replay on exact binary64 inputs, renormalized by their exact sums.
Only candidate selection is heuristic. Decisions use integer interval bounds.
"""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import numpy as np
import csv, sys, time

B = 10**22


def ln(n):
    # Decimal.ln correctly rounded to nearest. |log n| < 1000. Multiplying by B
    # shifts the decimal point exactly. One additional integer covers rounding.
    assert 0 < n <= 2**1200
    with localcontext() as ctx:
        ctx.prec = 34
        v = int(Decimal(n).ln() * B)
    return (v - 1, v + 2)


lb = ln(B)


class Mass:
    def __init__(self, p):
        pairs = [float(x).as_integer_ratio() for x in p if x > 0]
        d = max(b for a, b in pairs)
        n = [a * (d // b) for a, b in pairs]
        h = max(n)
        S = sum(n)
        a, b = ln(h)
        l, r = ln(S)
        self.logm = a - r, b - l
        self.w = [(x * B // h, (x * B + h - 1) // h) for x in n]
        self.g = [(max(0, a - v), b - u) for u, v in map(ln, n)]


def square(w):
    return [(a * a // B, (b * b + B - 1) // B) for a, b in w]


def middle(v, w):
    return [(isqrt(a * c), isqrt(b * d) + 1) for (a, b), (c, d) in zip(v, w)]


def enclose(m, w, t):
    A = sum(x for x, y in w)
    Z = sum(y for x, y in w)
    assert A >= B
    L = sum(x * a for (x, y), (a, b) in zip(w, m.g))
    H = sum(y * b for (x, y), (a, b) in zip(w, m.g))
    u, v = m.logm
    return (
        (t * u + ln(A)[0] - lb[1], t * v + ln(Z)[1] - lb[0])
        if t != 1
        else (F(0), F(0)),
        (u - (H + A - 1) // A, v - L // Z),
    )


def proof(p, atm):
    data = [Mass(x) for x in p]
    last = min(range(len(p)), key=lambda i: data[i].logm[1])
    leaves = []

    def node(l, r, left, right, V, W, depth):
        assert depth < 35
        t = (l + r) / 2
        mid = {i: middle(left[i], right[i]) for i in left}
        U = {i: enclose(data[i], mid[i], t) for i in left}
        k = min(left, key=lambda i: U[i][0][1])

        def discard(i):
            for a, G in [(l, V), (r, W), (t, U)]:
                v = G[i][0][0]
                d, h = G[i][1]
                if (a == l == 1 or v + (l - a) * h > V[k][0][1]) and v + (
                    r - a
                ) * d > W[k][0][1]:
                    return True
            return False

        J = [i for i in left if not discard(i)]
        assert k in J
        if len(J) == 1:
            first = end = J[0]
        elif len(J) == 2 and V[J[1]][1][0] > W[J[0]][1][1]:

            def unique(G):
                i, j = J
                if G[i][0][1] < G[j][0][0]:
                    return i
                if G[j][0][1] < G[i][0][0]:
                    return j
                raise ArithmeticError("unresolved endpoint tie")

            first = unique(V)
            end = unique(W)
            assert first >= end
        else:
            small = lambda d: {i: d[i] for i in J}
            node(l, t, small(left), small(mid), small(V), small(U), depth + 1)
            node(t, r, small(mid), small(right), small(U), small(W), depth + 1)
            return
        leaves.append((atm, float(l), float(r), first + 35, end + 35, len(J), depth))

    l = F(1)
    left = {i: m.w for i, m in enumerate(data)}
    V = {i: enclose(data[i], w, l) for i, w in left.items()}
    while any(
        l * m.logm[0] <= (l - 1) * data[last].logm[1]
        for j, m in enumerate(data)
        if j != last
    ):
        assert l < 2**22
        right = {i: square(w) for i, w in left.items()}
        W = {i: enclose(data[i], w, 2 * l) for i, w in right.items()}
        node(l, 2 * l, left, right, V, W, 0)
        left, V, l = right, W, 2 * l
    leaves.append((atm, float(l), "inf", last + 35, last + 35, 1, 0))
    assert all(a[4] == b[3] and a[2] == b[1] for a, b in zip(leaves, leaves[1:]))
    return leaves


if __name__ == "__main__":
    t = time.monotonic()
    out = Path(sys.argv[1])
    with (out / "native.csv").open() as f:
        labels = sorted(set(float(r["atm"]) for r in csv.DictReader(f)))
    with (out / "certificate.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            ["atm", "alpha_l", "alpha_r", "left_cK", "right_cK", "candidates", "depth"]
        )
        for a in labels:
            p = np.load(
                "runs/phase4/private/p%d.npy" % round(a * 100), allow_pickle=False
            )[25:111]
            leaves = proof(p, a)
            writer.writerows(leaves)
            f.flush()
            print(
                a,
                len(leaves),
                sum(i[3] != i[4] for i in leaves),
                round(time.monotonic() - t, 1),
                flush=True,
            )
