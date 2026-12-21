"""Portable spin certificate reader. Standard library only. No solver or table imports."""

from pathlib import Path
from itertools import pairwise, product
from functools import lru_cache
from fractions import Fraction as F
import csv, json

D = 10**28
base = Path(__file__).resolve().parents[1] / "results"


def rows(name):
    with (base / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


@lru_cache(None)
def ratio(a):
    # Positive exponential, 68 terms plus geometric bound on the remainder.
    assert 0 <= a < 320
    t = s = F(1)
    for j in range(1, 68):
        t *= F(a, 80 * j)
        s += t
    return s, s + t * F(a, 80 * 68) / (1 - F(a, 80 * 69))


@lru_cache(None)
def log12(x):
    assert 1 <= x <= 2
    u = (x - 1) / (x + 1)
    v = u * u
    s = F(0)
    for j in reversed(range(28)):
        s = F(1, 2 * j + 1) + s * v
    return 2 * u * s, 2 * u**57 / (57 * (1 - v))


def ent(p):
    # -x log x evaluated at x=p/D. Allow 4/D change in each term on [.05,1].
    x = F(D, p)
    k = 0
    while x > 2:
        k += 1
        x /= 2
    a, b = log12(x)
    c, d = log12(F(2))
    return F(p, D) * (a + k * c), F(p, D) * (b + k * d) + F(4, D)


def grid():
    table = {}
    identity = {}
    order = []
    for b, h in product([1, 2, 4, 6, 8, 10, 13], range(13)):
        ex = [-b * x * x + 2 * h * x for x in (-3, -1, 1, 3)]
        weights = [ratio(v - min(ex)) for v in ex]
        sl = sum(l for l, u in weights)
        su = sum(u for l, u in weights)
        p = []
        for v, (l, u) in zip(ex, weights):
            n = (D * l) // su
            assert n < D * u / sl < n + 1
            tag = sorted(a - v for a in ex)
            assert identity.setdefault(n, tag) == tag
            p.append(n)
        assert min(p) + 1 < D // 20 or min(p) > D // 20
        if min(p) > D // 20:
            table[b, h] = p
    assert len(table) == 87 and len(rows("spin_grid")) == 87
    for r in rows("spin_grid"):
        v = table.pop((int(F(r["beta"]) * 20), int(F(r["field"]) * 20)))
        assert all(abs(float(r["p" + str(k)]) - n / D) < 2e-16 for k, n in enumerate(v))
        a, e = map(sum, zip(*(ent(n) for n in v)))
        assert abs(float(a) - float(r["H"])) < 2e-14
        order.append((v, a - e, a + e))
    assert all(
        sorted(p) == sorted(q) or l > u for (p, l, _), (q, _, u) in pairwise(order)
    )
    return [row[0] for row in order]


def structure(obs):
    x = sorted({0, D}.union(*map(set, obs)))
    assert min(b - a for a, b in pairwise(x)) > 4
    ix = {u: j for j, u in enumerate(x)}
    eq = []
    for r in obs:
        d = {}
        for v, n in zip(r, [1, -3, 3, -1]):
            d[ix[v]] = d.get(ix[v], 0) + n
        if any(d.values()):
            eq.append(d)
    if len(obs) == 87:
        assert (len(x), len(eq)) == (318, 80)
    return x, eq


def bound(data, p, q, z, sign):
    x, eq = data
    values = z["cum"]
    j = z["J"]
    prices = z["dual"]
    assert (
        sign == z["sign"]
        and len(values) == len(x)
        and (values[0], values[-1]) == (0, j)
    )
    assert len(prices) == len(eq) + 1 and max(map(abs, prices)) < 10**6 * D and j > 0
    drops = [0] * len(x)
    for cost, e in zip(prices[1:], eq):
        assert sum(n * values[k] for k, n in e.items()) == 0
        for i, n in e.items():
            drops[i] += n * cost
    price = prices[0]
    # Alternative expression: give the smaller block height m to the whole gap,
    # then add R on a suffix/prefix. Accumulate twice the larger triangular area.
    support = F(price, D)
    masspart = tiltpart = 0

    def H(u):
        return sign * (sum(max(w - u, 0) for w in q) - sum(max(w - u, 0) for w in p))

    for i in range(len(x) - 2, -1, -1):
        a, b = x[i : i + 2]
        price += drops[i + 1]
        h = b - a
        drop = values[i + 1] - values[i]
        assert 5 * drop * D > j * (h + 4) and drop * D < 6 * j * (h - 4)
        left, right = H(a), H(b)
        # In coordinates of 1/(29 j D).
        active = 5 * drop * D - h * j
        slope, rem = divmod(abs(right - left), h)
        assert rem == 0 and slope <= 4
        masspart += drop * (right + left)
        tiltpart += slope * active * (29 * h * j - active)
        c, d = sorted([left - price, right - price])
        # Split the dual at zero. Opposite signs produce two triangles.
        s = h * (c + d)
        if c >= 0:
            s *= 30
        elif d > 0:
            s = F(h * (30 * d * d - c * c), d - c)
        support += F(s, 10 * D * D)
    inner = F(masspart, 2 * j * D) + F(tiltpart, 290 * j * j * D * D) - F(1, 10**19)
    upper = support + F(1, 10**15)
    assert inner <= upper
    return inner, upper


def check():
    pp = grid()
    both = structure(pp)
    z = json.loads((base / "spin_proof.json").read_text())
    tests = rows("spin_intervals")
    assert len(z) == len(tests) == 86
    n = 0
    for i, (p, q) in enumerate(pairwise(pp)):
        r = tests[i]
        assert int(r["case"]) == i
        for s, mat in [("pair", structure([p, q])), ("all", both)]:
            proof = z[str(i)][s]
            if sorted(p) == sorted(q):
                assert r[s + "_tag"] == "tie" and proof == [] and i in (10, 36)
                continue
            a, b = bound(mat, p, q, proof[0], 1)
            c, d = bound(mat, p, q, proof[1], -1)
            assert a > F(1, 10**9)
            assert (
                c > F(1, 10**9)
                if r[s + "_tag"] == "reversible"
                else d < -F(1, 10**9) and r[s + "_tag"] == "protected"
            )
            for key, value, orient in [
                ("lo", -d, 1),
                ("inner_lo", -c, -1),
                ("inner_hi", a, 1),
                ("hi", b, -1),
            ]:
                delta = orient * (value - F(r[s + "_" + key]))
                assert 0 <= delta < F(1, 10**15), (key, value, delta)
            n += 2
    assert n == 336
    print(
        "87 retained tables, Shannon order, two ties and 336 signed spin certificates verified"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
