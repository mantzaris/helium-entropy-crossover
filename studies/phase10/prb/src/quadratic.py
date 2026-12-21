"""Independent continuum proof. No imports from either earlier certificate engine.
Decimal.exp (correct rounding) encloses node exponentials. All subsequent bounds use
integer quotients or rational arithmetic. Check all witness inequalities separately.
"""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json, csv, sys
from source import extract, OLD

S = 10**110
U = 10**35


def ceil(x, y):
    return -(-x // y)


@lru_cache(None)
def em(x):
    assert x >= 0
    with localcontext() as ctx:
        ctx.prec = 100
        v = -Decimal(x.numerator) / Decimal(x.denominator)
        a = F(v.next_minus().exp().next_minus()) * S
        b = F(v.next_plus().exp().next_plus()) * S
    return a.numerator // a.denominator, ceil(b.numerator, b.denominator)


def continuum(p, rows):
    beta = [1 / F(r["T"]) for r in p]
    c = [F(r["c"]) for r in p]
    assert len(p) == 8 and 3 > max(beta) and min(beta) > 1 and c[-1] < 0
    assert all(x > y for x, y in zip(beta, beta[1:]))
    t = [ci * (b / beta[-1]) ** 2 for ci, b in zip(c, beta)]
    m = sum(map(abs, t))

    @lru_cache(None)
    def point(x):
        if not x:
            s = sum(c) * U
            return s.numerator // s.denominator, ceil(s.numerator, s.denominator)
        b = [em(x * r) for r in beta]
        lo = hi = 0
        for j, h in enumerate(t):
            v, w = b[j]
            z, r = b[-1]
            if h < 0:
                v, w, z, r = w, v, r, z
            lo += (
                U * h.numerator * v * (S - r) ** 2 // (h.denominator * r * (S - v) ** 2)
            )
            hi += ceil(
                U * h.numerator * w * (S - z) ** 2, h.denominator * z * (S - w) ** 2
            )
        assert 0 <= hi - lo < 100
        return lo, hi

    def interval(a, b, k=0):
        assert k < 42
        z = (a + b) / 2
        v = [point(i) for i in (a, z, b)]
        left, mid, right = [q[0] for q in v]
        # Twice the interpolant in [-1,1] at the lower nodes.
        A = left + right - 2 * mid
        B = right - left
        top = max(left, mid, right)
        if A < 0 and abs(B) < -2 * A:
            top = max(top, mid + ceil(B * B, -8 * A))
        # |cardinal basis| <= 1. Remainder from unit disks and |u^3-u|<=1.
        error = sum(h - l for l, h in v)
        rest = m * ((b - a) / 2) ** 3 * U
        val = top + error + ceil(rest.numerator, rest.denominator)
        if val < 0:
            rows.append([str(a), str(b), k, val])
        else:
            interval(a, z, k + 1)
            interval(z, b, k + 1)

    for j in range(50):
        interval(F(j), F(j + 1))
    tail = c[-1] + sum(
        h * F(em(50 * (b - beta[-1]))[1], S) for h, b in zip(t, beta) if h > 0
    )
    assert tail < 0 and sum(c) < 0 and all(r[3] < 0 for r in rows)
    assert all(j[1] == k[0] for j, k in zip(rows, rows[1:]))
    return dict(
        at_zero=str(sum(c)),
        tail=str(tail),
        scale=U,
        largest=max(r[3] for r in rows),
        cells=len(rows),
        depth=max(r[2] for r in rows),
        M=str(m),
    )


def check_atoms(data, model, places):
    peak = F(0)
    intervals = []
    for i, r in enumerate(data):
        if r["source"] not in model["sources"]:
            continue
        t = F(r["T"])
        if model["case"] == "offset":
            t += F([-1, 1, 0][r["source"] - 2], 1000)
        u = F(r["pct"], 100)
        if model["case"] == "shared":
            u -= F(1, 400)
        if model["case"] == "uniform2":
            u = F(1, 50)
        gain = F(model["gain"])
        assert abs(gain) <= (F(1, 400) if model["case"] == "shared" else 0)
        sides = [F(0), F(0)]
        for e, w in model["atoms"]:
            q = F(e) / t
            assert q >= 0 and F(w) > 0
            for j, a in enumerate(em(q)):
                sides[j] += F(w) * (q**2 * F(a * S, (S - a) ** 2) if q else 1)
        l, h = [(v / F(r["Y"]) + F(r["h"]) - 1 - gain) / u for v in sides]
        assert 0 <= h - l < F(1, 10**70)
        val = max(abs(l), abs(h))
        peak = max(peak, val)
        intervals.append((i, float(l), float(h)))
    assert len(intervals) == model["count"]
    return F(ceil(peak.numerator * 10**places, peak.denominator), 10**places), intervals


def lower(data, p):
    top = bottom = F(0)
    for r in p:
        j = data[r["id"]]
        a = F(r["a"])
        assert j["T"] == r["T"] and F(r["c"]) == a * F(data[60]["Y"]) / F(j["Y"])
        top += a * (1 - F(j["h"]))
        bottom += abs(a) * F(j["pct"], 100)
    return top / bottom, bottom


def main(folder, out):
    out.mkdir(parents=True, exist_ok=False)
    data = extract()
    obj = json.loads((folder / "contact.json").read_text())
    proof = json.loads((folder / "certificate.json").read_text())
    prior = json.loads((OLD / "contact.json").read_text())
    results = {}
    for name, record in [("refined", obj), ("coarse", proof), ("former", prior)]:
        cells = []
        log = continuum(record["coeff"], cells)
        with (out / (name + "_quadratic.csv")).open("w") as h:
            w = csv.writer(h, lineterminator="\n")
            w.writerow(["left", "right", "depth", "upper_scaled"])
            w.writerows(cells)
        val, den = lower(data, record["coeff"])
        log.update(ratio=str(val), denominator=str(den))
        if name == "refined":
            assert val == F(obj["proof"]["ratio"])
            assert F(str(obj["proof"]["lower"])) <= val
        elif name == "former":
            assert val > F(str(prior["atoms"]["upper"]))
        else:
            assert val == F(proof["continuum"]["bounds"]["fixed"]["lower"])
        if "atoms" in record:
            upper, checks = check_atoms(data, record["atoms"], 14)
            if name == "refined":
                assert val <= upper == F(str(record["atoms"]["upper"]))
                log["inactive_max"] = max(
                    abs(v)
                    for i, v, _ in checks
                    if i not in {r["id"] for r in record["coeff"]}
                )
            log["upper"] = str(upper)
        print(name, log["cells"], log["largest"] / U, float(val), flush=True)
        results[name] = log
    for model in proof["witnesses"]:
        upper, _ = check_atoms(data, model, 11)
        assert upper == F(str(model["upper"]))
    (out / "independent.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
