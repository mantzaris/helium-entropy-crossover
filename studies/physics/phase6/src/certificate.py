"""Portable certificate verifier. Uses only integers and fractions for inequalities."""

from b6source import BASE, CONF, OUT, Q, DB, read, extract, save, dump
import json, sys, math, hashlib
from functools import lru_cache
from pathlib import Path

S = 10**100
N = 1024


def up(a, b):
    return -((-a) // b)


def upper(q, s=10**10):
    return up(q.numerator * s, q.denominator) / s


def lower(q, s=10**10):
    return (q.numerator * s // q.denominator) / s


@lru_cache(None)
def expbox(x):
    """Enclose exp(-x) after nine halvings using alternating sums and integer squaring."""
    assert isinstance(x, Q) and 0 <= x <= 100
    if x == 0:
        return S, S
    z = -x / 512
    v = w = Q(1)
    for i in range(1, 44):
        w = w * z / i
        v += w
    a, b = v * S, (v - w) * S
    l = a.numerator // a.denominator
    r = up(b.numerator, b.denominator)
    for _ in range(9):
        l = l * l // S
        r = up(r * r, S)
    assert 0 < l <= r < S
    return l, r


def bose(x):
    assert x >= 0
    if x == 0:
        return Q(1), Q(1)
    l, r = expbox(x)
    return x * x * Q(l * S, (S - l) ** 2), x * x * Q(r * S, (S - r) ** 2)


def parameters(data):
    v = [data[i] for i in CONF["rows"]]
    a = [Q(i, CONF["scale"]) for i in CONF["integers"]]
    d = Q(v[-1]["Y"])
    return [
        dict(
            id=r["i"],
            T=r["T"],
            source=r["source"],
            a=str(z),
            c=str(z * d / Q(r["Y"])),
            h=r["h"],
            commitment=r["hash"],
        )
        for z, r in zip(a, v)
    ]


def dual(p):
    assert [r["id"] for r in p] == CONF["rows"]
    beta = [1 / Q(r["T"]) for r in p]
    a = [Q(r["a"]) for r in p]
    c = [Q(r["c"]) for r in p]
    assert a == [Q(z, CONF["scale"]) for z in CONF["integers"]]
    assert all(x * y > 0 for x, y in zip(a, c)) and c[-1] == a[-1] < 0
    assert all(x > y for x, y in zip(beta, beta[1:])) and beta[0] < 3
    # For |Im z|<=1, sinh^2(a Re z/2)+sin^2(a Im z/2) increases in a.
    # The squared sinh ratio is analytic through zero. Cauchy on unit disks.
    m = sum(abs(y) * (x / beta[-1]) ** 2 for x, y in zip(beta, c))
    assert m < 1500
    ratios = [y * (x / beta[-1]) ** 2 for x, y in zip(beta, c)]
    factors = [(r.numerator, r.denominator) for r in ratios]
    steps = [expbox(x / N) for x in beta]
    lo = [S] * 8
    hi = lo.copy()
    unit = 10**25
    best = up(sum(c).numerator * unit, sum(c).denominator)
    pos = 0
    samples = []
    for n in range(1, 50 * N + 1):
        for i, (l, r) in enumerate(steps):
            lo[i] = lo[i] * l // S
            hi[i] = up(hi[i] * r, S)
        assert lo[0] > 0 and hi[-1] < S
        value = 0
        for i, (num, den) in enumerate(factors[:-1]):
            # R increases in exp(-bi E), decreases in exp(-bd E).
            x, y = (hi[i], lo[-1]) if num > 0 else (lo[i], hi[-1])
            value += up(unit * num * x * (S - y) ** 2, den * y * (S - x) ** 2)
        value += up(unit * c[-1].numerator, c[-1].denominator)
        if value > best:
            best = value
            pos = n
        if n % 128 == 0:
            samples.append(dict(E=n / N, upper=value / unit))
    chord = Q(best, unit) + m / (4 * N**2)
    tail = c[-1] + sum(
        v * Q(expbox((b - beta[-1]) * 50)[1], S) for b, v in zip(beta, ratios) if v > 0
    )
    assert max(chord, tail, sum(c)) < 0
    report = dict(
        grid_den=N,
        segments=50 * N,
        node_upper_scaled=best,
        node_unit=unit,
        node=pos,
        zero=str(sum(c)),
        cauchy_M=str(m),
        interpolation=str(m / (4 * N * N)),
        upper_closed=str(chord),
        tail_upper=str(tail),
        tail_start=50,
    )
    nom = sum(x * (1 - Q(y["h"])) for x, y in zip(a, p))
    bounds = {}
    for name in ("fixed", "uniform2", "shared"):
        b = Q(1, 400) if name == "shared" else Q(0)
        widths = [
            (Q(1, 50) if name == "uniform2" or r["source"] == 3 else Q(1, 100)) - b
            for r in p
        ]
        num = nom - b * abs(sum(a))
        den = sum(abs(x) * w for x, w in zip(a, widths))
        bounds[name] = dict(
            numerator=str(num),
            denominator=str(den),
            lower=str(num / den),
            floor=lower(num / den),
        )
    report["bounds"] = bounds
    return report, samples


def primal(data, model, scale=10**11):
    types = model["sources"]
    case = model["case"]
    g = Q(model["gain"])
    b = Q(1, 400) if case == "shared" else Q(0)
    assert abs(g) <= b and sorted(set(types)) == types
    a = [(Q(e), Q(w)) for e, w in model["atoms"]]
    assert a and all(e >= 0 and w > 0 for e, w in a)
    rows = []
    peak = Q(0)
    for r in data:
        if r["source"] not in types:
            continue
        i = r["i"]
        T = Q(r["T"])
        if case == "offset":
            T += Q(CONF["shifts_mK"][r["source"] - 2], 1000)
        h = Q(r["h"])
        w = Q(1, 50) if case == "uniform2" else Q(r["pct"], 100) - b
        # Enclose each atom contribution on a common integer lattice before summing.
        ll = rr = 0
        U = 10**40
        for e, y in a:
            p, q = bose(e / T)
            p *= y * U
            q *= y * U
            ll += p.numerator // p.denominator
            rr += up(q.numerator, q.denominator)

        def residual(s):
            return (Q(s, U) / Q(r["Y"]) - (1 + g - h)) / w

        x, z = residual(ll), residual(rr)
        assert 0 <= z - x < Q(1, 10**30)
        val = max(abs(x), abs(z))
        peak = max(val, peak)
        rows.append(
            dict(
                model=model["name"],
                i=i,
                source=r["source"],
                Tmodel=float(T),
                w=float(w),
                gain=float(g),
                low=lower(x, scale),
                high=upper(z, scale),
                upper=upper(val, scale),
                key=r["hash"],
            )
        )
    assert rows and len(rows) == model["count"]
    return upper(peak, scale), rows


def verify(base, source=None):
    pack = json.loads((base / "certificate.json").read_text())
    proof, _ = dual(pack["coeff"])
    assert proof == pack["continuum"]
    by = read(base / "source_crosswalk.csv")
    for z in pack["coeff"]:
        r = by[z["id"]]
        assert r["hash"] == z["commitment"] and r["T"] == z["T"] and r["h"] == z["h"]
    known = read(base / "atom_checks.csv")
    if source:
        data = extract(source)
        assert parameters(data) == pack["coeff"]
        assert [v["hash"] for v in data] == [r["hash"] for r in by]
    for m in pack["witnesses"]:
        facts = [r for r in known if r["model"] == m["name"]]
        assert len(facts) == m["count"] and all(
            Q(y) > 0 and Q(x) >= 0 for x, y in m["atoms"]
        )
        assert max(float(r["upper"]) for r in facts) == m["upper"]
        assert all(
            by[int(r["i"])]["hash"] == r["key"] and float(r["low"]) <= float(r["high"])
            for r in facts
        )
        if source:
            u, calc = primal(data, m)
            assert (
                u == m["upper"]
                and [{k: str(v) for k, v in r.items()} for r in calc] == facts
            )
    print(
        "Integer continuum proof plus",
        len(known),
        "row checks",
        ("recomputed from source" if source else "verified as receipts only"),
    )
    print("Dual bounds", [(k, v["floor"]) for k, v in proof["bounds"].items()])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    verify(OUT, Path(sys.argv[1]) if len(sys.argv) > 1 else None)
