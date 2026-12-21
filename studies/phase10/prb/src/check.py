"""Independent three-point checks, covering witnesses and continuum proof."""

from itertools import combinations
from pathlib import Path
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import csv, json, sys
from source import OLD, extract
import quadratic


def failures(folder, case, scale):
    with (folder / "failed_triples.csv").open() as f:
        return {
            tuple(int(r[k]) for k in ("first", "middle", "last"))
            for r in csv.DictReader(f)
            if r["case"] == case and int(r["path"]) == scale
        }


def analysis(folder, out):
    d = extract()
    info = []
    events = failures(OLD, "fixed", 1)
    with localcontext() as ctx:
        ctx.prec = 58
        for case in ("fixed", "offset", "uniform2", "shared"):
            for scale in (0, 1, 2):
                v = []
                for r in d:
                    t = D(r["T"])
                    if case == "offset":
                        t += D((-1, 1, 0)[r["source"] - 2]) / 1000
                    w = D(2 if case == "uniform2" else r["pct"]) / 100
                    g = D(".0025") if case == "shared" else D(0)
                    y = t * t * D(r["Y"])
                    q = 1 - g - scale * D(r["h"])
                    v.append(
                        (1 / t, r["i"], (y * (q - w + g)).ln(), (y * (q + w - g)).ln())
                    )
                v.sort(reverse=True)
                found = set()
                smallest = D("Infinity")
                worst = D("-Infinity")
                for a, b, c in combinations(v, 3):
                    # Signed log chord, evaluated after multiplying out its denominator.
                    u = (
                        (a[0] - c[0]) * b[2]
                        - (b[0] - c[0]) * a[3]
                        - (a[0] - b[0]) * c[3]
                    ) / (a[0] - c[0])
                    ids = a[1], b[1], c[1]
                    if u > 0:
                        found.add(ids)
                    if u > worst:
                        worst = u
                        at = ids
                    smallest = min(smallest, abs(u))
                assert smallest > D("1e-12") and found == failures(folder, case, scale)
                if case == "fixed":
                    assert found == events
                info.append(
                    dict(
                        case=case,
                        scale=scale,
                        failed=len(found),
                        minimum_abs=str(smallest),
                        worst=str(worst),
                        arg=at,
                    )
                )
    assert len(events) == 143
    disjoint = [
        {0, 8, 9},
        {1, 25, 26},
        {12, 17, 19},
        {28, 33, 35},
        {36, 40, 41},
        {43, 47, 48},
        {49, 52, 54},
    ]
    extra = [{55, 56, 58}, {55, 56, 60}, {58, 59, 60}]
    assert all(tuple(sorted(x)) in events for x in disjoint + extra)
    assert len(set.union(*disjoint)) == 21 and not set.intersection(*extra)
    assert set.union(*extra).isdisjoint(set.union(*disjoint))
    cover = {9, 17, 25, 33, 40, 47, 52, 55, 58}
    assert all(set(x) & cover for x in events) and len(cover) == 9
    deleted = [sum(i not in x for x in events) for i in range(66)]
    assert min(deleted) == deleted[33] == 107
    out.mkdir(parents=True, exist_ok=True)
    (out / "triples.json").write_text(
        json.dumps(
            dict(
                scenarios=info,
                disjoint=list(map(sorted, disjoint)),
                cluster=list(map(sorted, extra)),
                cover=sorted(cover),
                single_deletion_remaining=deleted,
            ),
            indent=2,
        )
        + "\n"
    )
    # Exact changes of certificates for alternative roundings, including the same primal.
    p = json.loads((folder / "contact.json").read_text())
    variants = []
    for n in [12, 15, 18, 21, 24]:
        r = [x | dict(h=str(D(x["h"]).quantize(D(1).scaleb(-n)))) for x in d]
        q, _ = quadratic.lower(r, p["coeff"])
        lim, _ = quadratic.check_atoms(r, p["atoms"], 17)
        assert q <= lim
        variants.append(
            dict(
                decimals=n,
                lower_floor_1e17=int(q * 10**17),
                upper_ceil_1e17=int(lim * 10**17),
            )
        )
    (out / "rounding.json").write_text(json.dumps(variants, indent=2) + "\n")


if __name__ == "__main__":
    out = Path(sys.argv[1])
    src = out.parent / "fixed/results"
    quadratic.main(src, out)
    analysis(src, out)
