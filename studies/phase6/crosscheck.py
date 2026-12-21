"""Independent joins and exact rational regressions on portable, derived records only."""

from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
from statistics import median
from indexing import read

studies = Path(__file__).resolve().parents[1]
B = studies / "physics/phase6/results"
M = studies / "mathematics/phase6/results"


def solve(xt, y):
    # Eliminate normal equations over the exact displayed decimals.
    cols = list(zip(*xt))
    mat = [[sum(a * b for a, b in zip(x, z)) for z in cols + [y]] for x in cols]
    for j in range(len(cols)):
        assert mat[j][j] > 0
        mat[j] = [x / mat[j][j] for x in mat[j]]
        for i in range(len(cols)):
            if i != j:
                mat[i] = [x - mat[i][j] * w for x, w in zip(mat[i], mat[j])]
    return [row[-1] for row in mat]


def pressure():
    pairs = [
        r
        for r in read(studies / "physics/phase4/results/paired.csv")
        if r["grid"] == "reported" and r["selected"] == "1" and int(r["P"]) != 250
    ]
    y = {(r["method"], int(r["P"])): r for r in pairs}
    assert len(y) == len(pairs) == 61
    loc = [r for r in read(M / "path_checks.csv") if r["pct"] == "100"]
    assert len(loc) == len(y)
    raw = []
    for a in loc:
        b = y[a["method"], int(a["P"])]
        assert (
            b["crossing"] == "1"
            and a["peak"] == b["peak"]
            and a["bracket"] == b["inside"]
        )
        assert (int(b["lo"]) <= int(a["peak"]) <= int(b["hi"])) == (
            b["inside"] == "True"
        )
        raw.append(abs(Q(b["root"]) * 1000 - 10 * int(a["peak"])))
    assert round(float(median(raw)), 1) == 190.1
    ref = {
        (r["method"], Q(r["P_atm"]) * 100, int(r["columns"])): Q(r["residual_mK"])
        for r in read(B / "folds.csv")
    }
    diffs = []
    for m in sorted({k for k, p in y}):
        group = [r for r in pairs if r["method"] == m]
        assert len(group) == (21 if m == "rbf" else 20)
        for size in [2, 3]:
            X = [[Q(1), Q(r["P"]), Q(r["peak"])][:size] for r in group]
            yy = [Q(r["root"]) for r in group]
            errors = []
            for j, x in enumerate(X):
                c = solve(X[:j] + X[j + 1 :], yy[:j] + yy[j + 1 :])
                res = 1000 * (sum(a * w for a, w in zip(x, c)) - yy[j])
                diffs.append(abs(ref.pop((m, x[1], size)) - res))
                errors.append(abs(res))
            (row,) = [
                r
                for r in read(B / "pressure.csv")
                if r["method"] == m and int(r["columns"]) == size
            ]
            assert abs(Q(row["mae_mK"]) - sum(errors) / len(group)) < Q(1, 10**8)
    assert not ref and len(diffs) == 122 and max(diffs) < Q(1, 10**8)
    print(
        "61 linked pressure paths and 122 independent exact OLS errors. Max difference (mK)",
        float(max(diffs)),
    )


def records():
    s = read(B / "source_crosswalk.csv")
    rows = read(B / "contact_rows.csv")
    assert len(rows) == len(s) == 66
    for v, a in zip(rows, s):
        assert (v["source"], v["i"], v["key"]) == (a["source"], a["i"], a["hash"])
        assert Q(v["Tmodel"]) == Q(a["T"]) and Q(v["w"]) == Q(a["pct"]) / 100
        assert Q(v["low"]) <= Q(v["high"]) and max(
            abs(Q(v["low"])), abs(Q(v["high"]))
        ) <= Q("1.37847144720810")
    t = [
        r
        for r in read(B / "failed_triples.csv")
        if r["case"] == "fixed" and r["path"] == "1"
    ]
    used = Counter(int(r[k]) for r in t for k in ["first", "middle", "last"])
    assert len(t) == 143 and Counter(r["span"] for r in t) == {
        "GP": 3,
        "GW": 83,
        "GWP": 57,
    }
    assert all(
        used[int(r["i"])] == int(r["uses"]) for r in read(B / "row_participation.csv")
    )
    a = read(studies / "physics/phase5/results/independent_thermal.csv")
    assert (
        Q(".922400")
        < Q(next(r["upper_ppm"] for r in a if r["pair"] == "uniform"))
        < Q(".922401")
    )
    for r in read(B / "window_shifts.csv"):
        calc = 1000 * (Q(r["plus"]) - Q(r["minus"]))
        assert abs(calc - Q(r["delta_mK"])) < Q(1, 10**10)
        assert abs(calc) > Q(r["error_mK"]) or r["resolved"] == "False"
    print(
        "66 source keys and contact margins, 143 triple memberships, earlier uniform bound and root differences checked"
    )


def historical():
    old = read(studies / "mathematics/phase3/results/regimes.csv")
    groups = read(M / "prior_counts.csv")
    assert len(old) == 4860 and len(groups) == 36
    for r in groups:
        g = [s for s in old if (r["mode"], r["group"]) == (s["mode"], s["group"])]
        assert len(g) == int(r["n"])
        for k in ["unique", "multiple", "incompatible"]:
            assert sum(s["status"] == k for s in g) == int(r[k])
        assert sum(int(s["bad"]) for s in g) == int(r["attempts_failed"])
    maj = {
        (r["P"], r["method"], r["peak"], r["mask"]): r["order"]
        for r in read(studies / "mathematics/phase4/results/majorization.csv")
    }
    for s in read(M / "next_pairs.csv"):
        assert s["order"] == maj[s["P"], s["method"], s["peak"], s["mask"]]
    print("4,860 historical regimes and 202 next-step orders checked")


def cross():
    pressure()
    records()
    historical()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cross()
