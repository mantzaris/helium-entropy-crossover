"""Derived cross-checks. Preserve the unresolved numerical sign decisions."""

from ranking import *
from fractions import Fraction as Q


def example():
    p = [Q(x, 100) for x in [28, 2, 70]]
    q = [Q(x, 100) for x in [36, 32, 32]]
    ans = []
    for extra in [[], [Q(15, 100)], [Q(85, 100)], [Q(15, 100), Q(85, 100)]]:
        X = sorted(set([0, 1] + p + q + extra))
        b = [sum(x >= t for x in p) - sum(x >= t for x in q) for t in X[1:]]
        ans.append(
            min(
                sum((v - u) ** 2 * abs(c - t) / 4 for u, v, c in zip(X, X[1:], b))
                for t in b
            )
        )
    assert ans == [Q(k, 20000) for k in (932, 763, 932, 597)]
    return ans


def main():
    x = np.linspace(0, 1, 1025)
    g = (
        (1 - np.cos(18 * np.pi * x)) / (36 * np.pi)
        - (1 - np.cos(14 * np.pi * x)) / (28 * np.pi)
    ) / (36 * np.pi)
    v = np.sin(2 * np.pi * x) * np.cos(16 * np.pi * x) / (36 * np.pi)
    a = (
        2 * np.cos(2 * np.pi * x) * np.cos(16 * np.pi * x)
        - 16 * np.sin(2 * np.pi * x) * np.sin(16 * np.pi * x)
    ) / 36
    csv(OUT / "analytic.csv", dict(u=x, perturb=g, slope=v, curvature=1 - a))
    dump(OUT / "endpoint.json", dict(exact=[str(s) for s in example()]))
    d = pd.read_csv(OUT / "margins.csv")
    p = pd.read_csv(OUT / "comparisons.csv")
    r = pd.read_csv(OUT / "regimes.csv")
    # Conservative outer rank range and constructive minimum displacement from a different top.
    z = d[d.status == "possible"].copy()
    z["lower"] = np.where(z.planted_gap < -1e-9, z.truth_rank - 1, 0)
    z = z.groupby(["group", "id", "mode"], as_index=False).lower.max()
    a = r.merge(z, how="left")
    assert (a.lower.dropna() <= a.displacement.dropna()).all()
    a["resolved"] = a.lower == a.displacement
    csv(
        OUT / "rank_bounds.csv",
        a[["group", "id", "mode", "lower", "displacement", "resolved", "status"]],
    )
    # Confirm exact permutation ties in the spin grid separately.
    spin = pd.read_csv(OUT / "spin.csv")
    z = np.arange(4) - 1.5
    for i, t in spin[spin.tag == "open"].iterrows():
        b = [
            np.sort(-r * z**2 + h * z)
            for r, h in [(t.beta0, t.field0), (t.beta1, t.field1)]
        ]
        assert max(abs(np.diff(b[0]) - np.diff(b[1]))) < 1e-13
    # Longitudinal scan at the selected probe positions.
    u = pd.read_csv(OUT / "graph_probes.csv")
    assert np.isfinite(u[["width", "outer"]]).all().all()
    counts = r[r.group.str.startswith("count")].copy()
    counts["N"] = counts.group.str.slice(5).astype(int)
    counts["accepted"] = counts.status != "incompatible"
    orig = pd.read_csv(BASE / "results/counts.csv")
    counts = counts.merge(
        orig, left_on=["N", "id"], right_on=["N", "rep"], suffixes=("", "_old")
    )
    assert np.max(abs(counts.min_eps - counts.min_eps_old)) < 1e-10
    csv(
        OUT / "sample.csv",
        counts.groupby(["N", "mode"])
        .agg(
            unique=("status", lambda z: (z == "unique").sum()),
            admissible=("accepted", "sum"),
            hit=("hit", "sum"),
            median_residual=("min_eps", "median"),
        )
        .reset_index(),
    )
    f = pd.read_csv(OUT / "summary.csv")
    assert not f.unresolved.sum()
    assert np.isfinite(d[["lo", "hi"]]).all().all() and min(d.hi - d.lo) > -1e-9
    assert min(p.upper - p.inner_hi) > -1e-9 and min(p.inner_lo - p.lower) > -1e-9
    cases = []
    for g in ["small", "path", "graph"]:
        y = r[r.group == g].pivot(index="id", columns="mode", values="status")
        for i, b in y.iterrows():
            if b.C == "multiple" and b.D == "unique":
                cases.append(dict(group=g, id=i))
    csv(OUT / "changed.csv", cases)


if __name__ == "__main__":
    main()
