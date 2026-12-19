"""Secondary controls on the reference only. No tuning of the frozen test."""

import pandas as pd, numpy as np
from scipy.optimize import brentq
from scipy.special import xlogy
from helium_entropy.physics import state, KB, response
from helium_entropy.sources import RES, write, TEMPS
from helium_entropy.forward import encode, shannon, baseline
from helium_entropy.library import learn
from helium_entropy.comparison import loadlib
from helium_entropy.learned import Fit, Shape
from helium_entropy.decisions import maximum
from helium_entropy.trajectory import path_dir, read
from helium_entropy import protocol
from scipy.stats import spearmanr


def run():
    rows = []
    alt = []
    l, chosen = loadlib()
    try:
        lib = learn(4, name="F5")
        f5 = Shape(lib)
        failure = ""
    except Exception as exc:
        f5 = None
        failure = type(exc).__name__ + " " + str(exc)
    for t in TEMPS:
        z = state(250, t)
        p = z.p
        ix, f, m, _ = encode(z)
        r, a = shannon(f, m)
        try:
            u, b = shannon(f, m, z.D[ix] / z.D.sum())
        except ArithmeticError:
            u = np.full_like(r, np.nan)
        legacy, a = baseline(z, "F7", support="legacy")
        mask = p >= 1e-13
        rec = chosen[t - 35]["r"]
        s = Fit(z, Shape(l), support="legacy").evaluate(chosen[t - 35]["b"])

        def occ(inv):
            return 1 / np.expm1(z.E * inv)

        # Match the exact continuous energy density, not the midpoint energy of the histogram.
        inv = brentq(
            lambda v: KB * ((z.D * occ(v)) @ z.E) / z.energy - 1, 0.5 / z.T, 1.5 / z.T
        )
        x = z.D * occ(inv)
        bose = x / x.sum()
        n = occ(inv)
        S = lambda n: np.log1p(n) + xlogy(n, 1 + 1 / n)
        split = KB * (0.3 * z.D @ S(n) + 0.7 * z.D @ S(n))
        s0 = KB * z.D @ S(n)
        assert abs(split / s0 - 1) < 1e-14
        rows.append(
            dict(
                t=t,
                theta=inv,
                T_eff=1 / inv,
                ratio=x.sum() / z.N,
                free_tv=abs(bose - p).sum() / 2,
                entropy_rel=s0 / z.s - 1,
                energy_rel=KB * (x @ z.E) / z.energy - 1,
                split_error=split / s0 - 1,
                prior_equivalence_tv=abs(u - r).sum() / 2,
                discarded=p[~mask].sum(),
                physical=int(ix.sum()),
                legacy=int(mask.sum()),
                legacy_shannon=abs(legacy - p).sum() / 2,
                physical_shannon=abs(p[ix] - r).sum() / 2,
                physical_rbf=abs(p[ix] - rec).sum() / 2,
                legacy_rbf=(abs(p[mask] - s["r"]).sum() + p[~mask].sum()) / 2
                if s
                else np.nan,
                maxon10=z.maxon[0],
                maxon15=z.maxon[1],
                maxon20=z.maxon[2],
            )
        )
        if f5:
            v = Fit(z, f5, "F5").optimize(limit=60)
            alt.append(
                dict(
                    t=t,
                    valid=v is not None,
                    score=v["score"] if v else np.nan,
                    tv=v["q"][0] if v else np.nan,
                )
            )
        else:
            alt.append(dict(t=t, valid=False, reason=failure))
    write(RES / "support.csv", rows)
    write(RES / "f5_screen.csv", alt)
    print(failure)
    checks = []
    for method in ["rbf", "chebyshev", "bspline"]:
        t = pd.read_csv(RES / "terms.csv")
        ref = t[t.method == "rbf"]
        for term in [3, 5]:
            for var in ["contribution", "rotated", "beta"]:
                u = ref[ref.term == term].set_index("t")[var]
                v = t[(t.term == term) & (t.method == method)].set_index("t")[var]
                b = pd.concat([u, v], axis=1).reindex(range(10, 211))
                for label, d in [
                    ("level", b),
                    ("difference", b.diff()),
                    ("smooth5", b.rolling(5, center=True).mean()),
                ]:
                    d = d.dropna()
                    checks.append(
                        dict(
                            term=term,
                            quantity=var,
                            version=label,
                            comparison=method,
                            n=len(d),
                            spearman=spearmanr(*d.values.T).statistic,
                        )
                    )
    write(RES / "correlations.csv", checks)
    # A failed one-state order condition also blocks a common generator on any larger set.
    h = pd.read_csv(RES / "feasibility.csv")
    sets = []
    for (feature, support), g in h.groupby(["feature", "support"]):
        for count in [2, 5, 86]:
            for i in range(87 - count):
                q = g.sort_values("t").iloc[i : i + count]
                sets.append(
                    dict(
                        feature=feature,
                        support=support,
                        start=i + 35,
                        count=count,
                        numeric_obstructions=(q.status == 2).sum(),
                        explicit_witness=bool(q.packed.notna().any()),
                    )
                )
    write(RES / "shared.csv", sets)
    d = pd.DataFrame(rows)
    print(d[["prior_equivalence_tv", "discarded", "energy_rel", "free_tv"]].abs().max())
    assert d.energy_rel.abs().max() < 1e-10


if __name__ == "__main__":
    run()
