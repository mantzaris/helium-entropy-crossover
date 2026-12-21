"""Dependency-by-dependency audit and old-label counterfactuals."""

from pathlib import Path
import numpy as np, pandas as pd, os, sys, json, hashlib
from source import extract


def sig(p):
    return hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else ""


def trace(out):
    out.mkdir(exist_ok=False)
    base = Path("studies/physics")
    p5 = out.parent / "p5/results"
    p6 = out.parent / "fixed/results"
    old = base / "phase5/results"
    deps = []
    for phase, src in [(5, p5), (6, p6)]:
        prior = base / f"phase{phase}"
        for k in sorted(src.iterdir()):
            past = prior / "results" / k.name
            a, b = sig(past), sig(k)
            changed = []
            if k.suffix == ".csv" and a != b and a:
                x, y = map(pd.read_csv, [past, k])
                changed = [c for c in y if c not in x or not x[c].equals(y[c])]
            deps.append(
                [
                    phase,
                    k.name,
                    a,
                    b,
                    "new" if not a else "identical" if a == b else "recomputed",
                    " ".join(changed),
                ]
            )
        root = src.parent / ("art/figures" if phase == 5 else "figures")
        for k in sorted([*root.glob("*/*pdf"), *root.glob("*/points.csv")]):
            f = k.relative_to(root)
            a, b = sig(prior / "figures" / f), sig(k)
            deps.append(
                [phase, str(f), a, b, "identical" if a == b else "recomputed", ""]
            )
    pd.DataFrame(
        deps,
        columns=[
            "phase",
            "file",
            "old_sha256",
            "new_sha256",
            "status",
            "changed_fields",
        ],
    ).to_csv(out / "dependencies.csv", index=False)
    data = extract()
    h = np.array([float(r["h"]) for r in data])
    tab = lambda d, k: pd.read_csv(d / (k + ".csv"))
    np.testing.assert_allclose(
        tab(p5, "thermal_observations").path_ppm, h * 1e6, rtol=0, atol=2e-10
    )
    for k in [
        "robust.json",
        "tube.csv",
        "shell_hashes.json",
        "contrast_design.csv",
        "catalogue_roots.csv",
        "robust_interval.csv",
        "pressure_LOO.csv",
    ]:
        assert sig(old / k) == sig(p5 / k) != ""
    # Check every root and every sign separately from the absolute fitting cost.
    x, y = map(lambda d: tab(d, "crossed"), [old, p5])
    assert len(x) == 24 and x.drop(columns="C").equals(y.drop(columns="C"))
    assert min(y.lower_margin.iloc[:18]) > 0.0818
    g = tab(p5, "interval_checks").query("factor==1")
    assert sum(g.refined_ppm > 1) == 8 and sum(g.accepted) == 1
    g = tab(p5, "series_offsets")
    assert sum(g.necessary_pass) == 287 and len(g) == 2197
    assert np.all(tab(old, "series_offsets").necessary_pass == g.necessary_pass)
    # Confirm hull decisions by all triples with re-sorting at every offset.
    from itertools import combinations

    I, J, K = np.array(list(combinations(range(66), 3))).T
    u = np.array([float(r["Y"]) for r in data])
    w = np.array([r["pct"] / 100 for r in data])
    t = np.array([float(r["T"]) for r in data])
    key = np.array([r["source"] - 2 for r in data])
    margins = []
    for d in g.itertuples():
        a = t + np.array([d.Greywall, d.Wiebes, d.Phillips])[key] / 1000
        order = np.argsort(a)
        b = 1 / a[order]
        assert min(np.abs(np.diff(b))) > 0
        H = np.log(a * a * u * (1 - h + w))[order]
        G = np.log(a * a * u * (1 - h - w))[order]
        delta = G[J] - H[K] - (b[J] - b[K]) / (b[I] - b[K]) * (H[I] - H[K])
        assert (delta.max() <= 0) == d.necessary_pass
        margins.append([d.Greywall, d.Wiebes, d.Phillips, delta.max(), sum(delta > 0)])
    pd.DataFrame(margins, columns=["G", "W", "P", "max_log", "failed"]).to_csv(
        out / "offsets.csv", index=False
    )
    os.environ.update(
        P5_WORK=str(p5.resolve()), PHASE3_OUT=str((out / "tmp").resolve())
    )
    sys.path[:0] = [
        "studies/physics/phase5/src",
        "studies/physics/phase3/src",
        "studies/physics/src",
        "studies",
        "src",
        "scripts",
    ]
    import lab, witness5

    q = lab.data()[0]
    t0, y0, w0, _ = lab.adopted()
    np.testing.assert_allclose(t, t0, rtol=0, atol=1e-15)
    np.testing.assert_allclose(u, y0, rtol=1e-14)

    def profile(pair):
        # Minimal common symmetric loss with a box-constrained scalar gain.
        y = np.vstack([lab.heat(q, v, t, 10) for v in pair]) / u - 1 + h
        b = 0.0025
        s = w - b
        return max(
            np.max((abs(y) - b) / s),
            np.max((y.max(0)[:, None] - y.min(0)[None, :]) / (s[:, None] + s[None, :])),
        )

    orig, fresh = [json.loads((d / "selected.json").read_text()) for d in [old, p5]]
    items = []
    for k, r in orig.items():
        z = fresh[k]
        assert r["family"] == z["family"]
        costs = [profile(witness5.realize(i["family"], i["coeff"])) for i in [r, z]]

        def fetch(d, col):
            return float(tab(d, "required").set_index("pair").loc[k, col])

        assert abs(costs[1] - fetch(p5, "common_C")) < 2e-9
        diff = np.max(abs(np.array(r["coeff"]) - z["coeff"]))
        before, after = [tab(d, "shifts").set_index("pair").loc[k] for d in [old, p5]]
        if not diff:
            assert before.d0 == after.d0 and before.d50 == after.d50
        items.append(
            [
                k,
                diff,
                fetch(old, "common_C"),
                *costs,
                before.d0,
                after.d0,
                before.d50,
                after.d50,
            ]
        )
    pd.DataFrame(
        items,
        columns=[
            "pair",
            "coeff_inf",
            "old_C",
            "frozen_C",
            "new_C",
            "old_sharp",
            "new_sharp",
            "old_50",
            "new_50",
        ],
    ).to_csv(out / "selection.csv", index=False)
    print("Trace passed", len(deps), len(items))


if __name__ == "__main__":
    trace(Path(sys.argv[1]))
