"""Read the ten LaTeX tables independently of figure and result generators. Run at checkout root."""

import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("studies/phase9")
PAPERS = Path("papers")


def data(track, name):
    return pd.read_csv(
        ROOT / track / "results" / (name + ".csv"), float_precision="round_trip"
    )


def verify(key, doc, expected):
    text = (PAPERS / key / (doc + ".tex")).read_text()
    tables = re.findall(r"\\begin\{tabular\}.*?\\end\{tabular\}", text, re.DOTALL)
    if len(tables) != len(expected):
        raise ValueError((key, doc, len(tables)))
    count = 0
    for section, rows in zip(tables, expected, strict=True):
        body = section.split(r"\midrule", 1)[1].split(r"\bottomrule", 1)[0]
        for line, samples in zip(
            (s for s in body.splitlines() if "&" in s), rows, strict=True
        ):
            # Strip the abscissa/label. A pair in one table cell supplies two numbers.
            tokens = re.findall(r"-?(?:\d+\.\d+|\.\d+|\d+)", line.split("&", 1)[1])
            for token, sample in zip(tokens, samples, strict=True):
                tolerance = 0.500001 * 10 ** (-len(token.partition(".")[2]))
                if not abs(float(token) - sample) <= tolerance:
                    raise ValueError((key, doc, line, sample, token))
                count += 1
    print(key, doc, len(tables), "tables", count, "numerical entries")
    return count


def entropy():
    def read(name):
        return data("physica_a", name)

    axis = [1, 1.5, 2, 3, 5, 10, np.inf]
    picked = read("native").pivot(index="atm", columns="order", values="peak")
    main = picked.loc[[0.1, 2.5, 10, 20], axis].values.tolist()
    main.append(
        read("frozen").query("kind=='linear' & width==0.015625 & phase==0").peak.values
    )
    total = verify("PhysicaA", "main", [main])
    counts = (
        read("ramps")
        .query("eps==1e-11")[
            ["pairs", "early", "late", "single", "unresolved", "remaining_fail"]
        ]
        .sum()
        .tolist()
    )
    c = read("certificate")
    counts += [
        len(c.query("candidates==1 & alpha_r<inf")),
        sum(c.left_cK != c.right_cK),
        sum(np.isinf(c.alpha_r)),
    ]
    slope = (
        read("slope").query("kind=='linear'")[["pred_slope", "fd_slope"]].values.T
        * 1000
    )
    pred = (
        read("forecast")
        .query("held==1")
        .groupby("order")[["flat_mK", "err_mK", "bound_mK"]]
        .mean()
        .loc[axis]
        .values.T
    )
    return total + verify(
        "PhysicaA", "supplement", [[[v] for v in counts], slope, pred]
    )


def pulse():
    def read(name):
        return data("cryogenics", name)

    windows = read("budget").query("case=='windows' and source=='Greywall'")
    df = read("operating").query("method=='scaled'")
    main = []
    for row in windows.itertuples():
        g = df[(df.a == row.a) & (df.b == row.b)].set_index("source")
        main.append(
            [
                *g.loc[["Greywall", "Wiebes", "Phillips"], "Q"],
                np.ptp(g.final_K) * 1000,
                row.positive_mK,
            ]
        )
    total = verify("Cryogenics", "main", [main])
    heat = read("replay")[["Greywall", "Wiebes", "Phillips", "span_pct"]].values
    paths = read("paths")[
        ["DB_mJ", "svp_work_mJ", "DeltaU_frozen_mJ", "local_Cs_minus_Cv_mJ"]
    ].values
    points = read("lipschitz").query("eta==.001")
    sites = []
    for _, g in points.groupby(["a", "b"], sort=False):
        one = g[g.method == "median"].iloc[0]
        two = g[g.method == "split"].iloc[0]
        sites.append([one.site1, two.site1, two.site2, one.Lmax, two.Lmax])
    return total + verify("Cryogenics", "supplement", [heat, paths, sites])


def radial():
    def read(name):
        return data("normal_density", name)

    d = read("replay").query("n==16")
    thermal = d[d.s == 0.001][["Cv_J_m3K", "rho_kg_m3", "ppm"]].copy()
    thermal["large"] = d[d.s == 0.01].ppm.values
    changes = read("restrictions").query("kind=='linear' and s==.01 and n!=4")
    return verify("JLTP", "main", []) + verify(
        "JLTP",
        "supplement",
        [thermal.values, changes[["ppm70", "max_shift_mK"]].values],
    )


if __name__ == "__main__":
    print(
        entropy() + pulse() + radial(), "entries verified within half a displayed unit"
    )
