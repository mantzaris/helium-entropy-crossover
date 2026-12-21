"""Numerical readback for the nine changed vector plates, separate from the render tests."""

import json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq

root = Path("studies/phase10")
p5 = root / "prb/results/p5"
fixed = root / "prb/results/fixed"


def read(folder, name):
    return pd.read_csv(folder / (name + ".csv"), float_precision="round_trip")


def points(tag):
    return read(root / "prb/figures" / ("PHYS-P" + tag), "points")


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=3e-12, atol=1e-12, equal_nan=True)


def test_search_plates():
    p = points("5-F02")

    def xy(panel, label, x, y):
        q = p[(p.panel == panel) & (p.series == label)]
        close(q.x, x)
        close(q.y, y)

    t = read(p5, "thermal_observations")
    for k, name in enumerate(["Greywall", "Wiebes", "Phillips"], 2):
        d = t[t.key == k]
        xy("A", name, d["T"], d.native_pct)
    d = read(p5, "thermal_reference")
    xy("B", "Corrected fit", d["T"], d.fit_pct)
    xy("B", "Shared calculation", d["T"], d.shared_calc_pct)
    g = read(p5, "benchmark_thermal")
    for k, l in [
        ("original", "Original"),
        ("D1", "D = 1"),
        ("uniform", "Earlier 1 ppm"),
    ]:
        d = g[g.pair == k]
        xy("C", l, d["T"], d.signed_ppm)
    s = read(root / "prb/results/trace", "offsets")
    for lab in ["Common offset", "One per series"]:
        d = s if lab.startswith("One") else s.query("G==W and W==P")
        r = d[["G", "W", "P"]].abs().max(axis=1)
        xy(
            "D",
            lab,
            sorted(r.unique()),
            [100 * d.loc[r <= u, "max_log"].min() for u in sorted(r.unique())],
        )
    p = points("5-F03")
    a = (
        read(p5, "allowances")
        .query("model=='common' and ppm_limit==100")
        .set_index(["family", "E_limit", "C_limit"])
    )
    for z in p[p.panel.isin(["A", "B"])].itertuples():
        d = a.loc[("native" if z.panel == "A" else "smooth", z.x, z.y)]
        assert (z.n_pairs, z.n_unique) == (d.distinct_pairs, d.distinct_spectra)
        close(z.value_mK, d.S0 if z.n_pairs else np.nan)
    d = (
        read(p5, "achieved_frontier")
        .query("pool=='all' and limit==100")
        .sort_values("E")
    )
    for k, label in [("5", "≥5 mK"), ("20", "≥20 mK"), ("R", "Reversal")]:
        g = d[d.target == k]
        xy("C", label, g.E, g.C)
    g = read(p5, "continuous_verified").query("budget==1 and objective!='R'")
    for name, lim, lab in [
        ("native", 8, "Original"),
        ("smooth", 4, "Smooth refit"),
        ("shell", 3.5, "Curvature cap"),
    ]:
        z = g[(g.family == name) & (g.Elim == lim)].set_index("objective")
        xy("D", lab, [0, 5, 20, 50], z.loc[["S0", "S5", "S20", "S50"], "value"])


def test_certificate_plates():
    p = points("6-F02")

    def match(panel, d):
        g = p[p.panel == panel].reset_index(drop=True)
        assert len(g) == len(d)
        for k in d.columns:
            if d[k].dtype.kind in "ifu":
                close(g[k], d[k])
            else:
                assert g[k].tolist() == d[k].tolist()

    t = read(fixed, "source_tests")
    upper = read(fixed, "replay_upper").set_index("model").audit_rebounded
    s = t.query("case=='fixed' and path==1").copy()
    s["upper"] = [upper[k + "_fixed"] for k in s.group]
    match("A", s)
    match("B", read(fixed, "row_participation"))
    p = points("6-F03")
    a = read(fixed, "certified_bounds")
    l = t.query("case=='offset' and path==1 and group=='GWP'").required.item()
    a.loc[3] = ["offset", l, upper.GWP_offset, upper.GWP_offset - l]
    match("A", a)
    q = json.loads((fixed / "contact.json").read_text())
    close(
        p.loc[p.panel == "A contact", ["lower", "upper"]].values.astype(float),
        [[float(q["proof"]["lower"]), float(q["atoms"]["upper"])]],
    )
    match("B", read(fixed, "dual_nodes"))
    extrema = read(fixed, "dual_stationary")
    assert extrema.E.iloc[[0, -1]].to_list() == [0.0, 50.0]
    match("B extrema", extrema.query("0<E<15"))
    d = read(fixed, "contact_rows")
    d["t"] = read(fixed, "source_crosswalk")["T"]
    d["value"] = (d.low + d.high) / 2
    match("C", d)
    match("D", read(fixed, "replay_rows").query("model=='replay_GWP_offset'"))
    p = points("6-F04")
    d = read(fixed, "window_shifts").query("rms_mK in [0,50]").copy()
    d.loc[d.kernel == "Laplace", "error_mK"] = read(
        fixed, "replay_windows"
    ).conservative_mK.max()
    match("A", d)
    match("B", read(fixed, "limits").query("pair!='shell_turn'").iloc[::-1])


def test_pressure_and_band_displays():
    a = root / "physica_a/results"
    predictions = read(a, "predictions")
    for k in ["atm", "order"]:
        keys = ["split", "method", k]
        g = predictions.groupby(keys).abs_mK.agg(["mean", "median", "max"]).sort_index()
        h = read(a, "by_" + k).set_index(keys).sort_index()
        assert g.index.equals(h.index)
        close(g, h[g.columns])
    switches = read(Path("studies/phase9/physica_a/results"), "switches")
    changed = read(a, "certificate").query("left_cK!=right_cK")
    close(changed.atm, switches.atm)
    close(changed.left_cK, switches.before * 100)
    close(changed.right_cK, switches.after * 100)
    assert np.all(
        (changed.alpha_l.values < switches.alpha.values)
        & (switches.alpha.values < changed.alpha_r.values)
    )
    j = root / "normal_density/results"
    bands = read(j, "bands")
    scan = read(j, "scan")
    for name, g in read(j, "cells").groupby("method"):
        d = bands[bands.method == name]
        close(d.high - d.low, d.width)
        t = scan[scan.method == name]
        for values, count in [(t.level, t.segment), ((g.low + g.high) / 2, g.segment)]:
            mask = np.any(
                (values.values[:, None] > d.low.values)
                & (values.values[:, None] < d.high.values),
                axis=1,
            )
            assert np.array_equal(mask, count == 4)
        assert len(t) == 201


def test_pulse_plates_by_direct_quadrature():
    """Re-invert every displayed sweep point without a Chebyshev or PPoly primitive."""
    sys.path.insert(0, "studies/phase9/cryogenics/src")
    from liquid import Curve, make, tables, recommended

    rec = recommended()
    src = {k: make(*v) for k, v in tables().items()}
    folder = root / "cryogenics/results"
    p = read(folder, "design_points")
    x = p["T"].values
    for k, g in src.items():
        close(p[k], 100 * (g(x) / rec(x) - 1))
    loc = read(folder, "locations").query("start==.4 and Q==10")
    for k in ["median", "midpoint", "two"]:
        sites = loc.loc[loc.design == k, ["z1", "z2"]].dropna(axis=1).values[0]
        close(p[k], np.min(abs(x[:, None] - sites), axis=1) * rec(x))
    f = read(folder, "protocols")
    for _, g in f.groupby(["protocol", "series", "eta"]):
        close(g.worst_mK, abs(g.signed_mK).max())
    fixed_site = rec.final(0.4, 5)
    sweep = read(folder, "sweep")
    assert len(sweep) == 543
    for _, r in sweep.iterrows():
        start, q = r.start, r.Q
        b = rec.final(start, q)
        h = {k: t.final(start, q) for k, t in src.items()}
        for name, z in [("median", rec.final(start, q / 2)), ("fixed", fixed_site)]:
            errors = []
            for key, t in src.items():
                for sign in [-1, 1]:
                    trial = rec.final(start, q * rec(z) / (t(z) * (1 + sign * 0.001)))
                    errors.append(abs(trial - h[key]) * 1000)
            assert abs(r[name + "_0.001"] - max(errors)) < 1e-8
            gaps = []
            for sign in [-1, 1]:
                bound = Curve(
                    np.unique(np.r_[rec.x, z]),
                    lambda u: rec(u) * (1 + sign * (0.001 + 0.1 * abs(u - z))),
                )
                stop = brentq(
                    lambda v: bound.heat(start, v) - q, b - 0.005, b + 0.005, xtol=2e-14
                )
                gaps.append(abs(stop - b) * 1000)
            assert abs(r["unity_" + name] - max(gaps)) < 1e-8
