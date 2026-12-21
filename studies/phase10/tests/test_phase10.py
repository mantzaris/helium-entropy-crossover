"""Read the revised LaTeX tables back against the numerical/proof data."""

import csv
import hashlib
import json
import re
import sys
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pandas as pd

base = Path("studies/phase10")
prb = base / "prb/results"
fixed = prb / "fixed"
p5 = prb / "p5"
ind = prb / "independent"
a = base / "physica_a/results"
j = base / "normal_density/results"
c = base / "cryogenics/results"
sys.path.insert(0, str(base / "prb/src"))
sys.path.insert(0, str(base / "physica_a/src"))
import source
from compare import ramp_test


def read(root, name):
    return pd.read_csv(root / (name + ".csv"), float_precision="round_trip")


def doc(name, main=False):
    return (
        Path("papers") / name / ("main.tex" if main else "supplement.tex")
    ).read_text()


def rows(tex, label, n):
    lines = tex.splitlines()
    ix = [i for i, t in enumerate(lines) if t.startswith(label)]
    assert len(ix) == 1, (label, ix)
    return [
        [
            v.strip().strip("$").replace(r"\le", "")
            for v in line.split(r"\\")[0].split("&")
        ]
        for line in lines[ix[0] : ix[0] + n]
    ]


def near(fields, values, digits):
    for x, y, d in zip(fields, values, digits, strict=True):
        assert abs(float(x) - y) <= 0.5000001 * 10 ** (-d), (x, y, d)


def test_si_path():
    with localcontext() as ctx:
        ctx.prec = 65
        t = D(".8")
        assert abs(source.pressure(t) - D("1.475118809")) < D("5e-10")
        dt = D("1e-17")
        assert abs(
            (source.pressure(t + dt) - source.pressure(t - dt)) / (2 * dt)
            - source.prime(t)
        ) < D("1e-29")
        data = source.extract()
        assert len(data) == 66
        assert (
            hashlib.sha256(
                json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
            ).hexdigest()
            == json.loads((fixed / "convention.json").read_text())["sha256"]
        )
        h = read(fixed, "path_changes")
        assert (
            h.old_ppm.max() > 270.22 and abs(h.new_ppm.max() - 264.633708272968) < 1e-9
        )
        assert np.all(h.old_ppm > h.new_ppm)
        alpha = np.array([42, 58, 80, 107, 139, 175, 214, 254, 292, 325, 348]) * 1e-6
        for r in data:
            T, E, A = map(D, (r["T"], r["Y"], r["alpha"]))
            assert (
                abs(float(A) - np.interp(float(T), np.arange(35, 86, 5) / 100, alpha))
                < 1e-17
            )
            assert abs(source.path(T, A, E) - D(r["h"])) <= D("5e-25")
            assert abs(h.new_ppm[r["i"]] - float(r["h"]) * 1e6) < 1e-10
    np.testing.assert_allclose(
        read(p5, "thermal_observations").path_ppm, h.new_ppm, rtol=0, atol=2e-10
    )


def test_contact_and_sign():
    tex = doc("PRB", True)
    q = json.loads((fixed / "contact.json").read_text())
    check = json.loads((ind / "independent.json").read_text())["refined"]
    for line, r in zip(rows(tex, "10&4&", 8), q["coeff"], strict=True):
        assert list(map(F, line)) == [
            r["id"],
            r["source"],
            F(r["T"]),
            F(r["a"]),
            F(r["h"]),
        ]
    assert rows(tex, "0.0&0.001", 4) == q["atoms"]["atoms"]
    assert F(q["proof"]["ratio"]) == F(check["ratio"])
    lo, hi = F("1.37847146526388"), F("1.37847146526399")
    assert F("1.37847144720810") < lo <= F(check["ratio"]) < F(check["upper"]) <= hi
    assert r"1.37847146526388\le L_{\min}\le1.37847146526399" in tex
    assert F(check["at_zero"]) < 0 and F(check["tail"]) < 0
    edge = F(0)
    with (ind / "refined_quadratic.csv").open() as f:
        for i, r in enumerate(csv.DictReader(f), 1):
            assert edge == F(r["left"]) < F(r["right"]) and int(r["upper_scaled"]) < 0
            edge = F(r["right"])
    assert i == 3403 and edge == 50
    assert len(read(fixed, "contact_rows")) == 66
    bounds = read(fixed, "certified_bounds").set_index("case")
    offset = read(fixed, "replay_upper").set_index("model").loc["GWP_offset"]
    pairs = [
        (float(lo), float(hi)),
        *[tuple(bounds.loc[k, ["lower", "upper"]]) for k in ["uniform2", "shared"]],
        (0.947753598364, offset.audit_rebounded),
    ]
    for row, (l, u), d in zip(
        rows(tex, "Adopted, fixed&", 4), pairs, [8, 7, 7, 5], strict=True
    ):
        assert 0 <= l - float(row[1]) < 10**-d and 0 <= float(row[2]) - u < 10**-d


def test_triples_and_sources():
    tex = doc("PRB")
    obs = read(p5, "thermal_observations")
    for row, (key, g) in zip(
        rows(tex, "2 Greywall&", 3), obs.groupby("key"), strict=True
    ):
        z = g.native_pct / g.printed_pct
        ix = z.abs().idxmax()
        near(
            row[1:],
            [
                len(g),
                g.printed_pct.iloc[0] / 100,
                np.mean(z**2) ** 0.5,
                z[ix],
                g.loc[ix, "T"],
            ],
            [0, 2, 3, 3, 5],
        )
    tests = read(fixed, "source_tests").query("group=='GWP'")
    for row, (case, scale) in zip(
        rows(tex, "Zero, printed&", 4),
        [("fixed", 0), ("fixed", 1), ("fixed", 2), ("offset", 1)],
        strict=True,
    ):
        r = tests[(tests.case == case) & (tests.path == scale)].iloc[0]
        assert r.triples == 45760
        near(row[1:], [r.failed, r.required, r.worst_log], [0, 6, 8])
    q = json.loads((ind / "triples.json").read_text())
    edges = read(fixed, "failed_triples").query("case=='fixed' and path==1")
    assert (
        len(edges) == 143
        and len(q["cover"]) == 9
        and min(q["single_deletion_remaining"]) == 107
    )
    assert all(
        set(row) & set(q["cover"]) for row in edges[["first", "middle", "last"]].values
    )
    offsets = read(prb / "trace", "offsets")
    assert len(offsets) == 2197 and (offsets.failed == 0).sum() == 287


def test_pair_costs_and_resolution():
    tex = doc("PRB")
    req = read(p5, "required").set_index("pair")
    limits = read(fixed, "limits")
    shifts = read(p5, "shifts").set_index("pair")
    w = (
        read(fixed, "window_shifts")
        .query("pair=='mixture' and rms_mK in [0,50]")
        .set_index("kernel")
    )
    arm = read(p5, "benchmark_thermal").groupby("pair").signed_ppm.min()
    interval = read(p5, "interval_checks").query("accepted").set_index("pair")
    independent = read(p5, "independent_thermal").set_index("pair")
    names = [
        "original",
        "D1",
        "uniform",
        "native_one",
        "smooth_one",
        "shell_one",
        "robust",
    ]
    for i, (row, k) in enumerate(zip(rows(tex, "Original&", 7), names, strict=True)):
        d = (
            shifts.loc[k, ["d0", "d50"]].values
            if i != 6
            else w.loc[["sharp", "Gaussian"], "delta_mK"].values
        )
        near(row[2:], [*d, req.loc[k, "common_E"], req.loc[k, "common_C"]], [3] * 4)
        if i < 2:
            near(row[1:2], [arm[k]], [3])
        else:
            peak = (
                independent.loc[k, "upper_ppm"]
                if i == 2
                else interval.loc[k, "upper_ppm"]
                if i <= 4
                else limits.upper_ppm.iloc[0 if i == 5 else 2]
            )
            assert 0 <= float(row[1]) - peak < 0.001
    for line, r in zip(
        rows(tex, "Sharp parent&3.", 3), limits.itertuples(), strict=True
    ):
        near(line[1:3], [r.E, r.C], [5, 5])
        for val, y in zip(line[3:], [r.old_upper, r.upper_ppm], strict=True):
            assert 0 <= float(val) - y < 1e-6
    assert len(read(p5, "crossed")) == 24
    t = read(prb / "trace", "selection")
    assert len(t) == 10 and sum(t.coeff_inf == 0) == 7
    assert sum((t.frozen_C > 5.5) & (t.new_C <= 5.5)) == 2


def test_endpoint_and_intervals():
    ramp_test()
    u = read(a, "inputs")
    z = read(a, "certificate")
    assert len(u) == 22 and len(z) == 1690 and (z.left_cK > z.right_cK).sum() == 323
    assert min(u.relative_gap) > 0 and len(read(a, "switch_checks")) == 10
    for atm, g in z.groupby("atm"):
        assert g.alpha_l.iloc[0] == 1 and np.isposinf(g.alpha_r.iloc[-1])
        assert (g.alpha_l < g.alpha_r).all() and (g.left_cK >= g.right_cK).all()
        for l, r in [("alpha_l", "alpha_r"), ("left_cK", "right_cK")]:
            assert np.array_equal(g[l].values[1:], g[r].values[:-1])


def test_forecasts():
    f = read(a, "forecast")
    assert len(f) == 22 * 41 and f.held.sum() == 410
    data = read(a, "predictions")
    assert np.allclose(
        1000 * abs(data.pred - data.truth), data.abs_mK, rtol=0, atol=1e-9
    )
    assert (data.left < data.atm).all() and (data.right > data.atm).all()
    g = data.query("split=='odd'")
    mat = g.pivot(index=["order", "atm"], columns="method", values="pred")
    assert sum(abs(mat.binary - mat.grid) > 1e-8) == 3
    txt = doc("PhysicaA")
    wins = g.groupby(["method", "atm"]).abs_mK.mean().unstack()
    for fields, k in zip(
        rows(txt, "Constant 0.80 K &", 7),
        ["flat", "median", "bands", "ols", "interp", "grid", "binary"],
        strict=True,
    ):
        s = g[g.method == k].abs_mK
        b = data[(data.split == "block") & (data.method == k)]
        assert len(s) == 410 and len(b) == 287
        near(
            [*fields[1:4], fields[5]],
            [s.mean(), s.median(), s.max(), b.abs_mK.mean()],
            [2] * 4,
        )
        if k != "bands":
            assert int(fields[4]) == (wins.loc[k] < wins.loc["bands"] - 1e-9).sum()
    orders = g[g.method == "interp"].groupby("order").abs_mK.mean()
    near(
        rows(txt, "Interpolation & 7.", 1)[0][1:],
        orders.loc[[1, 1.5, 2, 3, 5, 10, np.inf]],
        [2] * 7,
    )


def test_bands_and_routes():
    b = read(j, "bands")
    for line, r in zip(
        rows(doc("JLTP"), "8.78926203&", 5),
        b.query("method=='linear'").itertuples(),
        strict=True,
    ):
        near(line[:3], [r.low, r.high, r.width * 1000], [8, 8, 5])
        assert line[3] == "4/5" and int(line[4]) == r.scan
    for name, g in read(j, "cells").groupby("method"):
        assert g.low.iloc[0] == 8.7 and g.high.iloc[-1] == 10.3
        assert np.array_equal(g.low.values[1:], g.high.values[:-1])
        assert (
            (g.high > g.low).all()
            and (g.full == g.segment + 1).all()
            and g.scan.sum() == 201
        )
        h = g[g.segment == 4]
        assert (
            abs(h.length.sum() - (0.10323623768 if name == "cubic" else 0.03829490980))
            < 1e-11
        )
        assert len(b[b.method == name]) == (11 if name == "cubic" else 5)
    q = read(j, "three_routes")
    assert q.query("n>=16").passes_1e_7_ppm.all()
    assert (~q.passes_1e_7_ppm).sum() == 2
    np.testing.assert_allclose(
        q.query("n==24").sort_values("power").cumulative_ppm,
        [307.196604, 2.881638, 0.038720],
        rtol=0,
        atol=5e-7,
    )
    for m, g in read(j, "constant").groupby("m"):
        assert (g.saturation <= 1 + 1e-12).all() and g.saturation.iloc[0] > 0.972
        if m > 1:
            assert np.all(np.diff(g.saturation) < 0)


def test_reference_protocols():
    tex = doc("Cryogenics")
    data = read(c, "protocols")
    assert len(data) == 72
    assert np.allclose(data.signed_mK, 1000 * (data.estimate - data.truth), atol=1e-10)
    assert np.array_equal(data.failed, abs(data.signed_mK) > 1)
    for row in rows(tex, "A&G&", 9):
        protocol = {"A": "adaptive", "B": "fixed_site", "C": "fixed_curve"}[row[0]]
        block = data[(data.protocol == protocol) & (data.series.str[0] == row[1])]
        r = block[block.eta == 0].iloc[0]
        near(
            row[2:],
            [
                r.site,
                block[block.eta < 0].signed_mK.iloc[0],
                r.signed_mK,
                r.energy_uJ,
                block[block.eta == 0.01].worst_mK.max(),
            ],
            [6, 3, 3, 2, 3],
        )
    slopes = read(c, "slopes").query("eta==.001")
    for row, r in zip(rows(tex, "Greywall&.994", 3), slopes.itertuples(), strict=True):
        near(
            row[1:],
            [r.reading, r.sample6001, r.slope, r.observed_slope, r.allowed],
            [6, 5, 5, 5, 5],
        )
        assert (
            abs(r.sample120001 - r.slope) < 3e-5
            and r.observed_slope > r.allowed
            and not r.sufficient
        )


def test_range_and_heat_budget():
    chart = read(c, "by_pulse")
    pos = read(c, "locations")
    assert chart.all_supported.all() and len(chart) == 288
    agg = (
        read(c, "operating")
        .groupby(["design", "eta", "start", "Q"])
        .signed_mK.agg(lambda x: abs(x).max())
    )
    np.testing.assert_allclose(
        chart.set_index(["design", "eta", "start", "Q"]).worst.sort_index(), agg
    )
    for row, k in zip(
        rows(doc("Cryogenics"), "Per-pulse median &", 6),
        ["median", "midpoint", "fixed", "external", "reachable", "two"],
        strict=True,
    ):
        g = chart[chart.design == k]
        near(
            row[1:],
            [
                pos[pos.design == k].bound_mK.max(),
                *g.groupby("eta").passes.sum(),
                g[g.eta == 0.001].worst.max(),
            ],
            [3, 0, 0, 0, 0, 3],
        )
    f = read(c, "budget").query("start==.4 and Q==10").iloc[0]
    assert abs(f.allow_uJ - min(f.cold_uJ, f.hot_uJ)) < 1e-9
    assert abs(f.allow_uJ / 100 - f.leak100_uW) < 1e-10
    assert abs(np.exp(-f.time_constants) * 10000 - f.allow_uJ) < 1e-10
    assert abs(f.allow_uJ / (f.b - 0.4) - f.avg_addenda_uJ_K) < 1e-9
    t = doc("Cryogenics", True).split("Net pulse energy &")[1].split(r"\bottomrule")[0]
    for v, d in [
        (f.allow_uJ, 2),
        (f.pulse_pct, 3),
        (f.n_min, 5),
        (f.n_max, 5),
        (f.avg_addenda_uJ_K, 1),
        (f.leak100_uW, 3),
        (f.time_constants, 2),
    ]:
        assert f"{v:.{d}f}" in t
    assert t.count("81.51") == 2 and t.count("0.815") == 3
    near(
        ["32.62", "22.68", "-16.91", "-65.96"],
        read(c, "headroom").groupby("eta").symmetric_room_uJ.min(),
        [2] * 4,
    )
    assert len(read(c, "edges")) == 26 and read(c, "thermometry").supported.all()


def test_prb_reserve_tables():
    notes = Path("papers/PRB/review/REVIEWER_NOTES.md").read_text()

    def table(code):
        section = notes.split("**PHYS-P6-T-" + code + " ·", 1)[1].split("\n\n", 2)[1]
        return [line.strip("|").split("|") for line in section.splitlines()[2:]]

    cal = read(p5, "benchmark_calibration").query("pair=='original'")
    for line, r in zip(table("A29-1"), cal.itertuples(), strict=True):
        near(line[1:], [r.E, r.C], [3] * 2)
    fit = read(p5, "root_free_fit")
    for line, (family, goal) in zip(
        table("R12-1"),
        [(f, g) for f in ["native", "smooth"] for g in ["reference", "both"]],
        strict=True,
    ):
        values = (
            fit[(fit.family == family) & (fit.objective == goal)]
            .set_index("mode")
            .loc[["fixed", "common"], ["E", "C"]]
            .values.flatten()
        )
        near(line[1:], values, [3] * 4)
    bounds = read(p5, "family_obstructions").query("mode=='common'")
    peak = (
        fit.query("mode=='common' and objective=='both'").achieved.to_list()
        + read(p5, "shell_fit")
        .query("mode=='common' and objective=='both'")
        .achieved.to_list()
    )
    for line, r, v in zip(table("A30-1"), bounds.itertuples(), peak, strict=True):
        assert line[0] == r.family
        near(line[1:4], [r.E_floor, r.C_floor, v], [6, 5, 6])
    v = read(p5, "continuous_verified")
    assert len(v) == 75 and v.valid.all() and len(read(p5, "starts")) == 300
    g = read(p5, "iterations")
    assert f"Of {len(g):,} iterations {(~g.passed).sum()} failed checks." in notes
    for line in table("A32-1"):
        family, energy, heat = re.match(
            r"(\w+) \(([\d.]+), ([\d.]+)\)", line[0]
        ).groups()
        part = v[
            (v.family == family)
            & (v.Elim == float(energy))
            & (v.Clim == float(heat))
            & (v.budget == 1)
        ].set_index("objective")
        near(line[1:], part.loc[["S0", "S5", "S20", "S50", "R"], "value"], [3] * 5)
    g = read(p5, "achieved_frontier").query("pool=='all' and limit==100")
    for line in table("A32-2"):
        t = g[g.target == line[0]]
        best = t.loc[t[["E", "C"]].max(axis=1).idxmin()]
        near(line[1:], best[["E", "C", "ppm", "d0", "d50"]], [4, 4, 3, 3, 3])
