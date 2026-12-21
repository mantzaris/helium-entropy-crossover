"""Release-only tests. No archived Git objects, solver scratch or database required."""

import csv
import json
import re
import sys
from decimal import Decimal as D
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
P10 = HERE.parent / "phase10"
sys.path[:0] = [str(HERE), str(P10 / "prb/src")]
import pulses
import quadratic
import sharp
import source


def table(name, folder=HERE / "results"):
    return pd.read_csv(folder / (name + ".csv"), float_precision="round_trip")


def test_sharp():
    sharp.check(HERE / "results")
    with pytest.raises(AssertionError):
        sharp.readback(3, sharp.mp.mpf(".01"), [0.989, 0.975])


def test_grid_and_transcription():
    grid = table("settings")
    summary = table("pulses")
    assert len(grid) == 5 * 3801 and len(summary) == 20
    assert not grid.isna().any().any()
    assert not grid.duplicated(["method", "start_K", "pulse_mJ_mol"]).any()
    ref = (HERE / "results/review.txt").read_text().splitlines()[15:]
    review = list(csv.DictReader(ref))
    tex = (
        (ROOT / "papers/Cryogenics/supplement.tex")
        .read_text()
        .split(r"\label{tab:grid}")[1]
    )
    entries = re.findall(r"&(\d+) / (\d+\.\d{3})", tex)
    assert len(entries) == len(review) == 20
    for (_, row), old, entry in zip(summary.iterrows(), review, entries, strict=True):
        name, method = row.design, row.method
        assert (method, name) == (old["interpolant"], old["design"])
        data = grid[grid.method == method]
        assert np.array_equal(data.start_K, pulses.A) and np.array_equal(
            data.pulse_mJ_mol, pulses.Q
        )
        errors, inside = data[name + "_mK"].to_numpy(), data[name + "_in"].to_numpy()
        assert np.all(errors >= 0) and np.isin(inside, [0, 1]).all()
        assert row.invalid == 0 and (inside & (errors <= 1)).sum() == row.pass_and_in
        assert row.in3801 == int(old["reachable3801"]) == inside.sum()
        assert row.in12 == inside[pulses.OLD].sum()
        for n, err in [(12, errors[pulses.OLD]), (3801, errors)]:
            assert row[f"pass{n}"] == (err <= 1).sum() == int(old[f"pass{n}"])
            peak = row[f"max{n}_mK"]
            assert peak == max(err) and abs(float(old[f"max{n}_mK"]) - peak) < 1.5e-8
        assert entry == (str(row.pass3801), format(max(errors), ".3f"))
        assert row.worst_start_K == pulses.A[errors.argmax()]
        assert row.worst_pulse_mJ_mol == pulses.Q[errors.argmax()]
        assert row.gauss8_16_mK < 4e-11 and row.mesh20k_vs_gauss_mK < 2e-7
        assert row.mesh100k_vs_gauss_mK < 1e-8 and row.loss_refinement_mK < 2e-7
    pulses.prior(
        grid[grid.method == "scaled"][[s + "_mK" for s in pulses.NAMES]].to_numpy().T
    )


def test_geometry_and_solver():
    geom = table("geometry")
    assert np.array_equal(geom.start_K, pulses.A) and np.array_equal(
        geom.pulse_mJ_mol, pulses.Q
    )
    assert (geom.z1_K > pulses.A).all() and (geom.z2_K < geom.end_K).all()
    assert np.max(abs(geom.boundary_K - (geom.z1_K + geom.z2_K) / 2)) < 1.0e-12
    assert (geom.cell1_mJ_mol > 0).all() and (geom.cell1_mJ_mol < pulses.Q).all()
    rows = table("locations", P10 / "cryogenics/results").query("design=='two'")
    join = geom.merge(
        rows, left_on=["start_K", "pulse_mJ_mol"], right_on=["start", "Q"]
    )
    assert len(join) == 12
    for name in ("end", "z1", "z2"):
        assert np.max(abs(join[name + "_K"] - join[name])) < 1.0e-10
    # Independent quadratic inverse and hard rejection of extrapolation.
    x = np.linspace(0.3, 0.9, 8)
    f = pulses.make(x, 2 * x, "linear")
    pr = pulses.Primitive(f, (0.3, 0.9), 8)
    t = np.linspace(0.30001, 0.89999, 701)
    np.testing.assert_allclose(pr.inverse(t * t - 0.09), t, rtol=0, atol=4e-15)
    with pytest.raises(ValueError):
        pr.inverse(-0.1)


def test_separator():
    base = P10 / "prb/results"
    data = json.loads((base / "fixed/contact.json").read_text())
    saved = json.loads((base / "independent/independent.json").read_text())["refined"]
    assert abs(source.pressure(D(".8")) - D("1.475118809")) < D("5e-10")
    assert len(data["coeff"]) == 8 and len(data["atoms"]["atoms"]) == 4
    rows = table("contact_rows", base / "fixed")
    assert len(rows) == 66 and max(rows.upper) <= data["atoms"]["upper"]
    assert all(
        F(weight) > 0 and F(energy) >= 0 for energy, weight in data["atoms"]["atoms"]
    )
    num = den = F(0)
    for c in data["coeff"]:
        r = rows.iloc[c["id"]]
        assert (
            int(r.source) == c["source"]
            and r.key == c["commitment"]
            and r.Tmodel == float(c["T"])
        )
        num += F(c["a"]) * (1 - F(c["h"]))
        den += abs(F(c["a"])) * F(str(r.w))
    assert num / den == F(data["proof"]["ratio"]) == F(saved["ratio"])
    cells = []
    proof = quadratic.continuum(data["coeff"], cells)
    assert all(proof[k] == saved[k] for k in proof)
    with (base / "independent/refined_quadratic.csv").open() as f:
        assert [list(map(str, row)) for row in cells] == list(csv.reader(f))[1:]


def test_odd_pressure_and_switch_chain():
    folder = P10 / "physica_a/results"
    total = 0
    data = table("certificate", folder)
    assert len(data) == 1690
    manifest = table("inputs", folder)
    assert len(manifest) == 22 and manifest.atm.nunique() == 22
    for r in manifest.itertuples():
        cells = data[data.atm == r.atm]
        assert len(cells) == r.cells
        assert cells.alpha_l.iloc[0] == 1 and np.isposinf(cells.alpha_r.iloc[-1])
        assert np.array_equal(cells.alpha_l.values[1:], cells.alpha_r.values[:-1])
        assert np.array_equal(cells.left_cK.values[1:], cells.right_cK.values[:-1])
        assert (cells.left_cK >= cells.right_cK).all()
        assert (cells.left_cK != cells.right_cK).sum() == r.switches
        total += r.switches
    assert total == 323
    means = table("summary", folder).query("split=='odd'").set_index("method")["mean"]
    np.testing.assert_allclose(
        means.loc[["interp", "bands"]], [9.2332049636, 26.9756097561], rtol=0, atol=1e-9
    )


def test_crossing_cells():
    folder = P10 / "normal_density/results"
    cells = table("cells", folder)
    for tag, n in [("linear", 5), ("pchip", 5), ("cubic", None)]:
        d = cells[cells.method == tag]
        assert (d.full == d.segment + 1).all()
        assert (d.high > d.low).all() and np.array_equal(
            d.high.values[:-1], d.low.values[1:]
        )
        assert np.isin(d.segment, [2, 4]).all()
        runs = d.segment.eq(4)
        if n:
            assert sum(runs & ~runs.shift(1, fill_value=False)) == n
            assert abs(d.loc[runs, "length"].sum() - 0.0382949098011) < 1e-12
