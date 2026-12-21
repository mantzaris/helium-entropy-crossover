from pathlib import Path
import sys, json
import numpy as np
import pandas as pd

base = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(base / "src"))
from spectral import Sharp, Blur, response, crossing


def tab(x):
    return pd.read_csv(base / "results" / (x + ".csv"))


def test_response():
    for k in ["Gaussian", "skew", "Laplace", "logistic"]:
        x = np.linspace(-1, 1, 50001)
        y = response(x, 0.02, 0.015, k)
        assert min(y) >= -1e-15 and abs(np.trapezoid(y, x) - 0.02) < 1e-11


def test_atomic_edge():
    q = np.array([0.0, 0.5, 1.0, 1.5, 2.0, 2.5])
    e = np.array([0.0, 6.0, 10.0, 8.0, 8.0, 11.0])
    a = Sharp(q, e, 0.1)
    a.ratio(0.72)
    assert a.peaks[1][0] >= (2**3 - 1.5**3) / 3 / np.expm1(8 / 0.72) - 1e-12


def test_signs():
    d = tab("reversal")
    z = d.query("case=='native' and k==4 and sigma in [0,5,20,50]")
    np.testing.assert_allclose(
        z.delta, [31.45672, 26.97982, 4.45056, -4.06925], atol=0.00001
    )
    assert len(d) == 415 and len(tab("crossings")) == 25
    assert tab("resolution_checks").error_mK.abs().max() < 0.01
    assert tab("crossings").check.abs().max() < 0.0001
    assert d[["minus_rate", "plus_rate"]].min().min() > 0


def test_pairwise_constraints():
    d = tab("diameter")
    v = json.loads((base / "results/dictionary.json").read_text())
    assert len(d) == 120
    for a in d.itertuples():
        x, y = v[a.left], v[a.right]
        cv = np.abs(np.log(np.array(x["cv"]) / y["cv"]))
        assert max(cv) <= np.log1p(a.tol) + 1e-12
        assert (
            abs(1000 * abs(x["t" + str(a.sigma)] - y["t" + str(a.sigma)]) - a.diameter)
            < 1e-8
        )
    for (s, e), z in d.groupby(["sigma", "tol"]):
        r = z.set_index("obs").diameter
        assert r.F == min(r) and r.A == max(r)


def test_validation():
    d = tab("uniform")
    assert (
        len(d) == 4
        and (d.uniform < d.tol).all()
        and max(abs(d["shift"] - d.secondary)) < 0.00001
    )
    assert tab("independent_extremes").error_mK.abs().max() < 0.0001
    t = tab("nonlinear")
    assert (t.fine_grid > t.tol).any() and max(abs(t.diameter - t.check)) < 0.001


def test_controls():
    a = tab("mask_validation")
    assert (
        a.query("case=='clean' and noise=='none' and method=='pchip'").error.abs() < 10
    ).all()
    assert (
        a.query("case=='clean' and noise=='none' and method=='local4'")
        .error.abs()
        .max()
        > 10
    )
    assert tab("bowl").query('method=="local4"').error.abs().max() < 0.01
    assert tab("instrument").gain.min() > 0
