import sys
from pathlib import Path
import numpy as np
import pandas as pd
import json
from fractions import Fraction as R

base = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(base / "src"))
from ranking import Polygon, counts, oracle
from exact import residual, verify, noise
from consolidation import example


def tab(x):
    return pd.read_csv(base / "results" / (x + ".csv"))


def test_fraction_support():
    assert residual(R(0))["fraction"] == "1/160"
    for i in range(65):
        x = R(i, 4096)
        assert (
            R(residual(x)["fraction"])
            == (8 - 10 * max(0, (4 - 256 * x) / 10) ** 2) / 1024
        )
    assert verify()["fixed"] == "1/512"


def test_simultaneous_asymptotic():
    assert min([r["relative"] for r in noise() if r["j"] == 29]) > 0.999999
    a, b, c, d = example()
    assert a == c and d < b


def test_six_regimes():
    d = tab("regimes")
    assert len(d) == 4860 and set(d["mode"]) == set("ABCDEF")
    assert d.query('status=="open"').empty
    assert d.residual.max() < 1e-8
    assert len(tab("comparisons")) == sum(
        int(x * (x - 1) // 2) for x in d[d.status != "incompatible"].m
    )
    assert (tab("margins").hi - tab("margins").lo).min() >= -1e-9


def test_alternative_certificates():
    d = tab("conic_check")
    assert (d.lower > 1e-9).all() and (d.violation < 1e-8).all() and len(d) == 24
    assert set(d.query('top==4 or group=="graph"').id) == {3, 7, 11, 829020, 829030}
    assert len(tab("changed")) == 6
    assert len(tab("changed").query('group!="small"')) == 5


def test_reintegrate():
    lookup = {}
    for name, f in [
        ("graph", "reserved_systems"),
        ("small", "small_inputs"),
        ("path", "planted"),
    ]:
        for z in json.loads((base.parent / "results" / (f + ".json")).read_text()):
            lookup[(name, z.get("rep", z.get("case", z.get("seed"))))] = z
    for a in json.loads((base / "results/challengers.json").read_text()):
        obj = lookup[(a["group"], a["id"])]
        P = np.array(obj.get("path", obj.get("P")))
        F = np.array(obj["F"])
        x, C = counts(P)
        v = np.array(a["v"])
        d = np.array(a["d"])
        h = np.diff(x)
        drop = -np.diff(d) - 0.5 * h
        assert max(-drop) < 1e-8 and max(drop - h) < 1e-8 and abs(v.sum()) < 1e-8
        m = h * d[:-1] - h * h / 4 - v
        assert (
            max(drop * drop / 2 - m) < 1e-8
            and max(m - h * drop + drop * drop / 2) < 1e-8
        )
        D = d[np.searchsorted(x, P)]
        assert np.max(abs(D.T - F @ np.linalg.lstsq(F, D.T, rcond=None)[0])) < 1e-8
        s = C @ v
        j = a["candidate"]
        assert s[j] - max(np.delete(s, j)) > 1e-9


def test_endpoint_and_ties():
    # A previous test may already have created a multithreaded HiGHS scheduler.
    from scipy.optimize._highspy._core import _Highs
    _Highs.resetGlobalScheduler(True)
    P = np.array([[0.5, 0.5], [0.75, 0.25]])
    x, C = counts(P)
    F = np.eye(2)
    a = Polygon(P, F, x, C, "C", pieces=4)
    lo, hi, res, stat = a.solve(np.array([[-1, 1]]))
    assert stat == "ok" and lo <= hi + 1e-10 and hi < 0


def test_spin_and_probe():
    assert tab("spin").tag.value_counts()["reversal"] == 72
    z = tab("graph_probes")
    assert np.isfinite(z.width).all()
    assert z.query('design=="3"').possible.sum() == 30
    assert (
        np.max(abs(tab("design").query('scheme=="optimal" and n==4').width - 1 / 512))
        < 1e-12
    )
