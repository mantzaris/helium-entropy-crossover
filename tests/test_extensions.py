import numpy as np
from helium_entropy.extensions import cold, edges, fixture, chain


def test_cold():
    d = [a for a in cold() if a["phase"] == 0]
    assert abs(d[0]["cross"] - 1.78324010) < 1e-8
    assert abs(d[0]["cont"] - 0.08803877) < 1e-8
    assert np.all(np.diff([a["tv"] for a in d]) <= 1e-12)


def test_geometry():
    rows = list(fixture())
    assert len(rows) == 832
    for r in rows:
        assert abs(r["length"] - r["prediction"]) < 1e-12
        if r["theta"] == 0.5:
            assert r["atom"] == 1 and r["length"] >= 1


def test_regular_and_critical():
    rows = list(edges())
    uniform = [a for a in rows if a["beta"] == 1]
    assert max(abs(a["scaled"] - 1) for a in uniform) < 1e-12
    assert max(r["largest"] / r["edge"] for r in rows if r["beta"] == 1.5) > 100
    assert len([r for r in rows if r["critical"]]) == 22


def test_chain():
    rows = list(chain())
    assert len(rows) == 704
    assert all(r["ratio"] < 1 and r["pred_ratio"] < 1 for r in rows)
    assert (
        max(abs(r["ratio"] / r["pred_ratio"] - 1) for r in rows if r["k"] == 14) < 0.001
    )
