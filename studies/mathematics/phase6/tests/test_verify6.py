"""Portable checks, no audit, conic backend, private arrays or solver logs needed."""

from pathlib import Path
from fractions import Fraction as F
from itertools import combinations, product
from copy import deepcopy
import csv, json, sys

base = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(base / "src"))
import pytest
import numpy as np
import pandas as pd
import exact6 as ex, paths6 as tv, spincheck as sc


def data(n):
    return pd.read_csv(base / "results" / (n + ".csv"))


def doc(n):
    return json.loads((base / "results" / (n + ".json")).read_text())


def test_order_and_endpoints():
    sc.check()
    x = data("spin_intervals")
    assert set(x[x.pair_tag == "tie"].case) == {10, 36}
    assert list(x.changed.value_counts().sort_index()) == [46, 40]
    assert (
        x[x.changed].pair_tag.eq("reversible").all()
        and x[x.changed].all_tag.eq("protected").all()
    )
    assert x.loc[50, "all_inner_lo"] < 0 < x.loc[68, "all_lo"]
    assert (x.all_lo >= x.pair_lo - 1.1e-9).all() and (
        x.all_hi <= x.pair_hi + 1.1e-9
    ).all()


def test_bad_spin_witness():
    a = sc.grid()
    mat = sc.structure(a)
    z = doc("spin_proof")["68"]["all"][1]
    for k in ("cum", "dual", "sign"):
        v = deepcopy(z)
        if k == "cum":
            v[k][3] = 0
        elif k == "dual":
            v[k][0] = 10**35
        else:
            v[k] = 1
        with pytest.raises(AssertionError):
            sc.bound(mat, a[68], a[69], v, -1)


def test_numerical_proposals():
    s = data("spin_controls")
    assert len(s) == 336 and ((s.certified_outer - s.certified_inner) < 1.1e-9).all()
    assert (
        (s.certified_inner <= s.lp_outer + 1e-10)
        & (s.lp_inner <= s.certified_outer + 1e-10)
    ).all()
    assert list(s[s.cone_error >= 1e-8].case) == [26]
    assert list(data("solver_retry").passed) == [False, True]
    assert data("audit_spin").lp_residual.max() < 1e-8


def test_rational_envelope():
    assert ex.increments([ex.p, ex.q], [1, -1])[0] == F(1, 512)
    for r in sc.rows("residual_curve"):
        e = F(r["eps"])
        assert F(r["radius"]) == F(ex.elicit(e)["radius"])
        assert F(r["radius"]) == (
            F(1, 160) + e / 5 - F(32, 5) * e**2 if e < F(1, 64) else F(1, 128)
        )


def test_analytic_reversal():
    z = data("analytic_curve")
    assert (
        z.kplus.min() > 0.5
        and z.kplus.max() < 1.5
        and np.allclose(z.kplus + z.kminus, 2)
    )

    def trace(q):
        a = np.pi * np.array(q) / 32
        return (
            ((1 - np.cos(a * 18)) / 36 - (1 - np.cos(a * 14)) / 28) / (36 * np.pi**2)
        ).sum()

    assert (
        abs(
            trace([13, 11, 7, 1])
            - trace([15, 9, 5, 3])
            - float(doc("exact_review")["cosine"])
        )
        < 2e-18
    )


def test_joint():
    s = ex.joint()[1]
    assert [F(s[k]) for k in ["first", "second", "joint", "alpha"]] == [
        F(19, 80000)
    ] * 2 + [F(-3, 40000), F(1, 2)]
    assert F(doc("exact_review")["kkt_upper"]) == F(-83, 13824)


def test_prices_and_anchor():
    for s, o in product([-1, 1], [True, False]):
        a = ex.anchored(s, o)
        assert F(a["ratio"]) == s * (F(8, 125) if o else F(32, 499))
    # Exhaustive search over all allocations of up to six probes on four gaps.
    p = [[F(9, 10), F(1, 10)], [F(1, 2)] * 2]
    for n in range(7):
        best = min(
            sum(
                h * h * abs(b - t) / (1 + v)
                for h, b, v in zip(
                    [F(1, 10), F(2, 5), F(2, 5), F(1, 10)], [0, -1, 1, 0], a
                )
            )
            / 4
            for a in product(range(n + 1), repeat=4)
            if sum(a) == n
            for t in (-1, 0, 1)
        )
        assert best == ex.probe(p, n)[0]
    assert ex.probe(p, 64, [F(j, 20) for j in range(2, 19)])[0] == F(1, 504)


def test_tv_extrema():
    # All 231 grid distributions in three coordinates, including saturation.
    p = [13, 5, 2]
    v = [j * (tv.D // 20) for j in p]
    for r in range(21):
        lo, ds = tv.flatten(v, r * tv.D // 20)
        hi, dt = tv.concentrate(v, r * tv.D // 20)
        for a in range(21):
            for b in range(21 - a):
                x = [a, b, 20 - a - b]
                if sum(abs(i - j) for i, j in zip(p, x)) > 2 * r:
                    continue
                y = sorted(x, reverse=True)
                for k in (1, 2):
                    assert F(sum(lo[:k]), ds) <= F(sum(y[:k]), 20) <= F(sum(hi[:k]), dt)


def test_area_split():
    a, b = [1, 2, 3, 10], [1, 1, 5, 9]
    P, N, _, _ = tv.area([(1, (b, 16)), (-1, (a, 16))])
    assert (
        P > 0
        and N > 0
        and P - N == F(sum(j * j for j in b) - sum(j * j for j in a), 512)
    )
    assert tv.area([(1, (a, 16)), (-1, (b, 16))])[:2] == (N, P)
    assert tv.order(a, b)[0] == "cross"
    assert tv.order([2, 0, 0], [1, 2, 1])[0] == "peak"


def test_masks_and_direct():
    x = data("selection")
    c = x[x.P != 250]
    assert (
        len(c) == 63
        and c.total.sum() == 1449
        and c.accepted.sum() == 1435
        and c.local.sum() == 101
    )
    assert set(c[c.chosen.isna()].P) == {1800, 1900}
    assert (
        c.dropna(subset=["chosen"]).chosen == c.dropna(subset=["chosen"]).global_t
    ).all()
    for mask, z in data("next_pairs").groupby("mask"):
        assert (
            len(z) == 101 and z.forced.sum() == 43 and (z.order == "peak").sum() == 53
        )
        y = z[z.selected == 1]
        assert (
            (y.order == "peak").sum() == 45
            and y.forced.sum() == 41
            and y.both.sum() == 20
        )
    z = data("fine_pairs")
    assert len(z) == 6 and z.lower.min() > 0 and z.max_native_difference.max() < 5e-14
    assert list(z[z.order == "peak"].method) == ["chebyshev"] * 2


def test_every_rival_and_full_paths():
    x = data("path_checks")
    z = data("all_competitors")
    assert len(z) == 6640 and len(x) == 305
    keys = ["pct", "P", "method"]
    gr = z.groupby(keys)
    assert gr.ngroups == 305
    for r in x.itertuples():
        a = gr.get_group((r.pct, r.P, r.method))
        assert len(a) == r.n_rivals == a.rival.nunique() == r.accepted - 1
        assert a.rival_floor.max() == r.rival_floor
        assert a.loc[a.rival == r.next_t, "rival_floor"].item() == r.next_lower
        assert (r.rival_floor > 1e-12) == r.excluded
        assert r.margin > 1e-12
        if not r.excluded:
            assert a[r.rule].min() == r.margin
    n = x[x.pct == 100]
    assert len(n[n.excluded].drop_duplicates(["P", "peak"])) == 28
    assert set(
        zip(
            n[n.excluded & (n.next_lower <= 0)].P,
            n[n.excluded & (n.next_lower <= 0)].strongest,
        )
    ) == {(600, 70), (1600, 65)}
    assert n.bracket.sum() == 5 and not n[n.excluded].bracket.any()
    assert data("audit_paths").class_match.all()


def test_rational_contradictions():
    for r in sc.rows("decisive_areas"):
        assert (F(r["positive"]) - 3 * F(r["negative"])) / 2 == F(r["lower"])
    for r in sc.rows("conflicts"):
        v = (3 * F(r["positive"]) - F(r["negative"])) / (2 * int(r["weight"]))
        assert F(r["upper"]) == v and 0 <= F(r["ceiling"]) - v < F(1, 10**15)
        assert (v < 0 and r["eligible"] == "True") == (r["used"] == "True")
    x = data("path_checks")
    for s, excluded, wins, best in [
        (90, 45, 16, 15),
        (95, 44, 17, 17),
        (100, 43, 18, 17),
        (105, 43, 18, 17),
        (110, 43, 18, 17),
    ]:
        a = x[x.pct == s]
        assert a.excluded.sum() == excluded and (~a.excluded).sum() == wins
        assert (a.common > 1e-12).sum() == best
        if s == 95:
            continue
        pair = (
            [(1200, "bspline"), (1700, "bspline")]
            if s == 90
            else [(200, "chebyshev"), (500, "bspline")]
        )
        assert all(not a[(a.P == p) & (a.method == m)].excluded.item() for p, m in pair)
        assert wins - 1 == best


def test_shared_normalization():
    for k, r in doc("curvature").items():
        t = [list(map(F, s)) for s in r["pieces"]]
        assert all(F(1, 2) <= v <= F(3, 2) for a, b, v in t)
        assert sum((b - a) * v for a, b, v in t) == 1
        assert (
            sum((b - a) * (1 - (a + b) / 2) * v for a, b, v in t)
            == F(r["d0"])
            == 1 + F(r["d1"])
        )
    assert data("sensitivity").common_slack.min() > 6.3e-6


def test_figures():
    def points(j):
        return pd.read_csv(base / "figures" / ("MATH-P6-F0" + str(j)) / "points.csv")

    t = points(1)
    assert list(t[t.panel == "A"].n) == [72, 12, 2, 32, 52, 2]
    assert np.allclose(
        t[t.panel == "B"].all_lo,
        data("spin_intervals").query("pair_tag!='tie'").all_lo,
        atol=1e-15,
    )
    assert points(2).decision.value_counts().to_dict() == {
        "Next sample": 41,
        "Further rival": 2,
        "Shared witness": 17,
        "Separate only": 1,
        "No peak": 2,
    }
    assert sorted(points(3).ceiling.dropna().round(11)) == sorted(
        data("conflicts").query("used").ceiling.round(11)
    )
    a = points(4)
    assert a[a.panel == "D"].n.sum() == 64
    assert data("prior_counts").attempts_failed.sum() == 25
