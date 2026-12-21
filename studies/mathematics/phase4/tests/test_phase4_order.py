"""Synthetic tests and fixed-evidence comparisons, independent of private raw data."""

import sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog

base = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(base / "src"), str(base.parents[1])]
from tv_order import prefix, rounded, Q, extremal, areas, flat, steep, limits, radii
from phase4_core import data, tv
import independent as alt


def test_directions_zeros_ties_and_exchange():
    p = [0.75, 0, 0.25]
    q = [0.5, 0.5, 0]
    assert prefix(p, q)["order"] == "peak"
    assert prefix(q, p)["order"] == "later"
    assert prefix(p, p[::-1])["order"] == "tie"
    assert prefix([6, 2, 2], [5, 4, 1])["order"] == "cross"
    assert prefix([1, np.nextafter(1.0, 0.0)], [1, 1])["order"] == "peak"
    assert areas([6, 2, 2], [5, 4, 1], 10)[:2] == (F(1, 50), F(1, 100))


def test_curvature_and_radius():
    p, q = rounded([0.75, 0.25])[0], rounded([0.5, 0.5])[0]
    a = extremal(p, q, 0, 0)
    assert a[:2] == (F(1, 16), 0)
    assert limits(a, F(1, 2), F(3, 2)) == (F(1, 32), True)
    assert limits(extremal(p, q, Q // 8, Q // 8), F(1, 2), F(3, 2))[0] == 0
    assert limits(extremal(p, q, Q // 4, Q // 4), F(1, 2), F(3, 2))[0] < 0
    assert steep(p, Q) == [Q, 0]
    assert flat(p, Q) == ([Q, Q], 2)
    assert radii(1.0, 2.0, 1.0, 0, 0, slack=0) == (Q // 100, Q // 50)
    assert radii(1.0, 2.0, 1.0, 0, 0, inside=True)[0] < Q // 100
    assert tv(np.array([1.0, 0]), np.array([0.0, 1])) == 1.0


def test_small_curvature_lp_and_zero_set():
    # Intervals include the crossing at .3. A linear-program optimizer need only
    # choose the average curvature of each interval when the pointwise
    # minimizing signs leave enough zero set to absorb the normalization.
    p = np.array([0.6, 0.2, 0.2])
    q = np.array([0.5, 0.4, 0.1])
    x = np.unique(np.r_[0, 0.3, p, q, 1.0])
    dx = np.diff(x)
    h = lambda v: np.maximum(v[:, None] - x, 0).sum(0)
    y = h(p) - h(q)
    c = (y[1:] + y[:-1]) * dx / 2
    b = linprog(c, A_eq=dx[None], b_eq=[1], bounds=(0.5, 1.5))
    exact, ok = limits(areas([6, 2, 2], [5, 4, 1], 10), F(1, 2), F(3, 2))
    assert ok and b.success and abs(b.fun - float(exact)) < 1e-12 and exact < 0
    assert not limits((0, 1, 0, F(9, 10)), F(1, 2), F(3, 2))[1]


def test_independent_exhaustion_and_integrals():
    alt.tests()


def test_enlargements_and_witnesses():
    w = data(base, "two_sided")
    for (_, s), a in w.groupby(["box", "slack"]):
        assert (
            len(a) == 61
            and (a.lower <= a.negative_test).all()
            and (a.positive_test <= a.upper).all()
        )
        assert (a.protected ^ a.both).all() and (~a.reverse_protected).all()
    d = data(base, "bounds").query("P!=250 and selected==1 and mask=='raw'")
    for key, x in d.groupby(["P", "method", "box"]):
        assert np.all(np.diff(x.sort_values("mult").lower) <= 1e-14)
    assert (data(base, "actual_forward_order").query("selected==1").lower > 0).all()


def test_split_orders_and_substitute():
    d = data(base, "decomposition")
    assert len(d) == 581
    for a, b in [
        ("generator_first", "distribution_last"),
        ("generator_last", "distribution_first"),
    ]:
        assert max(abs(d[a] + d[b] - d.total)) < 1e-10
    for prefix_, n in [("", 414), ("dense_", 666)]:
        x = data(base, prefix_ + "refit_states").query("step=='pass2'")
        assert len(x) == n and (x.validated == x.score.notna()).all()
        assert x.moment_residual.max() <= 1e-8 and x.kkt.max() <= 1e-7
        assert x.TV.max() < 0.1 and x.window.max() < 0.1


def test_held_fixed_model_and_refit_coverage():
    d = data(base, "refit_contrasts")
    assert len(d) == 24 and d.validated.sum() == 1078
    k = d.query("P==1500 and grid_mK==10")
    assert len(k) == 3 and not k.final_hits_dense_bracket.any()
    r = data(base, "restart_audit").iloc[0]
    assert r.result == "timeout" and r.variation_pct < 0 < r.corner_pct
