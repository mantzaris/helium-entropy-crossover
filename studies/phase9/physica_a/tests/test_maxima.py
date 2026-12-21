from bins import *
import pandas as pd
import os
from certify import Mass, enclose, square, B
from decimal import Decimal, localcontext


def get(n):
    return pd.read_csv(Path(os.environ["TRACK_OUTPUT"]) / "results" / (n + ".csv"))


def test_logs():
    p = np.array([0.11, 0.22, 0.67])
    m = Mass(p)
    w = m.w
    with localcontext() as ctx:
        ctx.prec = 56
        z = [Decimal(float(x)) for x in p]
        z = [x / sum(z) for x in z]
        for j in [1, 2, 4, 8, 16, 32, 64, 128]:
            (l, h), (a, b) = enclose(m, w, j)
            S = Decimal(1) if j == 1 else sum(x**j for x in z)
            assert l <= S.ln() * B <= h
            assert a <= sum(x**j * x.ln() for x in z) * B / S <= b
            w = square(w)


def test_certificate():
    d = get("certificate")
    v = get("switches")
    assert len(d) == 1690 and (d.left_cK >= d.right_cK).all()
    r = d[d.left_cK != d.right_cK]
    assert len(r) == len(v) == 323
    assert (r.alpha_l.values < v.alpha.values).all() and (
        v.alpha.values < r.alpha_r.values
    ).all()
    for atm, g in d.groupby("atm"):
        np.testing.assert_array_equal(g.alpha_l.values[1:], g.alpha_r.values[:-1])
        np.testing.assert_array_equal(g.left_cK.values[1:], g.right_cK.values[:-1])
        for z in get("native").query("atm==@atm").itertuples():
            u = g[(g.alpha_l <= z.order) & (g.alpha_r >= z.order)]
            assert round(z.peak * 100) in set(u.left_cK) | set(u.right_cK)


def test_two_levels():
    # Equal probabilities give the absolute entropy ceiling at all orders.
    T = 1 / np.log(2)
    p = norm(np.array([1.0, 3]) / np.expm1(np.array([1.0, 2]) / T))
    np.testing.assert_allclose([score(p, a) for a in orders], np.log(2))


def test_gradients():
    v = get("slope")
    assert (
        (v.curvature < 0).all()
        and (v.pred_slope < 0).all()
        and abs(v.fd_slope - v.pred_slope).max() < 0.002
    )


def test_refined():
    for n in ("resolution", "frozen", "blur"):
        x = get(n).peak.values.reshape(-1, 7)
        assert (np.diff(x, axis=1) <= 1e-7).all()
    z = get("blur").peak.values.reshape(2, -1)
    np.testing.assert_array_equal(*z)


def test_controls():
    z = get("perturb")
    assert (z.regret <= 2 * z.epsilon + 1e-12).all()
    p = get("controls")
    assert (p.query("model=='shell+sound'").endpoint == 0).all()
    assert get("ramps").remaining_fail.sum() == 164


def test_forecast():
    z = get("forecast").query("held==1")
    assert len(z) == 410 and abs(z.err_mK.mean() - 26.97561) < 1e-5
    assert (z.err_mK <= z.bound_mK + 1e-9).all()
