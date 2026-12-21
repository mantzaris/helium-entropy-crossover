from shell import *
import pandas as pd
import os, pytest


def get(n):
    return pd.read_csv(Path(os.environ["TRACK_OUTPUT"]) / "results" / (n + ".csv"))


def test_inverse():
    k = np.linspace(0.1, 3.6, 4001)
    for kind in ("linear", "pchip", "cubic"):
        for s in [-0.01, 0.01]:
            m = Map(field(kind), s)
            assert m.margin() > 0 and np.diff(m.K(k)).min() > 0
            np.testing.assert_allclose(m.inverse(m.K(k)), k, atol=2e-14, rtol=0)


def test_monotone():
    # One crossing, energy volume alone gives the inverse. Nonreturning bump fails.
    f = PPoly(np.array([[2.0], [0.0]]), [0.0, 3.6])
    with pytest.raises(AssertionError):
        Map(f, 0.01, band=(3.1, 4.1))
    E = np.linspace(0.05, 7, 200)
    volume = E**3 / 24
    np.testing.assert_allclose(f(np.cbrt(volume * 3)), E)


def test_arms():
    v = get("triple")
    assert (
        v.d3.abs().max() < 1e-12
        and v.d5.abs().max() < 1e-12
        and v.d7.abs().max() > 0.0019
    )
    v = get("shell_moments")
    np.testing.assert_allclose(v.moved_volume, v.volume, atol=1e-13, rtol=0)
    assert (v.extra_fifth > 0).all() and (v.arms == 4).sum() == 3


def test_pins():
    p = get("restrictions")
    a = p.query("case=='fixed'")
    assert (
        a.max_shift_mK.max() < 1e-8 and a.ppm70.max() < 0.04 and a.ppm70.min() > 0.038
    )
    assert p.query("status=='checked'").heat_rel.max() < 2e-12


def test_exponent():
    for m, v in get("sharpness").groupby("m"):
        assert (
            abs(
                np.polyfit(np.log(v.h.values[-4:]), np.log(v.err.values[-4:]), 1)[0] - m
            )
            < 0.01
        )


def test_identity_and_bound():
    v = get("anchor_bound")
    assert (v.centered_ppm < v.absolute_ppm).all()
    m = Map(field(), 0)
    np.testing.assert_allclose(integrate(m, 6), integrate(m, 18, True), rtol=1e-11)


def test_linear_acoustic():
    from scipy.integrate import quad

    # Unbounded acoustic limit: normal density/heat = T/(3 c^2)
    b = 18.0
    c = b * kb * 1e-10 / hb
    f = PPoly(np.array([[b], [0.0]]), [0.0, 3.6])
    m = Map(f, 0)
    cv, rho = integrate(m, 200, True, [0.5])[0]
    assert abs(rho / cv / (0.5 / (3 * c * c)) - 1) < 1e-10
