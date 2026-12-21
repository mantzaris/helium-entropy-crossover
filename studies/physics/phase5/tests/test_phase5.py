"""Regression and adversarial controls. One integration test needs local sources."""

import json
import sys
from pathlib import Path
from fractions import Fraction
from math import comb
import numpy as np
import pandas as pd
import pytest
from scipy.optimize import linprog
from scipy.integrate import quad

B = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(B / "src"))
import lab as lab5
import independent as independent5
import thermal5
import cone_test
import enclose5
import shell5
import fit5
from catalog5 import margin
from diagnose5 import ou


def frame(name):
    return pd.read_csv(B / "results" / (name + ".csv"), float_precision="round_trip")


def test_atom_edges_and_left_limits():
    q = np.array([1.0, 1.5, 1.9])
    e = np.ones(3) * 8.5
    x = e[0] + np.array([-lab5.W, 0.0])
    mass = (q[-1] ** 3 - q[0] ** 3) / (3 * np.expm1(8.5 / 0.8))
    for side, want in [(1, [mass, 0]), (-1, [0, mass])]:
        f = independent5.direct(q, e, x, lab5.W, 10, side=side)
        np.testing.assert_allclose(f(0.8), want, rtol=3e-15)
    a = independent5.Contacts(q, e, (7.0, 10.0), lab5.W, 10).best(0.8, True)
    assert a["ties"] >= 2 and abs(a["mass"] / mass - 1) < 3e-15


def test_boundary_excludes_unattainable_atom():
    q = np.array([0.0, 0.2])
    e = np.ones(2) * 7.0
    c = independent5.Contacts(q, e, (7.0, 10.0), lab5.W, 10)
    assert 7.0 not in c.lim
    assert c.fixed(0.9).max() == 0


def test_rolle_and_bose_monotonicity():
    # Constant second term gives a simple non-polynomial stationary equation.
    k = independent5.extrema(np.array([-0.5, 0, 0]), np.array([1.0, 0, 0]), 1, 1)
    np.testing.assert_allclose(k, [np.log(2)], atol=1e-12)
    p = independent5.extrema(np.array([0.1875, -1.0, 1]), np.zeros(3), 1, 1)
    np.testing.assert_allclose(p, [0.25, 0.75], atol=1e-12)
    e = np.linspace(1e-6, 18.0, 5000)
    slope = e / (-np.expm1(-e / 0.8)) / 0.8**2
    assert min(np.diff(slope)) > 0


def test_constant_energy_integral_and_conversions():
    assert abs(lab5.MU * 741.8 - 8.60823154256585) < 1e-11
    assert lab5.MCOEF == pytest.approx(6.05965, rel=2e-5)
    q = np.linspace(0.05, 1.4, 24)
    v = np.full_like(q, 8.0)
    x = 8.0 / 0.7
    want = (
        lab5.FACTOR
        * (q[-1] ** 3 - q[0] ** 3)
        / 3
        * x
        * x
        * np.exp(-x)
        / (-np.expm1(-x)) ** 2
    )
    assert lab5.heat(q, v, [0.7])[0] == pytest.approx(want, rel=2e-14, abs=1e-16)
    assert lab5.grey(0.70) == pytest.approx(0.0390363023, abs=1e-10)
    assert lab5.W * 1e3 == 15.625 and lab5.CFG["blur_mK"] == [0, 5, 20, 50]
    assert np.sqrt(8 * np.log(2)) * 28.166 / 1000 / lab5.MU == pytest.approx(
        5.715, abs=0.01
    )


def test_profile_independent_linear_program():
    rng = np.random.default_rng(110)
    for _ in range(20):
        size = 17
        s = rng.choice([0.71, 0.9, 1.0, 1.8], size)
        r = rng.normal(0, 0.6, size)
        cap = 0.32
        loss, shift = fit5.profiles(r, s, cap)
        a = np.column_stack((np.r_[np.ones(size), -np.ones(size)], np.tile(cap - s, 2)))
        z = linprog([0, 1], a, np.r_[r, -r], bounds=[(-cap, cap), (0, None)])
        assert z.success and abs(z.fun - loss) < 1e-11
        assert np.max(abs(r - shift) / (s - cap)) == pytest.approx(loss, abs=1e-12)
    y = np.array([[-0.4, 0.0], [0.4, 0.0]])
    f, _ = fit5.profiles(y, np.array([1.0, 1.0]), 0.5)
    g, _ = fit5.profiles(y, np.array([1.0, 1.0]), 0.5, [0], [1])
    assert g[0] > max(f)


def test_innovations_against_dense_solve():
    q = np.array([0.20, 0.202, 0.206, 0.209, 0.212, 0.236])
    z = np.array([1.0, -2.0, 0.1, 0.3, 0.6, 0.1])
    for width in (0, 0.002, 0.010, 0.040):
        M = np.exp(-abs(np.subtract.outer(q, q)) / width) if width else np.eye(len(q))
        assert ou(z, q, width) == pytest.approx(z @ np.linalg.solve(M, z), rel=2e-13)


def test_bernstein_transform_and_one_panel_error():
    A = thermal5.transform()
    t = np.arange(8) / 7
    Q = np.column_stack([comb(7, j) * t**j * (1 - t) ** (7 - j) for j in range(8)])
    np.testing.assert_allclose(Q @ A, np.eye(8), atol=1e-13)
    q = np.linspace(0, 1, 501)
    e = 12 * q
    same = thermal5.interval(q, e, e, panels=36)
    assert same["sample_ppm"] < 1e-7 and same["upper_ppm"] < 0.01
    assert np.isclose(
        lab5.heat(q, e, [0.67])[0] / lab5.FACTOR,
        quad(
            lambda u: u * u * (6 * u / 0.67 / np.sinh(6 * u / 0.67)) ** 2,
            0,
            1,
            epsabs=1e-15,
        )[0],
        rtol=1e-12,
        atol=1e-17,
    )


def test_necessary_obstruction_exact_and_positive_mixture():
    t = np.array([0.4928, 0.501607656, 0.5071])
    y = np.array([0.009342, 0.0102867, 0.01021])
    w = np.array([0.01, 0.02, 0.01])
    r = cone_test.rational(t, y, w)
    frac = Fraction(r["lower_numerator"], r["lower_denominator"])
    assert Fraction(1236, 1000) < frac < Fraction(12361, 10000)
    assert cone_test.defect(t, y, w * y, lab5.saturation(t))[
        "min_scale"
    ] == pytest.approx(1.35120575, abs=2e-8)
    # Laplace mixture has an independently checkable log-convex transform.
    b = 1 / t
    F = np.exp(-7 * b) + 2 * np.exp(-1.7 * b)
    a = (b[1] - b[2]) / (b[0] - b[2])
    assert F[1] < F[0] ** a * F[2] ** (1 - a)
    assert len(frame("series_offsets").query("necessary_pass")) == 287


def test_exponential_primitive_and_endpoint_order():
    x = np.geomspace(1e-11, 16.0, 501)
    np.testing.assert_allclose(enclose5.occupation(x), 1 / np.expm1(x), rtol=2e-14)
    t = frame("tube").query("bits==20").sort_values("T")
    assert (t.upper_int < t.lower_int).all() and list(t.upper_band) == [1, 0]
    assert np.ptp(t["T"]) * 1e3 == pytest.approx(0.96, abs=4e-12)


def test_full_hypothesis_counts_and_rejections():
    g = frame("allowances")
    assert len(g) == 10368
    assert not g.query("E_limit==1 and C_limit==1").spectra.any()
    z = g.query(
        "family=='native' and model=='common' and E_limit==8 and C_limit==5 and ppm_limit==1"
    ).iloc[0]
    assert (z.distinct_spectra, z.pairs, z.distinct_pairs, z.distinct_reversals) == (
        141,
        457,
        453,
        144,
    )
    assert len(frame("starts")) == 300 and len(frame("continuous_verified")) == 75
    assert (~frame("iterations").passed).sum() == 188
    t = frame("interval_checks")
    assert (
        len(t.query("accepted")) == 10
        and (t.query("factor==1").refined_ppm > 1).sum() == 8
    )
    assert len(t.query("accepted and inward>0")) == 1


def test_order_symmetry_and_signed_control():
    z = frame("shifts")
    np.testing.assert_allclose(margin(-z.d0, -z.d50), z.R, atol=1e-14)
    assert margin(0.0, 0.0) == 0 and margin(2, 3) < 0
    v = frame("independent_pairs").set_index("pair")
    assert (v.loc["base"] == 0).all()
    assert v.loc["D1", "signed_ppm"] < 0 and v.loc["D1", "symmetric_ppm"] > abs(
        v.loc["D1", "signed_ppm"]
    )
    assert v.loc["uniform", "d50"] > 0
    assert max(abs(frame("independent_fit").query("pair!='uniform'").anchor_ppm)) < 1e-7
    assert frame("kernel_check").ratio_ppm.max() < 1e-7


def test_whole_pair_and_negative_controls():
    x = frame("crossed").query("shape in ['linear','pchip','cubic']")
    assert len(x) == 18 and (x.lower_margin > 0.0818).all()
    assert (x.d0 > 0).all() and (x.d50 < 0).all() and (x.mesh501 < 0.414).all()
    p = frame("sensitivity").set_index(["pair", "change"])
    assert p.loc[("shell_one", "logistic"), "d50"] > 0
    assert p.loc[("shell_turn", "double"), "d0"] < 0
    c = frame("PHYS-P5_cubic_compare").iloc[-1]
    assert 0 < c.d0 < 0.01 and c.sum_error_mK < 1e-5
    x = frame("root_checks")
    assert (
        len(x) == 1240
        and ((x.fl < 0) & (x.fr > 0) & (x.fleft < 0) & (x.fright > 0)).all()
    )
    assert x.low_near.sum() == 2


def test_raw_source_controls_if_installed():
    if not (lab5.DATA / "DispersionAllPressures.txt").exists() or not lab5.DB.exists():
        pytest.skip(
            "Local neutron inputs and the NIST PDF are needed for this integration control"
        )
    q, e, x, y, s = lab5.data()
    assert len(x) == 1010 and len(q) == 1727 and len(lab5.adopted()[0]) == 66
    i = np.searchsorted(q, x)
    diff = (e[i] / lab5.MU - y) / s
    assert abs(diff).max() == pytest.approx(5.2) and x[np.argmax(abs(diff))] == 2.112
    assert sum(abs(diff) < 1e-10) == 880
    z, c = lab5.compensated(q, e, 0.0)
    assert np.array_equal(z, e) and c == 0
    for a in (-0.65, 0.65):
        z, c = lab5.compensated(q, e, a)
        assert abs(lab5.heat(q, z, [0.85])[0] / lab5.heat(q, e, [0.85])[0] - 1) < 1e-12
    h, B0 = shell5.classes()["shell"]
    assert np.max(abs(B0[q < 1.72])) == 0
    assert max(shell5.curvature(q, h + b, h) for b in B0.T) < 1
    assert np.argmax(h[: np.searchsorted(q, 1.5)]) == np.searchsorted(q, 1.104)
    assert h[np.searchsorted(q, 1.918)] / lab5.MU == pytest.approx(741.8)
    assert abs(lab5.heat(q, e, [0.7])[0] / lab5.grey(0.7) - 1 + 0.0148230359) < 1e-9
