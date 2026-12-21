"""Physics checks use analytic or synthetic fixtures plus the sealed receipt."""

from pathlib import Path
import sys

sys.path[:0] = [
    str(Path(__file__).resolve().parents[1] / "src"),
    str(Path(__file__).resolve().parents[2]),
]
from benchmarks import *


def test_bose_order():
    E = np.geomspace(1e-8, 15, 100)
    assert min(np.diff(E / (-np.expm1(-E / 0.7)))) > 0
    assert min(np.diff(np.expm1(E / 0.4) / np.expm1(E / 0.95))) > 0
    e = np.array([1.0, 8.0])

    def r(t):
        a = np.array([1.0, 1e4]) / np.expm1(e / t)
        return a[1] / a[0]

    assert r(0.4) < r(0.8) and 1 / r(0.4) > 1 / r(0.8)


def test_gaussian():
    E = np.array([0.1, 0.3, 1.0, 1.5, 2.0, 3.0, 4.9, 7.9, 9.0])
    for s in [2.0, 4.0]:
        q = kernel(E - 7.5, 0.15, s) / kernel(E - 4.5, 0.15, s)
        assert np.all(np.diff(q) > 0)
    assert abs(amp(1)[0] - 1.0006109) < 5e-7
    assert abs(amp(64)[0] * 8 - 1.021131) < 1e-6


def synthetic():
    q = np.linspace(0, 3, 121)
    e = np.minimum(q * 20, 8.5 + 37 * (q - 1.9) ** 2)
    return q, e


def test_three_integrals():
    q, e = synthetic()
    for kind in ("linear", "pchip", "joined"):
        z = Spectrum(q, e, kind).prepare(0.70, 24)
        for s in [0, 0.02]:
            m = z.direct(8.51, 4 / 256, s, 0.70, 32)
            assert abs(z.convolution(8.51, 4 / 256, s, 24) / m - 1) < 1e-8
            assert abs(z.direct(8.51, 4 / 256, s, 0.70, adaptive=True) / m - 1) < 1e-9


def test_cubic_inverse():
    q, e = synthetic()
    e[abs(q - 1.90) < 0.03] = 8.5
    for kind in ["pchip", "joined"]:
        a = Spectrum(q, e, kind).prepare(0.65)
        b = SmoothSpectrum(q, e, kind).prepare(0.65)
        x = np.r_[a.e, np.linspace(0, 15, 1000), 8.5, 8.5 - 1e-8]
        assert abs(a.cdf(x) - b.cdf(x)).max() / a.F[-1] < 1e-10
        for s in [0, 0.005]:
            assert (
                abs(a.direct(8.51, 0.015, s, 0.65) / b.direct(8.51, 0.015, s, 0.65) - 1)
                < 1e-10
            )


def test_thermo():
    q, e = synthetic()
    z = nodes(q, e, 32, cut=1.1)
    h = 1e-5
    f = lambda t: thermo(*z, t, 1.1)
    assert (
        abs((f(0.70 + h)["U"] - f(0.70 - h)["U"]) / (2 * h * f(0.7)["Cv"]) - 1) < 1e-8
    )
    assert f(0.7)["share_rho"] > f(0.7)["share_N"]


def test_missing_low():
    q = np.arange(0.15, 2.201, 0.002)
    e = np.minimum(q * 19.0, 8.6 + 38 * (q - 1.9) ** 2)
    for m in ["clamped", "Hermite"]:
        x, y = complete(q, e, 19, m)
        assert y[0] == 0 and all(np.diff(y[x < 0.15]) > 0)
        assert min(y[1:]) > 0 and x[-1] <= q[-1] + 1e-10


def test_monotone_roots():
    z = Spectrum(*synthetic())
    for s in [0, 0.02]:
        f = lambda t: peaks(z, t, 4 / 256, s)[0]
        assert min(np.diff([f(t) for t in [0.35, 0.5, 0.6, 0.7, 0.9, 1.2]])) > 0
        v = findroot(z, 4 / 256, s)
        assert v["reason"] == "bracketed" and abs(f(v["root"])) < 1e-7


def test_forecast_receipt():
    forecast(Path(__file__).resolve().parents[1], False)


def test_supremum_at_flat_contact():
    # Mass at the left endpoint would be lost at exactly x0. The one-sided
    # value is larger than every attained smooth peak on the scanned band.
    q = np.array([0.0, 0.8, 1.2, 1.4, 2.0, 2.7])
    e = np.array([0.0, 12.0, 13.0, 8.5, 8.5, 9.2])
    a = Spectrum(q, e).prepare(0.7)
    w = 4 / 256
    x0 = 8.5 + w / 2
    z, x, _ = a.peak((7.0, 10.0), w, 0)
    assert x < x0 and abs(x - x0) < 1e-10
    assert a.sample(np.array([x0]), w, 0)[0] < 0.2 * z
    assert abs(a.direct(x, w, 0, 0.7) / z - 1) < 1e-9
