from paths import *
from design import anchors, loss
import os, pytest


def get(n):
    return pd.read_csv(Path(os.environ["TRACK_OUTPUT"]) / "results" / (n + ".csv"))


def test_integrate():
    for x, y in tables().values():
        for a, b in cfg["windows"]:
            c = make(x, y)
            assert abs(exact(x, y, a, b) - c.heat(a, b)) < 1e-11
            assert abs(c.final(a, c.heat(a, b)) - b) < 1e-12
        with pytest.raises(ValueError):
            c.heat(0.2, 0.6)
        with pytest.raises(ValueError):
            c.final(0.4, 100)


def test_db():
    np.testing.assert_allclose(
        recommended()(np.arange(50, 86, 5) / 100),
        [9.939, 13.59, 18.77, 26.65, 39.19, 59.01, 89.76, 136.1],
        rtol=0.0004,
    )


def test_transformation():
    for x, y in tables().values():
        c = make(x, y)
        f = calibrated(c, 0.001, 0.001, 0.025)
        h = lambda t: t + 0.001 + 0.001 * (t - 0.6) + 0.025 * (t - 0.6) ** 2
        assert abs(c.heat(0.4, 0.8) - f.heat(h(0.4), h(0.8))) < 1e-10
        v = c.final(0.4, 10)
        der = (
            calibrated(c, 1e-6).final(0.4, 10) - calibrated(c, -1e-6).final(0.4, 10)
        ) / 2e-6
        assert abs(der - (1 - c(0.4) / c(v))) < 1e-7


def test_units():
    assert abs(sat(0.8) / 1.475 - 1) < 0.0002
    assert get("impact").membership_changes.sum() == 0
    assert get("units").max_delta_ppm.iloc[0] < 20


def test_median():
    c = recommended()
    a = 0.4
    b = c.final(0.4, 10)
    sites = anchors(c, a, b)
    assert abs(c.heat(a, sites["median"][0]) - 5) < 1e-10
    assert loss(c, a, b, sites["median"]) < loss(c, a, b, sites["mid"])
    d = get("synthetic").query("model=='adversarial'")
    np.testing.assert_allclose(d.error_mJ, d.bound_mJ, atol=1e-10)


def test_holdout():
    m = get("holdout").query("method=='median'")
    assert len(m) == 3 and m.err_mK.abs().max() < 0.26 and m.worst_1pct.max() > 1.4


def test_paths():
    U, C = fixed()
    h = 1e-6
    assert abs((U(0.7 + h) - U(0.7 - h)) / (2 * h * C(0.7)) - 1) < 1e-8
    assert (get("paths").svp_work_mJ > 0).all()
