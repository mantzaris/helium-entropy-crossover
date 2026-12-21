"""No restricted input or external archive is used here."""

from pathlib import Path
import sys, json, csv, math, copy
import pytest

base = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(base / "src"))
import certificate as c, contact6 as t
from b6source import read, Q

d = base / "results"
obj = json.loads((d / "certificate.json").read_text())
ct = json.loads((d / "contact.json").read_text())


def test_integer_enclosure():
    from decimal import Decimal, localcontext

    with localcontext() as z:
        z.prec = 140
        for x in (0, "0.001", "0.01", "40", "60", "99.1"):
            lo, hi = c.expbox(Q(x))
            assert lo <= (-Decimal(x)).exp() * c.S <= hi
    assert c.bose(Q(0)) == (1, 1)
    assert c.up(-5, 3) == -1


def test_dual_and_contact():
    c.verify(d)
    t.check(d)
    assert Q("1.37847144720798") <= Q(ct["proof"]["ratio"]) < Q("1.37847144720810")
    assert ct["proof"]["largest_integer"] < 0 and Q(ct["proof"]["tail"]) < 0


@pytest.mark.parametrize("kind", ["row", "sign", "scale"])
def test_reject_broken_certificate(kind):
    a = copy.deepcopy(obj["coeff"])
    if kind == "row":
        a[2]["id"] += 1
    if kind == "sign":
        a[0]["c"] = str(-Q(a[0]["c"]))
    if kind == "scale":
        a[2]["a"] = str(10 * Q(a[2]["a"]))
    with pytest.raises(AssertionError):
        c.dual(a)


def test_bad_weight():
    m = copy.deepcopy(obj["witnesses"][0])
    m["atoms"][1][1] = "-1"
    with pytest.raises(AssertionError):
        c.primal([], m)


def test_wrong_measurement_digest(tmp_path):
    p = tmp_path / "fake"
    p.write_bytes(b"1")
    with pytest.raises(ValueError):
        c.extract(p)


def test_collocation_and_negative_polynomial():
    M, u = t.transform()
    n = t.D
    for i, row in enumerate(M):
        for j in range(n + 1):
            assert (
                sum(
                    v * math.comb(n, j) * k**j * (n - k) ** (n - j)
                    for k, v in enumerate(row)
                )
                == int(i == j) * n**n * u
            )
    with pytest.raises(AssertionError):
        t.certify([1] * 13, 0)


def test_counts_and_membership():
    a = [
        r
        for r in read(d / "failed_triples.csv")
        if r["path"] == "1" and r["case"] == "fixed"
    ]
    assert [sum(r["span"] == k for r in a) for k in ["GW", "GP", "GWP"]] == [83, 3, 57]
    assert len(set((r["first"], r["middle"], r["last"]) for r in a)) == len(a) == 143
    assert sum(int(r["uses"]) for r in read(d / "row_participation.csv")) == 429
    assert (
        len(read(d / "replay_rows.csv")) == 462
        and len(read(d / "contact_rows.csv")) == 66
    )
    assert [
        int(r["failed"])
        for r in read(d / "source_tests.csv")
        if r["path"] == "1" and r["case"] == "fixed"
    ] == [0, 0, 0, 83, 3, 0, 143]


def test_moments_and_shifts():
    for r in read(d / "response_moments.csv"):
        assert (
            abs(float(r["mass"]) - 1) < 1e-12
            and abs(float(r["mean"])) < 1e-12
            and abs(float(r["second"]) - 1) < 1e-12
        )
    a = read(d / "window_shifts.csv")
    for r in a:
        value = float(r["delta_mK"])
        assert abs((float(r["plus"]) - float(r["minus"])) * 1e3 - value) < 1e-10
        if r["rms_mK"] in ("0", "50"):
            assert (value > 0) == (
                r["rms_mK"] == "0"
                or (r["pair"] == "shell_one" and r["kernel"] == "logistic")
            )
            assert abs(value) > float(r["error_mK"])
    assert all(
        float(r["fminus"]) < 0 < float(r["fplus"]) for r in read(d / "window_roots.csv")
    )
    assert max(abs(float(r["relative"])) for r in read(d / "cusp_check.csv")) < 2e-12


def test_physical_and_pressure():
    assert len(read(d / "joint_rows.csv")) == 6456
    for r in read(d / "limits.csv"):
        assert (
            float(r["E"]) < 3.5
            and float(r["C"]) < 6
            and float(r["refined"]) < float(r["upper_ppm"]) < 1
        )
    p = read(d / "pressure.csv")
    assert [
        float(t["mae_mK"]) < float(r["mae_mK"]) for r, t in zip(p[::2], p[1::2])
    ] == [True, False, True]
    assert len(read(d / "folds.csv")) == 122
    assert all(float(r["lower_margin"]) > 0 for r in read(d / "cross_replay.csv"))


def test_figure_points():
    for p in (base / "figures").glob("*/metadata.json"):
        meta = json.loads(p.read_text())
        assert (
            len(read(p.parent / "points.csv")) == meta["points"]
            and (base / meta["script"]).exists()
        )
    assert len(read(d / "window_roots.csv")) == 68
