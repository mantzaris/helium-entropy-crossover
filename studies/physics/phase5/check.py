"""Offline evidence audit. Run with the standard library, without -O."""

import csv
import hashlib
import json
import math
from fractions import Fraction as Q
from pathlib import Path

B = Path(__file__).resolve().parent
R = B / "results"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def rows(name):
    with (R / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def load(name):
    return json.loads((R / (name + ".json")).read_text())


def check_hash(p):
    seen = set()
    for line in (B / p).read_text().splitlines():
        code, name = line.split("  ", 1)
        path = B / name
        assert name not in seen and path.resolve().is_relative_to(B) and path.is_file()
        assert not path.is_symlink() and sha(path) == code, name
        seen.add(name)
    return seen


def close(x, y, tol=1e-6):
    assert math.isfinite(float(x)) and abs(float(x) - y) < tol, (x, y)


def main():
    if not __debug__:
        raise RuntimeError("Use normal Python mode for evidence verification")
    manifest = check_hash("MANIFEST.sha256")
    assert len(check_hash("configs/pre_audit.sha256")) == 11
    assert all(
        x["equal"] == "True" and x["archive_hash"] == x["replay_hash"]
        for x in rows("audit_replay")
    )
    for entry in rows("reproduction"):
        assert (
            sha(R / entry["file"]) == entry["sha256_replay"]
            and entry["identical"] == "True"
        )
    assert len(rows("reproduction")) == 86
    c = rows("PHYS-P5_claims")
    assert len(c) == 38 and len(set(r["ID"] for r in c)) == len(c)
    for v in c:
        assert v["Evidence"].split() and all(
            name in manifest for name in v["Evidence"].split()
        ), v
        assert len(v) == 8
    fig = rows("PHYS-P5_figures")
    count = 0
    assert len(fig) == 6
    for item in fig:
        p = B / "figures" / item["figure"]
        d = json.loads((p / "metadata.json").read_text())
        for k, v in d["inputs"].items():
            assert sha(R / (k + ".csv")) == v
        for k, v in d["hashes"].items():
            assert sha(p / k) == v
        with (p / "points.csv").open(newline="") as f:
            a = list(csv.DictReader(f))
        assert len(a) == int(item["points"]) and d["dpi"] >= 300
        count += len(a)
    assert count == 4037
    for name in ["PRB_TECHNICAL_APPENDIX", "PRB_RESEARCH_REPORT"]:
        pdf = (B / "report" / (name + ".pdf")).read_bytes()
        assert pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF")
    # Exact arithmetic from the independent three-row transcription, without logs.
    T = list(map(Q, ["0.4928", "0.501607656", "0.5071"]))
    y = list(map(Q, ["0.00934200", "0.0102867", "0.0102100"]))
    r = (1 / T[1] - 1 / T[2]) / (1 / T[0] - 1 / T[2])
    a, b, c0 = [u * v * v for u, v in zip(y, T)]
    e = r * a + (1 - r) * c0
    limit = (999 * b / 1000 - e) / (b / 50 + e / 100)
    j = load("rational_test")
    assert limit == Q(j["lower_numerator"], j["lower_denominator"]) > Q(1236, 1000)
    z = rows("chord_test")
    h = next(
        v
        for v in z
        if v["model"] == "fixed"
        and float(v["correction"]) == 1
        and float(v["temperature_mK"]) == 0
    )
    assert int(h["failures_at_one"]) == 143 and int(h["triples"]) == math.comb(66, 3)
    close(h["min_scale"], 1.35120575)
    assert len(rows("energy_residuals")) == 1010
    assert (
        len(rows("thermal_observations")) == 66
        and max(float(v["native_pct"]) for v in rows("thermal_observations")) < 0
    )
    assert sum(v["necessary_pass"] == "True" for v in rows("series_offsets")) == 287
    expected = {
        "original": (31.456722, -4.069246),
        "D1": (5.756046, -0.580016),
        "D2": (10.697716, -1.160562),
        "D4": (19.826938, -2.325320),
        "uniform": (14.626449, 0.786012),
        "shell_one": (0.499049, -0.012451),
        "native_one": (16.633739, 0.823335),
        "smooth_one": (13.889847, -0.156824),
    }
    p = {(v["pair"], float(v["sigma"])): float(v["d_mK"]) for v in rows("profiles")}
    q = rows("root_checks")
    assert len(q) == 1240 and len(p) == 620
    for v in q:
        assert float(v["fl"]) < 0 < float(v["fr"]) and float(v["fleft"]) < 0 < float(
            v["fright"]
        )
    u = {(v["pair"], float(v["sigma"]), v["side"]): float(v["root"]) for v in q}
    for k, value in p.items():
        close(value, (u[k + ("plus",)] - u[k + ("minus",)]) * 1000, 1e-9)
    for k, (a, b) in expected.items():
        close(p[k, 0], a)
        close(p[k, 50], b)
    for v in rows("contacts"):
        assert v["resolved"] == "True" and float(v["left"]) * float(v["right"]) < 0
        assert all(abs(float(v[k])) > float(v[k + "_error"]) for k in ["left", "right"])
    assert len(rows("catalogue_roots")) == 290
    ids = rows("catalogue_ids")
    keep = {int(v["first_identical"]) for v in ids}
    assert len(keep) == 141
    grid = rows("allowances")
    assert len(grid) == 10368 and not any(
        int(v["spectra"])
        for v in grid
        if float(v["E_limit"]) == float(v["C_limit"]) == 1
    )
    # Reconstruct the signed pair differences and representative census cells
    # from exported spectra identifiers and individual roots.
    for family, LE, LC in [
        ("native", 8, 5),
        ("native", 7, 5),
        ("smooth", 4, 6),
        ("smooth", 3.5, 5.5),
    ]:
        X = [a for a in rows("catalogue_roots") if a["family"] == family]
        Y = rows("pairs_" + family)
        assert len(Y) == 10440
        ok = []
        for v in Y:
            i, j = int(v["left"]), int(v["right"])
            assert 0 <= i < j < 145
            for s in ("0", "5", "20", "50"):
                close(
                    v["d" + s],
                    1000 * (float(X[i]["T" + s]) - float(X[j]["T" + s])),
                    1e-9,
                )
            a, b = float(v["d0"]), float(v["d50"])
            close(v["R"], max(min(a, -b), min(-a, b)), 1e-10)
            if float(v["E"]) <= LE and float(v["C"]) <= LC and i in keep and j in keep:
                ok.append(v)
        for row in grid:
            if (
                row["family"] != family
                or row["model"] != "common"
                or float(row["E_limit"]) != LE
                or float(row["C_limit"]) != LC
            ):
                continue
            winners = [v for v in ok if float(v["ppm"]) <= float(row["ppm_limit"])]
            assert int(row["distinct_pairs"]) == len(winners)
            assert int(row["distinct_reversals"]) == sum(
                float(v["R"]) > 0.01 for v in winners
            )
            if winners:
                for k in ("0", "5", "20", "50"):
                    close(
                        row["S" + k],
                        max(abs(float(v["d" + k])) for v in winners),
                        1e-10,
                    )
    assert len(rows("starts")) == 300 and len(rows("continuous_verified")) == 75
    for v in rows("continuous_verified"):
        assert v["valid"] == "True" and all(
            float(v[k]) <= float(v[k2]) + 1e-10
            for k, k2 in [("E", "Elim"), ("C", "Clim"), ("ppm", "budget")]
        )
    accepted = [v for v in rows("interval_checks") if v["accepted"] == "True"]
    assert len(accepted) == 10 and max(float(v["upper_ppm"]) for v in accepted) <= 1
    w = load("robust")
    a = load("selected")
    for arr, first, second in zip(
        w["coeff"], a["shell_one"]["coeff"], a["shell_turn"]["coeff"]
    ):
        assert sum(abs(x) for x in arr) <= 1 + 1e-10
        for u0, y0, z0 in zip(arr, first, second):
            close(u0, w["one_weight"] * y0 + w["turn_weight"] * z0, 1e-12)
    x = [v for v in rows("crossed") if v["shape"] in ["linear", "pchip", "cubic"]]
    assert len(set((v["shape"], v["width"], v["kernel"]) for v in x)) == 18
    for v in x:
        assert (
            min(
                float(v["d0"]) - float(v["error0"]),
                -float(v["d50"]) - float(v["error50"]),
            )
            > 0.0818
        )
    assert float(rows("robust_interval")[0]["upper_ppm"]) < 0.414
    t = [v for v in rows("tube") if int(v["bits"]) == 20]
    assert len(t) == 2 and all(int(v["lower_int"]) > int(v["upper_int"]) for v in t)
    close(1000 * (float(t[1]["T"]) - float(t[0]["T"])), 0.96, 1e-10)
    print(
        f"Verified {len(manifest)} sealed files, {len(c)} claims, {count} plotted rows and 86 replay digests"
    )
    print(
        "Recomputed the rational bound, 1240 root signs, census slices, blend and ordering checks"
    )
    print(
        "Conditional research record. No raw-data or experimental validation is implied by this check."
    )


if __name__ == "__main__":
    main()
