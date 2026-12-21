"""Replay reviewed code only from the pinned, external PRB archive in new scratch."""

from b6source import *
from certificate import primal, parameters
import importlib.util, subprocess, sys, zipfile, shutil, tempfile
from collections import Counter
import numpy as np

HASH = "2c0672c201589439aca3ff34d7e9e377e26ad546eae3b28940d7a8d3570a221d"


def run(archive, place):
    assert sha(archive) == HASH and __debug__ and Path.cwd() == ROOT
    place = Path(place).resolve()
    assert place.is_relative_to(ROOT / "runs/phase6")
    place.mkdir(parents=True, exist_ok=False)
    scripts = ["calorimetry_check.py", "response_check.py"]
    files = [
        "source_checks",
        "positive_weights",
        "response_checks",
        "dual_check",
        "other_conventions",
    ]
    checks = []
    with zipfile.ZipFile(archive) as z:
        for name in scripts:
            (place / name).write_bytes(z.read("Helium_PRB_phase5_review/" + name))
            checks.append(
                dict(file=name, sha256=sha(place / name), status="pinned source")
            )
            log = subprocess.check_output(
                [sys.executable, "-B", str(place / name)], text=True
            )
            print(log)
            (place / (name + ".txt")).write_text(log)
        for key in files:
            name = key + ".csv"
            assert (
                z.read("Helium_PRB_phase5_review/" + name)
                == (place / name).read_bytes()
            )
            checks.append(
                dict(file=name, sha256=sha(place / name), status="byte equal")
            )
    save("replay_digest", checks)
    spec = importlib.util.spec_from_file_location("author6", place / scripts[0])
    author = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(author)
    t, y, k, w, h = author.read()
    data = extract()
    assert list(zip(t, y, k, w, h)) == [
        (Q(r["T"]), Q(r["Y"]), r["source"], Q(r["pct"], 100), Q(r["h"])) for r in data
    ]
    p = parameters(data)
    assert [(r["id"], Q(r["a"])) for r in p] == list(zip(author.IDS, author.DUAL))
    ours = json.loads((OUT / "certificate.json").read_text())
    a = read(place / "dual_check.csv")[0]
    assert Q(a["lower_fraction"]) == Q(ours["continuum"]["bounds"]["fixed"]["lower"])
    assert all(
        float(a[k]) < 0
        for k in ["max_grid_upper", "fixed_mesh_interval_upper", "tail_upper"]
    )
    comp = []
    atoms = []
    rows = []
    sup = read(place / "source_checks.csv")
    pos = read(place / "positive_weights.csv")
    ref = [r for r in read(OUT / "source_tests.csv") if r["path"] == "1"]

    def validate(m, v, upper):
        item = dict(m)
        item["name"] = "replay_" + item["name"]
        item["atoms"] = v
        u, r = primal(data, item)
        assert (
            u <= float(upper)
            and abs(sum(float(Q(j)) for _, j in v) - 299.9870839848381) < 1e-7
        )
        rows.extend(r)
        atoms.append(item)
        return u

    for d, m, s in zip(sup, ours["witnesses"][:8], ref[:8], strict=True):
        assert d["offsets_mK_G_W_P"] == ("-1/1/0" if m["case"] == "offset" else "0/0/0")
        assert [int(d[v]) for v in ["observations", "triples", "failed_at_one"]] == [
            int(s[v]) for v in ["n", "triples", "failed"]
        ]
        dt = float(d["chord_lower_estimate"]) - float(s["required"])
        assert abs(dt) < 1e-10
        v = [
            [g["energy_K"], g["positive_weight_J_mol_K"]]
            for g in pos
            if g["case"] == d["case"]
        ]
        assert len(v) == int(d["mode_count"])
        u = validate(m, v, d["verified_example_upper_rounded_up"])
        comp.append(
            dict(
                model=m["name"],
                triples=d["triples"],
                violations=d["failed_at_one"],
                delta_threshold=dt,
                own=m["upper"],
                audit_rebounded=u,
                advertised=d["verified_example_upper_rounded_up"],
            )
        )
    for d, m in zip(
        read(place / "other_conventions.csv"),
        [ours["witnesses"][i] for i in [6, 8, 9]],
        strict=True,
    ):
        case = m["case"]
        gain = Q(m["gain"])
        assert gain == Q(d["example_common_fractional_shift"])
        den = [(Q(1, 50) if case == "uniform2" else v) + gain for v in w]
        floor = Q(ours["continuum"]["bounds"][case]["lower"])
        assert Q(d["dual_floor_rounded_down"]) == Q(int(floor * 10**7), 10**7)
        if case == "fixed":
            continue
        modes, _ = author.fit(list(range(66)), t, y, den, [v - gain for v in h])
        v = [[str(e), str(w)] for e, w in modes]
        assert len(v) == int(d["modes"])
        u = validate(m, v, d["example_rounded_up"])
        comp.append(
            dict(
                model=m["name"],
                triples="",
                violations="",
                delta_threshold="",
                own=m["upper"],
                audit_rebounded=u,
                advertised=d["example_rounded_up"],
            )
        )
    dump("replay_atoms", atoms)
    save("replay_rows", rows)
    save("replay_upper", comp)
    rows = []
    for r in read(place / "response_checks.csv"):
        name = "shell_one" if r["example"] == "restricted_sharp" else "mixture"
        (d,) = [
            v
            for v in read(OUT / "window_shifts.csv")
            if v["pair"] == name
            and v["kernel"] == r["response"]
            and v["rms_mK"] == r["sigma_mK"]
        ]
        shift = float(d["delta_mK"])
        diff = shift - float(r["refined_mK"])
        assert abs(diff) < 0.0001 and shift * float(r["refined_mK"]) > 0
        rows.append(
            dict(
                **r,
                independent=shift,
                difference_mK=diff,
                conservative_mK=max(
                    float(d["error_mK"]), abs(diff), float(r["absolute_change_mK"])
                ),
            )
        )
    save("replay_windows", rows)
    zero = float(log.split("Gaussian zero mK")[-1])
    z = read(OUT / "zero_bracket.csv")[0]
    assert float(z["left"]) < zero < float(z["right"])
    save(
        "replay_zero",
        [
            dict(
                audit=zero,
                independent=z["secant"],
                difference=zero - float(z["secant"]),
            )
        ],
    )
    print(
        "Source split, signs, bounds and",
        len(read(OUT / "replay_rows.csv")),
        "rounded residuals checked",
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2])
