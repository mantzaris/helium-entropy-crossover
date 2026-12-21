"""Checked replay of the two authorized, inspected author scripts. No general extraction."""

from m6 import *
from zipfile import ZipFile
import subprocess, tempfile
import pandas as pd
import numpy as np


def replay(archive, scratch):
    assert __debug__ and sha(archive) == CONF["audit"]
    scratch.mkdir(parents=True, exist_ok=False)
    env = dict(
        os.environ,
        PHASE3_OUT=str(scratch / "old"),
        PYTHONPATH=os.pathsep.join(
            str(ROOT / p) for p in ("src", "scripts", "studies", "runs/plan2/cone")
        ),
    )
    log = []
    with ZipFile(archive) as z:

        def member(n):
            return z.read("Helium_phase4_author_audit/" + n)

        for kind in ["original", "confirmation"]:
            work = scratch / kind
            work.mkdir()
            target = (
                ROOT
                / "runs/phase4"
                / ("private" if kind == "original" else "confirmation/private")
            )
            assert target.is_dir()
            env["P4_SCRATCH"] = str(target)
            for name in (
                ["check.py", "check_spin.py"] if kind == "original" else ["check.py"]
            ):
                p = work / name
                p.write_bytes(member(name))
                print(kind, name, sha(p), flush=True)
                if name == "check.py":
                    subprocess.run(
                        [sys.executable, "-B", p], cwd=ROOT, env=env, check=True
                    )
                else:
                    # Author guard requires the temporary output outside the checkout.
                    with tempfile.TemporaryDirectory(
                        prefix="phase6-spin-", dir="/tmp"
                    ) as tmp:
                        dest = Path(tmp) / "spin_comparisons.csv"
                        subprocess.run(
                            [sys.executable, "-B", p, ROOT, "--output", dest],
                            cwd=ROOT,
                            env=env,
                            check=True,
                        )
                        (work / dest.name).write_bytes(dest.read_bytes())
            for p in sorted(work.glob("*.csv")):
                orig = member(p.name)
                ok = orig == p.read_bytes()
                log.append(
                    dict(
                        tree=kind,
                        file=p.name,
                        rows=len(read(p)),
                        original=hashlib.sha256(orig).hexdigest(),
                        replay=sha(p),
                        identical=ok,
                    )
                )
                print(kind, p.name, len(read(p)), ok, flush=True)
                if not ok:
                    import io

                    pd.testing.assert_frame_equal(
                        pd.read_csv(io.BytesIO(orig)),
                        pd.read_csv(p),
                        atol=1e-12,
                        rtol=0,
                    )
    assert len(log) == 9
    save("audit_digest", log)
    return scratch / "original"


def compare(folder):
    rows = []
    rr = read(folder / "all_radii.csv")
    keys = lambda r: (int(r["pct"]), int(r["P"]), r["method"])
    p = {keys(r): r for r in read(OUT / "path_checks.csv")}
    s = {(r["pct"], r["id"]): r for r in read(OUT / "conflicts.csv")}
    teams = {r["pct"]: r for r in read(OUT / "sensitivity.csv")}
    assert len(p) == len(rr) == 305
    for r in rr:
        key = (
            int(r["TV_percent_of_report"]),
            round(float(r["pressure_atm"]) * 100),
            r["method"],
        )
        a = p.pop(key)
        excluded = r["classification"] == "excluded"
        assert excluded == (a["excluded"] == "True")
        for k, b in [("selected_K", "peak"), ("best_competitor_K", "strongest")]:
            assert round(100 * float(r[k])) == int(a[b])
        assert r["accepted_count"] == a["accepted"]
        kind = a["rule"]
        alt = key == (90, 1200, "bspline")
        if not excluded:
            if alt:
                kind = "separate90"
            tail = {
                "common": "1273/1500",
                "separate": "843/1000",
                "separate90": "12641/15000",
            }[kind]
            assert r["tail_curvature"] == tail
            assert (
                r["changes"]
                == {
                    "common": "0.00250 -1 | 0.01400 +1",
                    "separate": "0.00725 +1",
                    "separate90": "0.00705 +1",
                }[kind]
            )
            assert float(r["initial_curvature"]) == (1.5 if kind == "common" else 0.5)
            runner = int(a["nearest"])
            if alt:
                vals = [
                    (float(b[kind]), int(b["rival"]))
                    for b in read(OUT / "all_competitors.csv")
                    if keys(b) == key
                ]
                runner = min(vals)[1]
            assert round(float(r["witness_runner_up_K"]) * 100) == runner
        d = [
            float(r[k]) - float(a[m])
            for k, m in [
                ("next_lower", "next_lower"),
                ("competitor_lower", "rival_floor"),
                ("certificate_margin", kind or "margin"),
            ]
        ]
        assert max(map(abs, d)) < 1e-12
        rows.append(
            dict(
                pct=key[0],
                P=key[1],
                method=key[2],
                class_match=True,
                d_next=d[0],
                d_strongest=d[1],
                d_certificate=d[2],
                recipe=kind,
                additional_recipe=alt,
            )
        )
    assert not p
    save("audit_paths", rows)
    for r in read(folder / "sensitivity.csv"):
        k = r["TV_percent_of_report"]
        t = teams[k]
        assert [r["excluded"], r["possible_separately"], r["max_simultaneous"]] == [
            t["excluded"],
            t["individual"],
            t["shared"],
        ]
        assert abs(float(t["common_slack"]) - float(r["min_shared_margin"])) < 1e-12
        z = s[k, "small" if k == "90" else "nominal"]
        assert (
            z["eligible"] == r["conflict_on_two_possible"]
            and abs(float(z["ceiling"]) - float(r["weighted_upper"])) < 1e-12
        )
    a = read(folder / "peak_locations.csv")
    preds = read(folder / "pressure_predictions.csv")
    b = read(ROOT / "studies/physics/phase6/results/folds.csv")
    assert len(a) == len(preds) == len(b) // 2 == 61
    t = {
        (r["method"], int(r["P"])): r
        for r in read(OUT / "path_checks.csv")
        if r["pct"] == "100"
    }
    errors = []
    for r in a:
        k = (r["method"], round(100 * float(r["pressure_atm"])))
        v = t.pop(k)
        assert all(
            r[k1] == v1
            for k1, v1 in next(
                u
                for u in preds
                if (u["method"], u["pressure_atm"]) == (k[0], r["pressure_atm"])
            ).items()
        )
        assert all(
            r[k1] == v1
            for k1, v1 in next(
                u
                for u in rr
                if (u["method"], u["pressure_atm"], u["TV_percent_of_report"])
                == (k[0], r["pressure_atm"], "100")
            ).items()
        )
        assert (
            r["bracket_hit"] == v["bracket"]
            and float(r["score_peak_K"]) == int(v["peak"]) / 100
        )
        for c, key in [
            (2, "pressure_absolute_error_mK"),
            (3, "pressure_peak_absolute_error_mK"),
        ]:
            (value,) = [
                float(u["residual_mK"])
                for u in b
                if (u["method"], round(100 * float(u["P_atm"])), int(u["columns"]))
                == (*k, c)
            ]
            errors.append(abs(float(r[key]) - abs(value)))
    assert max(errors) < 1e-8 and not t
    a = read(folder / "spin_comparisons.csv")
    t = read(OUT / "spin_intervals.csv")
    g = read(OUT / "spin_grid.csv")
    out = []
    assert len(a) == len(t) == 86
    for i, (r, v) in enumerate(zip(a, t)):
        assert int(float(r["case"])) == int(v["case"]) == i
        for j in (0, 1):
            assert all(
                abs(float(r[col + str(j)]) - float(g[i + j][col])) < 1e-14
                for col in ("beta", "field")
            )
        assert abs(float(r["physical"]) - float(v["shannon"])) < 2e-14
        assert r["pair_only"] == v["pair_tag"] and r["all_87"] == v["all_tag"]
        # Sup of second minus first. The independent table uses first minus second.
        if v["all_tag"] == "tie":
            assert not r["lp_lower"]
            continue
        lo, hi, res = map(float, [r["lp_lower"], r["lp_upper"], r["lp_residual"]])
        inset = -float(v["all_inner_lo"])
        outer = -float(v["all_lo"])
        assert res < 1e-8 and max(lo, inset) <= min(hi, outer) + 1e-10
        assert lo > 1e-9 if v["all_tag"] == "reversible" else hi < -1e-9
        out.append(
            dict(
                case=i,
                audit_inner=lo,
                audit_outer=hi,
                inner=inset,
                outer=outer,
                lp_residual=res,
                status=v["all_tag"],
            )
        )
    save("audit_spin", out)
    dump(
        "audit_comparison",
        dict(
            rows=len(rr),
            max_path_error=max(
                abs(r[k])
                for r in rows
                for k in ["d_next", "d_strongest", "d_certificate"]
            ),
            fold_errors=len(errors),
            max_fold_error_mK=max(errors),
            spin_matches=len(a),
            max_spin_residual=max(v["lp_residual"] for v in out),
            max_audit_spin_gap=max(v["audit_outer"] - v["audit_inner"] for v in out),
        ),
    )
    print(
        "All 305 TV cases, 5 scales, 122 errors, 61 locations and 86 comparisons checked"
    )


if __name__ == "__main__":
    compare(
        replay(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
        if len(sys.argv) > 2
        else Path(sys.argv[1])
    )
