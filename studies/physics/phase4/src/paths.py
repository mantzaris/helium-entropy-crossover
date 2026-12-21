"""Reconstruct qualification, censoring and path diagnostics from row-level data."""

from phase4_core import *
from itertools import groupby


def blocks(ok, second):
    # Map blocks under the documented release algorithm; number checked, membership inferred.
    ans = []
    for on, g in groupby(range(len(ok)), lambda i: ok[i]):
        ids = list(g)
        if not on:
            continue
        if second and len(ids) > 2:
            ans.append(ids[:2])
            ids = ids[2:]
        ans.extend([ids[i : i + 5] for i in range(0, len(ids), 5)])
    return ans


def summarize(a, unit):
    v = a.error_mK.to_numpy()
    return dict(
        unit=unit,
        rows=len(v),
        pressures=a.P.nunique(),
        unique_pairs=len(a.drop_duplicates(["P", "peak"])),
        negative=sum(v < -1e-9),
        zero=sum(abs(v) <= 1e-9),
        positive=sum(v > 1e-9),
        median_signed=np.median(v),
        median_abs=np.median(abs(v)),
        mean_abs=np.mean(abs(v)),
        max_abs=max(abs(v)),
        inside=a.inside.sum(),
        one_step=a.within.sum(),
        median_over_pressure=a.groupby("P").absolute_mK.median().median(),
    )


def run():
    d = scores()
    g = statecols(read(H / "original_survey/entropy_traces.csv")).sort_values(
        ["P", "method", "t"]
    )
    k = d.query("P!=250")
    assert len(k) == len(g) == 1449
    for n in ["P", "method", "t", "accepted"]:
        assert np.array_equal(k[n].values, g[n].values)
    errs = {
        c: float(np.nanmax(abs(k[c].values - g[b].values)))
        for c, b in [
            ("score", "entropy"),
            ("normalized", "normalized"),
            ("native_TV_pct", "TV_pct"),
        ]
    }
    log = read(H / "original_survey/stage_status.csv").fillna("")
    log["P"] = np.rint(log.P_atm * 100).astype(int)
    log["timeout"] = (log.baseline_outcome == "timeout") | (
        log.worker_status == "timeout"
    )
    log["phase"] = log.stage.str.split("_").str[0]
    logs = (
        log.groupby(["phase", "worker_status", "baseline_outcome"], dropna=False)
        .size()
        .reset_index(name="count")
    )
    save(P, "stage_counts", logs)
    cr = data(P, "target_brackets").query("source=='raw'")
    grid = lambda p, name: cr[
        (cr.P == p) & (cr.grid == name) & (cr["count"] > 0)
    ].to_dict("records")
    groups = []
    states = []
    peaks = []
    pairs = []
    masks = []
    for (p, m), a in d.groupby(["P", "method"]):
        t = a.t.to_numpy()
        ok = a.accepted.to_numpy().astype(bool)
        v = a.score.to_numpy()
        step = 1 if p == 250 else 5
        assert np.array_equal(t, np.arange(10, 211 if step == 1 else 121, step))
        assert np.array_equal(np.isfinite(v), ok)
        fields = a.filter(regex=r"^beta_|TV_pct").notna().to_numpy()
        assert (fields == ok[:, None]).all()
        assert np.nanmax(abs(a.normalized - v / np.nanmax(v))) < 1e-12
        z = log[(log.P == p) & (log.method == m)]
        times = z[z.timeout]
        tags = times.stage.tolist()
        direct = np.zeros(len(t), bool)
        candidate = direct.copy()
        cover = direct.copy()
        mapped = True
        if p != 250:
            for i in range(len(t)):
                rec = z[z.stage == f"baseline_{i:03d}"].iloc[0]
                assert ok[i] == (rec.baseline_outcome != "no saved iterate")
                direct[i] = rec.timeout
                candidate[i] = f"candidates_{i:03d}" in tags
            for passid in [1, 2]:
                b = blocks(ok, passid == 2)
                names = [f"pass{passid}_block{j:03d}" for j in range(len(b))]
                if set(names) != set(z[z.phase == f"pass{passid}"].stage):
                    mapped = False
                    continue
                for name, ids in zip(names, b):
                    if name in tags:
                        cover[ids] = True
        y = np.where(ok, v, np.nan)
        ids = maxima(t, y, step)
        order = sorted(ids, key=lambda i: -y[i])
        mx = np.nanmax(y)
        gl = t[np.isclose(y, mx, atol=1e-12, rtol=0)]
        common = dict(P=p, method=m)
        for i in range(len(t)):
            states.append(
                dict(
                    **common,
                    t=t[i],
                    accepted=int(ok[i]),
                    relative=y[i] / mx,
                    local=int(i in order),
                    baseline_timeout=int(direct[i]) if step == 5 else None,
                    candidate_timeout=int(candidate[i]) if step == 5 else None,
                    inferred_block=int(cover[i]) if mapped and step == 5 else None,
                    all_timeouts=len(times) if step == 5 else None,
                )
            )
        upper = max(y[order], default=-np.inf)
        chosen = [i for i in order if abs(y[i] - upper) <= 1e-12 * max(1, abs(upper))]
        groups.append(
            dict(
                **common,
                n=len(t),
                accepted=ok.sum(),
                missing=" ".join(map(str, t[~ok])),
                global_t=" ".join(map(str, gl)),
                local=len(ids),
                peak=t[order[0]] if order else None,
                ntied=len(chosen),
                runner=t[order[1]] if len(order) > 1 else None,
                runner_gap=(upper - y[order[1]]) / mx if len(order) > 1 else None,
                TVmean=a.native_TV_pct.mean(),
                TVmax=a.native_TV_pct.max(),
                windowmax=a.window_TV_pct.max(),
                path_timeout=len(tags) if p != 250 else None,
                baseline_count=direct.sum() if p != 250 else None,
                candidate_count=candidate.sum() if p != 250 else None,
                block_mapped=mapped if p != 250 else None,
                timeout_stages=" ".join(tags),
            )
        )
        for nr, i in enumerate(order):
            row = dict(
                **common,
                peak=t[i],
                next_t=t[i + 1],
                step=step,
                selected=int(i in chosen),
                local_count=len(ids),
                ordinal=nr + 1,
                decline_ratio=(y[i] - y[i + 1]) / mx,
                complete=int(ok.all()),
                no_timeout=int(not tags) if step == 5 else None,
                base_timeout=int(direct[i]) if step == 5 else None,
                candidate_timeout=int(candidate[i]) if step == 5 else None,
                block_timeout=int(cover[i]) if mapped and step == 5 else None,
                pair_direct=int((direct | candidate)[i : i + 2].any())
                if step == 5
                else None,
                pair_inferred=int((direct | candidate | cover)[i : i + 2].any())
                if mapped and step == 5
                else None,
            )
            peaks.append(row)
            for name in ["reported", "dense"]:
                for b in grid(p, name) or [None]:
                    pairs.append(
                        dict(
                            **row,
                            grid=name,
                            **(
                                {k: b[k] for k in ["crossing", "lo", "hi", "root"]}
                                if b
                                else {}
                            ),
                            **signedpair(t[i], b, step),
                        )
                    )
    z = save(P, "paths", groups)
    save(P, "score_states", states)
    save(P, "peaks", peaks)
    e = save(P, "paired", pairs)
    fixed = data(M, "fixed_controls")
    ff = []
    for a in fixed.itertuples():
        if not np.isfinite(a.selected):
            continue
        for b in grid(a.P, "reported"):
            ff.append(
                dict(
                    P=a.P,
                    method=a.method,
                    peak=a.selected,
                    root=b["root"],
                    **signedpair(a.selected, b, 1 if a.P == 250 else 5),
                )
            )
    ff = save(P, "paired_fixed", ff)
    rows = []
    press = []
    for name, dg in e.groupby("grid"):
        co = dg.query("P!=250")
        sel = co[co.selected == 1]
        for label, sub in [
            ("selected", sel),
            ("complete", sel.query("complete==1")),
            ("no_timeouts", sel.query("no_timeout==1")),
            ("single", sel.query("local_count==1")),
            ("no_direct_pair", sel.query("pair_direct==0")),
            ("all_local", co),
            (
                "any_peak",
                co.sort_values(["absolute_mK", "ordinal"]).drop_duplicates(
                    ["P", "method"]
                ),
            ),
            ("fine", dg.query("P==250 and selected==1")),
        ]:
            for key in ["pooled"] + FAMILIES:
                a = sub if key == "pooled" else sub[sub.method == key]
                if len(a):
                    rows.append(dict(grid=name, subset=label, **summarize(a, key)))
                else:
                    rows.append(
                        dict(grid=name, subset=label, unit=key, rows=0, pressures=0)
                    )
            for p, f in sub.groupby("P"):
                press.append(
                    dict(grid=name, subset=label, P=p, **summarize(f, "methods"))
                )
    for (fine, key), sub in ff.groupby([ff.P == 250, "method"]):
        rows.append(
            dict(
                grid="reported",
                subset="fixed_fine" if fine else "fixed",
                **summarize(sub, key),
            )
        )
    save(P, "pressure_errors", press)
    s = save(P, "tracking", rows)
    dump(
        P / "results/trace_audit.json",
        dict(
            max_differences=errs,
            stage_rows=len(log),
            matched_coarse_rows=len(g),
            accepted_masks_match=True,
            unmapped_block_paths=int((z.block_mapped == False).sum()),
        ),
    )
    print(errs)
    print(z.groupby("method").local.value_counts())
    print(
        s.query(
            "grid=='reported' and (unit=='pooled' or subset=='fixed' or subset=='selected')"
        ).to_string(index=False)
    )


if __name__ == "__main__":
    run()
