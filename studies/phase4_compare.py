"""Post-seal, read-only audit of the direct summaries and six prior-review tables.
Run after independent tables and private native vectors have been generated.
"""

from phase4_core import *
import argparse

sys.path.insert(0, str(S / "mathematics/phase4/src"))
from independent import F, integers, hist, flattened, sharp, hinge


def check(folder):
    fields = []
    records = []

    def test(file, keys, records, review=True):
        if review:
            src = folder / "untouched" / (file + ".csv")
            replay = folder / "working" / (file + ".csv")
            assert sha(src) == sha(replay), file
        else:
            src = H / (file + ".csv")
        a = read(src).set_index(keys).sort_index()
        b = pd.DataFrame(records).set_index(keys).sort_index()
        assert a.index.equals(b.index) and a.index.is_unique, (
            file,
            a.index.difference(b.index),
        )
        assert set(a) == set(b), (file, set(a) ^ set(b))
        for k in a:
            x = a[k]
            y = b[k]
            assert x.isna().equals(y.isna()), (
                file,
                k,
                x[x.isna() != y.isna()],
                y[x.isna() != y.isna()],
            )
            g = x.notna()
            if k in ("series", "status"):
                assert x.equals(y)
                err = 0
            else:
                dz = abs(x[g].astype(float) - y[g].astype(float))
                err = dz.max() if g.any() else 0.0
                tol = (
                    1e-9
                    if k == "rational_recheck"
                    else (
                        1e-6
                        if k.endswith("mK")
                        else 1e-8
                        if file == "height_ratios"
                        else 1e-10
                    )
                )
                assert err <= tol, (file, k, err, dz.nlargest(3))
            fields.append(
                dict(
                    source="review" if review else "direct",
                    table=file,
                    field=k,
                    rows=len(a),
                    finite=int(g.sum()),
                    max_abs=err,
                    sha256=sha(src),
                    byte_replay=int(review),
                )
            )

    d = scores().set_index(["P", "method", "t"])
    paths = data(P, "paths")
    br = data(P, "target_brackets").query('source=="raw"').set_index(["P", "grid"])
    w = data(P, "windows")
    f = data(P, "fine_forward")
    o = (
        data(M, "majorization")
        .query('mask=="raw" and selected==1')
        .set_index(["P", "method"])
    )
    selections = data(P, "paired").query('grid=="reported"')
    b = (
        data(M, "bounds")
        .query('mask=="raw" and selected==1 and box=="default" and mult==1')
        .set_index(["P", "method"])
    )
    ms = []
    loc = []
    pr = []
    cr = []
    oset = []
    cm = []
    fc = []
    dif = []
    fine = []
    align = []
    grid = data(P, "target_grid")
    fixed = data(M, "fixed_controls")
    for p, g in paths.groupby("P"):
        a = p / 100
        r = br.loc[p, "reported"]
        h = br.loc[p, "dense"]
        slide = w[(w.P == p) & (w.kind == "sliding")].set_index("k").root
        ph = w[(w.P == p) & (w.kind == "aligned")].set_index("phase").root
        cr.append(
            dict(
                P_atm=a,
                reported_K=r.root,
                reported_lo=r.lo / 100,
                reported_hi=r.hi / 100,
                refined_bins_K=h.root,
                upcrossings=h["count"],
                prb_7_8125=slide[2],
                prb_15_625=slide[4],
                prb_62_5=slide[16],
            )
        )
        oset.append(
            dict(
                P_atm=a,
                sliding=slide[4],
                **{"origin_" + str(i): ph[(-i / 100) % 1] for i in (0, 25, 50, 75)},
            )
        )
        s = d.loc[p].series.iloc[0]
        pr.append(
            dict(
                series=s,
                P_atm=a,
                lower_T_K=r.lo / 100,
                upper_T_K=r.hi / 100,
                lower_ratio=r.rlo,
                upper_ratio=r.rhi,
                equal_height_estimate_K=r.root,
                **{x.method + "_local_peak_K": x.peak / 100 for x in g.itertuples()},
            )
        )
        v = np.load(SCR / f"p{p}.npy", mmap_mode="r")
        if p != 250:
            z = grid[(grid.P == p) & (grid.t <= 120)]
            for m in fixed[fixed.P == p].itertuples():
                k = {
                    "minEntropy": "min-entropy",
                    "Renyi2": "Renyi 2",
                    "Shannon": "Shannon",
                }[m.method]
                idx = maxima(z.t.values, z[m.method].values, 1)
                tt = (
                    z.t.values[idx[np.argmax(z[m.method].values[idx])]]
                    if len(idx)
                    else np.nan
                )
                fine.append(
                    dict(
                        P=p,
                        method=m.method,
                        local_count=len(idx),
                        peak=tt,
                        root=h.root,
                        inside=h.lo <= tt <= h.hi,
                        error_mK=10 * tt - 1000 * h.root,
                    )
                )
                ft = tt / 100 if k == "min-entropy" else np.nan
                fc.append(
                    dict(
                        P_atm=a,
                        method=k,
                        peak_K=m.selected / 100,
                        local_maxima=m.nlocal,
                        global_peak_K=m.global_t / 100,
                        fine_peak_K=ft,
                        fine_error_mK=1000 * abs(ft - h.root),
                        in_bracket=r.lo <= m.selected <= r.hi,
                        absolute_error_mK=1000 * abs(m.selected / 100 - r.root),
                    )
                )
        for x in g.itertuples():
            k = x.method
            t = x.peak
            vv = d.loc[p, k]
            mx = x.global_t
            ms.append(
                dict(
                    P_atm=a,
                    method=k,
                    series=s,
                    accepted=x.accepted,
                    planned=x.n,
                    global_max_K=mx / 100,
                    local_peak_K=t / 100,
                    local_maxima_in_band=x.local,
                    mean_TV_pct=x.TVmean,
                    max_TV_pct=x.TVmax,
                )
            )
            if p == 250:
                continue
            gap = np.nan
            if x.local:
                q, e = curve(p, int(t))
                gap = min(e[q >= 1.45])
            loc.append(
                dict(
                    P_atm=a,
                    method=k,
                    global_max_K=mx / 100,
                    subkelvin_peak_K=t / 100,
                    accepted_T=x.accepted,
                    accepted_in_band_of_17=vv.loc[30:110].accepted.sum(),
                    local_maxima_in_band=x.local,
                    mean_TV_pct=x.TVmean,
                    global_at_boundary_or_gap=not (
                        vv.accepted.get(mx - 5, 0) and vv.accepted.get(mx + 5, 0)
                    ),
                    status="pressure fit",
                    roton_gap_at_local_peak_K=gap,
                    gap_in_7_10K_window=7 <= gap < 10 if x.local else np.nan,
                )
            )
            u = selections[(selections.P == p) & (selections.method == k)]
            row = dict(
                P_atm=a,
                method=k,
                valid=x.accepted,
                timeout_stages=x.path_timeout,
                local_maxima=x.local,
                peak_K=t / 100,
                global_max_K=mx / 100,
                bracket_lo=r.lo / 100,
                bracket_hi=r.hi / 100,
                any_in_bracket=u.inside.any(),
                any_within_50mK=u.within.any(),
            )
            cm.append(row)
            if not x.local:
                continue
            pair = o.loc[p, k]
            z = b.loc[p, k]
            row.update(
                in_bracket=r.lo <= t <= r.hi,
                reported_error_mK=abs(t * 10 - 1000 * r.root),
                refined_error_mK=abs(t * 10 - 1000 * h.root),
                sliding_error_mK=abs(t * 10 - 1000 * slide[4]),
                score_at_peak=vv.loc[t].score,
                score_at_next=vv.loc[t + 5].score,
                next_K=(t + 5) / 100,
                TV_peak_pct=pair.tv_a * 100,
                TV_next_pct=pair.tv_b * 100,
                majorizes_target=pair.order == "peak",
                min_prefix=pair.min_prefix,
                max_prefix=pair.max_prefix,
            )
            tx, ty = [hist(integers(v[int(t) - 10 + j])) for j in (0, 5)]
            for factor in (1, 1.25, 1.5, 2.0):
                a0, b0 = [
                    F(float(radius)) * F(factor) + F(1, 10**8)
                    for radius in (pair.tv_a, pair.tv_b)
                ]
                pos, neg, *_ = hinge(flattened(tx, a0, True), sharp(ty, b0))
                lb = float((pos + 3 * neg) / 2)
                if factor == 1:
                    row.update(
                        positive_area=float(pos),
                        negative_area=float(-neg),
                        lower_bound=lb,
                        wide_lower_bound=float(pos / 5 + 6 * neg),
                        rational_recheck=lb,
                        guaranteed_increase=bool(z.protected),
                    )
                    assert (lb > 1e-10) == bool(z.protected)
                    dif.append(
                        dict(
                            P=p,
                            method=k,
                            peak=t,
                            fixed_N=z.lower,
                            extra_bins_review_padding=lb,
                            change=z.lower - lb,
                        )
                    )
                else:
                    row["factor_" + str(factor)] = lb
    for file, keys, obj in [
        ("method_summary", ["P_atm", "method"], ms),
        ("original_survey/peak_locations", ["P_atm", "method"], loc),
        ("peak_comparison", ["P_atm"], pr),
    ]:
        test(file, keys, obj, False)
    for file, keys, obj in [
        ("crossings", ["P_atm"], cr),
        ("fixed_controls", ["P_atm", "method"], fc),
        ("offsets", ["P_atm"], oset),
        ("comparisons", ["P_atm", "method"], cm),
    ]:
        test(file, keys, obj)
    ff = f.pivot(index="t", columns="method", values="forward_ratio")
    ff["T_K"] = ff.index / 100
    ff["target"] = grid[grid.P == 250].ratio.to_numpy()
    test("height_ratios", ["T_K"], ff)
    phases = data(M, "phases").set_index(["method", "phase"])
    for x in data(P, "forward_roots").itertuples():
        k = x.method
        g = d.loc[250, k]
        subs = g.iloc[::5]
        t = int(x.peak)
        row = dict(
            method=k,
            accepted=g.accepted.sum(),
            peak=t / 100,
            target_crossing=x.target,
            reconstructed_crossing=x.root,
            ratio_at_max=ff.loc[t, "target"],
            recon_ratio_at_max=ff.loc[t, k],
            score_subsampled_peak=subs.score.idxmax() / 100,
            fraction_retained=subs.score.max() / g.score.max(),
        )
        for name in ("rise", "fall"):
            y = phases.loc[k, name]
            for term in ("generator", "distribution", "generator_pct"):
                row[name + "_" + term] = y[
                    "generator_signed_pct" if term == "generator_pct" else term
                ]
        align.append(row)
    test("anchor", ["method"], align)
    save(M, "dimension_check", dif)
    save(
        M,
        "downsampling",
        [
            {
                k: r[k]
                for k in (
                    "method",
                    "peak",
                    "score_subsampled_peak",
                    "fraction_retained",
                )
            }
            for r in align
        ],
    )
    save(P, "dense_fixed", fine)
    g = save(P, "comparisons", fields)
    print(g.groupby("table").agg({"rows": "first", "field": "size", "max_abs": "max"}))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--review", type=Path, required=True)
    check(ap.parse_args().review)
