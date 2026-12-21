"""Test the fine-grid archive against both the release paths and prior score maps."""

from phase4_core import *
from scipy.sparse import csr_matrix
from scipy.interpolate import BSpline


def basis(k, u):
    if k == "bspline":
        return BSpline.design_matrix(
            u, np.r_[np.zeros(4), np.arange(1, 7) / 7, np.ones(4)], 3
        ).toarray()
    if k == "chebyshev":
        return np.polynomial.chebyshev.chebvander(2 * u - 1, 8)
    return np.column_stack(
        (
            np.ones_like(u),
            u,
            np.exp(-0.5 * ((u[:, None] - np.linspace(0, 1, 6)) / 0.3) ** 2),
        )
    )


def values(k):
    # The saved projection fixes basis normalisation. Reconstruct chord removal at u=1
    # using the archive's tail and an independent polynomial basis implementation.
    from helium_entropy.library import Library

    lib = Library.legacy(k)
    f = np.load(archive(k) / "source" / "frozen_libraries" / k / "library.npz")
    z = f["nodes"][-2]
    A = f["projection"]
    L = np.log1p(z * 1e5)
    # extrapolated endpoint determines the linear gauge, cross-checked at stored nodes
    zero = basis(k, np.array([0.0])) @ A
    chord = lib.raw([1.0], 0) - zero

    def phi(v):
        x = np.array(v).ravel()
        b = basis(k, np.log1p(np.minimum(z, x) * 1e5) / L) @ A
        ext = x > z
        if ext.any():
            b[ext] = lib.raw(x[ext], 0)
        return b - zero - x[:, None] * chord

    err = np.max(abs(phi(f["nodes"]) - f["phi"]))
    assert err < 1e-8
    return phi, z, err


def terms(Y):
    a, b, c, d = Y
    return dict(
        distribution_first=b - a,
        distribution_last=d - c,
        generator_first=c - a,
        generator_last=d - b,
        distribution=(b - a + d - c) / 2,
        generator=(c - a + d - b) / 2,
        total=d - a,
    )


def run(bench=False):
    raw = scores().query("P==250")
    ref0 = ref()
    t = np.arange(10, 211)
    src = np.load(SCR / "p250.npy")[:, :1776]
    assert min(src.sum(1)) > 1 - 1e-12
    target = np.stack(list(map(cut, src)))
    u = ref0["counts"]
    truth = np.stack(list(map(cut, u)))
    win = csr_matrix(
        (ref0["window_data"], ref0["window_indices"], ref0["window_indptr"]),
        shape=tuple(ref0["window_shape"]),
    )
    assert np.max(abs(win.sum(axis=0).A - 1)) < 1e-13
    ix = read(ROOT / "results/identifiability.csv")
    attr = read(C / "entropy_change_attribution/intervals.csv")
    term = read(C / "entropy_change_attribution/term_changes.csv")
    phases = read(C / "entropy_change_attribution/phase_summary.csv")
    track = []
    cross = []
    dec = []
    summary = []
    previous = []
    audit = []
    fixed = []
    bnd = []
    x0 = (
        data(P, "target_brackets")
        .query("P==250 and grid=='reported' and source=='raw'")
        .iloc[0]
    )
    refpeak = data(P, "paths").query("P==250").set_index("method")
    for k in ["rbf"] if bench else FAMILIES:
        tic = time.monotonic()
        a = raw[raw.method == k]
        p = path(k)
        beta = p["beta"]
        ok = p["available"].astype(bool)
        b = a.filter(regex="^beta_").values
        r = p["forward"]
        assert np.array_equal(a.accepted, ok) and r.shape == target.shape
        phi, top, pherr = values(k)
        F = np.stack([phi(x).sum(0) for x in truth])
        Y = np.stack(
            [phi(x).sum(0) if good else np.full(7, np.nan) for good, x in zip(ok, r)]
        )
        matrix = beta @ Y.T
        yt = beta @ F.T
        ratios = np.full(len(ok), np.nan)
        for j, T in enumerate(t):
            common = dict(method=k, t=T, accepted=int(ok[j]))
            h = height(target[j])
            if not ok[j]:
                track.append(dict(**common, target_ratio=h[-1]))
                continue
            obs = r[j]
            delta = obs - truth[j]
            native = abs(delta).sum() / 2
            q = [native, abs(win @ delta).sum() / 2]
            for lo, hi in [(448, 640), (768, 960)]:
                v = truth[j, lo:hi]
                s = v.sum()
                q.extend(
                    [
                        abs(delta[lo:hi]).sum() / (2 * s),
                        abs(obs[lo:hi].max() / v.max() - 1),
                    ]
                    if s >= 1e-6
                    else [0.0, 0.0]
                )
            q = np.array(q) * 100
            low, high, rat = height(obs)
            ratios[j] = rat
            track.append(
                dict(
                    **common,
                    target_ratio=h[2],
                    forward_ratio=rat,
                    low_error=low - h[0],
                    high_error=high - h[1],
                    low_pct=100 * (low / h[0] - 1),
                    high_pct=(100 * (high / h[1] - 1) if h[1] else None),
                    bound_ratio=2 * native / W,
                    height_margin=h[1] - h[0],
                    TV_classifies=int(abs(h[1] - h[0]) > 2 * native / W),
                    TV_pct=q[0],
                    window_pct=q[1],
                    roton_TV=q[2],
                    roton_peak=q[3],
                    maxon_TV=q[4],
                    maxon_peak=q[5],
                    tv_vs_regenerated=tv(obs, target[j]),
                    quality_error=max(abs(q - p["quality"][j])),
                    cap_excess=max(q - p["caps"][j]),
                    normalization=abs(obs.sum() - 1),
                    min_cell=min(obs),
                    score_error=matrix[j, j] - p["entropy"][j],
                )
            )
        matches = brackets(t, ratios, 1)
        for j, item in enumerate(matches or [{}]):
            cross.append(
                dict(
                    method=k,
                    count=len(matches),
                    index=j,
                    **item,
                    target=x0.root,
                    offset_mK=((item["root"] - x0.root) * 1000 if item else None),
                    peak=refpeak.loc[k, "peak"],
                    peak_offset_mK=(
                        (refpeak.loc[k, "peak"] / 100 - item["root"]) * 1000
                        if item
                        else None
                    ),
                )
            )
        bb = read(C / "entropy_change_attribution/intervals.csv")
        sub = bb[bb.case == k].copy()
        termk = term[term.case == k].copy()
        for j in range(200):
            if not (ok[j] and ok[j + 1]):
                continue
            cells = [(j, j), (j, j + 1), (j + 1, j), (j + 1, j + 1)]
            dd = terms([matrix[l, h] for l, h in cells])
            tt = terms([yt[l, h] for l, h in cells])
            earlier = sub[np.isclose(sub.T_from_K, t[j] / 100)]
            assert len(earlier) == 1
            earlier = earlier.iloc[0]
            parts = terms([beta[l] * Y[h] for l, h in cells])
            rr = termk[np.isclose(termk.T_from_K, t[j] / 100)]
            err = max(abs(dd[x] - earlier[x]) for x in dd)
            terr = max(
                abs(parts[x] - rr[x].values).max()
                for x in ["distribution", "generator"]
            )
            dec.append(
                dict(
                    method=k,
                    t=t[j],
                    end=t[j + 1],
                    **dd,
                    target_dist=tt["distribution"],
                    target_gen=tt["generator"],
                    prior_error=err,
                    component_error=terr,
                )
            )
        table = pd.DataFrame(dec)
        table = table[table.method == k]
        for a1 in phases[phases.case == k].itertuples():
            interval = table[
                (table.t >= round(100 * a1.T_from_K))
                & (table.end <= round(100 * a1.T_to_K))
            ]
            fields = list(terms([0, 1, 2, 3]))
            lc = interval[fields].sum().to_dict()
            summary.append(
                dict(
                    method=k,
                    phase=a1.phase,
                    start=a1.T_from_K,
                    end=a1.T_to_K,
                    intervals=len(interval),
                    **lc,
                    generator_signed_pct=100 * lc["generator"] / lc["total"],
                    prior_error=max(abs(lc[n] - getattr(a1, n)) for n in fields),
                )
            )
        I = np.arange(35, 96)
        assert ok[I].all()
        cap = max(top, r[I].max(), truth[I].max(), np.nanmax(r))
        ixk = ix[ix.method == k]
        for factor in [0.1, 0.3]:
            A = cap + (1 - cap) * factor
            ga = beta[I] @ phi([A]).ravel()
            den = beta[I] @ phi([A / 2]).ravel() - ga / 2
            for which, mt in [("p", yt), ("r", matrix)]:
                rawmat = mt[np.ix_(I, I)]
                for gauge, Y0 in [
                    ("raw", rawmat),
                    ("J", (rawmat - ga[:, None] / A) / den[:, None]),
                ]:
                    prev = ixk[
                        (ixk.which == which)
                        & (ixk.score == gauge)
                        & (ixk.cap_factor == factor)
                    ].sort_values("t")
                    assert np.array_equal(prev.t, t[I])
                    par = []
                    for j, T in enumerate(t[I]):
                        r0 = prev.iloc[j]
                        f0 = [
                            abs(Y0[j, j] - r0.value),
                            abs(A - r0.cap),
                            abs(den[j] - r0.den),
                        ]
                        f0.extend(
                            abs(Y0[h, j] - r0["fixed" + str(h + 45)])
                            for h in [5, 25, 55]
                        )
                        if j:
                            u0 = terms(
                                [Y0[j - 1, j - 1], Y0[j - 1, j], Y0[j, j - 1], Y0[j, j]]
                            )
                            f0.extend(
                                [
                                    abs(u0["distribution"] - r0.dist),
                                    abs(u0["generator"] - r0.gen),
                                ]
                            )
                            par.append(dict(t=T, **u0))
                        previous.append(
                            dict(
                                method=k,
                                which=which,
                                gauge=gauge,
                                cap_factor=factor,
                                t=T,
                                max_abs=max(f0),
                                rel_scale=max(f0) / max(1, abs(r0.value)),
                            )
                        )
                    for lo, hi in [
                        (50, int(refpeak.loc[k, "peak"])),
                        (int(refpeak.loc[k, "peak"]), 90),
                    ]:
                        sub0 = pd.DataFrame(par).query("t>@lo and t<=@hi")
                        fixed.append(
                            dict(
                                method=k,
                                which=which,
                                gauge=gauge,
                                cap_factor=factor,
                                start=lo,
                                end=hi,
                                local_max_t=int(t[I][np.argmax(Y0.diagonal())]),
                                **sub0.drop(columns="t").sum().to_dict(),
                            )
                        )
        aa = pd.DataFrame(track).query("method==@k and accepted==1")
        qual = p["quality"][ok]
        audit.append(
            dict(
                method=k,
                accepted=ok.sum(),
                mask_diff=0,
                relative_simplex=max(aa.normalization),
                min_cell=min(aa.min_cell),
                native_vs_saved=max(aa.quality_error),
                direct_vs_new=max(abs(aa.TV_pct / 100 - aa.tv_vs_regenerated)),
                native_vs_file_pct=max(abs(qual[:, 0] - a.native_TV_pct.values[ok])),
                rolling_vs_file_pct=max(abs(qual[:, 1] - a.window_TV_pct.values[ok])),
                score_saved=max(abs(p["entropy"][ok] - a.score.values[ok])),
                score_recomputed=max(abs(aa.score_error)),
                beta_error=np.max(abs(beta[ok] - b[ok])),
                basis_at_nodes=pherr,
                phase_terms=max(table.component_error),
                archive_contrast=max(table.prior_error),
            )
        )
        print(k, round(time.monotonic() - tic, 3), audit[-1], flush=True)
    if bench:
        return
    save(P, "fine_forward", track)
    print(save(P, "forward_roots", cross).to_string(index=False))
    save(M, "fine_audit", audit)
    save(M, "decomposition", dec)
    save(M, "phases", summary)
    save(M, "gauge_phases", fixed)
    v = save(M, "earlier_scores", previous)
    print("normalization errors", v.groupby("gauge").max_abs.max())


if __name__ == "__main__":
    run("--bench" in sys.argv)
