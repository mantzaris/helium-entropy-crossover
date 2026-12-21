"""Additional reconciliations after the blind comparison, including adverse pilots."""

from phase4_core import *
from scipy.special import entr


def run():
    meta = json.loads((H / "fine_reference/release_comparison.json").read_text())
    assert (
        meta["git_commit"]
        == json.loads((P / "configs/inputs.json").read_text())["upstream_revision"]
    )
    reference = scores().query("P==250").set_index(["method", "t"])
    check = (
        read(C / "peak_structure_shannon_check/peak_comparison.csv")
        .query("study=='original_dense'")
        .set_index("method")
    )
    orig = json.loads((C / "energy_histograms_055_075/provenance.json").read_text())
    g = data(P, "target_grid").query("P==250").set_index("t")
    hist_rel = max(
        abs(g.loc[round(t * 100), "N_m3"] / n - 1)
        for t, n in zip(orig["temperatures_K"], orig["total_excitations_per_m3"])
    )
    assert hist_rel < 1e-9
    base = ref()["counts"]
    out = []
    shared = np.logical_and.reduce(
        [path(k)["available"].astype(bool) for k in FAMILIES]
    )
    assert shared.sum() == 192
    for k, record in meta["methods"].items():
        f = U / record["github_file"]
        assert sha(f) == record["github_file_sha256"] == record["fresh_path_sha256"]
        assert f == archive(k) / "paths" / f"w00625_zero_{k}.npz"
        z = path(k)
        i = np.nanargmax(z["entropy"])
        assert i == np.nanargmax(np.where(shared, z["entropy"], np.nan))
        x = cut(base[i])
        r = z["forward"][i]
        r0 = r / r.sum()
        given = check.loc[k]
        item = dict(
            method=k,
            peak=i + 10,
            common=shared.sum(),
            gross_N_rel=hist_rel,
            release_hash=sha(f),
            inventory_hash_match=True,
            raw_target_Shannon=entr(base[i] / base[i].sum()).sum(),
            cut_target_Shannon=entr(x).sum(),
            stored_Shannon=entr(r).sum(),
            normalized_Shannon=entr(r0).sum(),
            raw_discrepancy=entr(base[i] / base[i].sum()).sum()
            - given.Shannon_target_at_entropy_max,
            target_discrepancy=entr(x).sum() - given.Shannon_target_at_entropy_max,
            stored_discrepancy=entr(r).sum()
            - given.Shannon_reconstruction_at_entropy_max,
        )
        assert abs(item["raw_discrepancy"]) < 1e-13
        assert (
            max(abs(item[j]) for j in ["target_discrepancy", "stored_discrepancy"])
            < 1e-8
        )
        out.append(item)
    print(
        save(P, "reference_audit", out)
        .drop(columns=["release_hash"])
        .to_string(index=False)
    )
    inp = []
    for folder, key in [
        ("population_balance_control", "case"),
        ("sector_entropy_comparison", "sector"),
        ("population_multiplier_pilot", "case"),
        ("population_only_pilot", "case"),
    ]:
        pilot = folder.endswith("pilot")
        d = read(
            C
            / folder
            / ("results" if pilot else "full_run")
            / "temperature_results.csv"
        )
        for (tag, k, mode), a in d.assign(
            algorithm=d["method"] if "method" in d else "rbf",
            direction=d["mode"] if pilot and "mode" in d else "saved",
        ).groupby([key, "algorithm", "direction"]):
            a = a.rename(
                columns=dict(selected_entropy="entropy", TV_percent="native_TV_percent")
            )
            a = a.set_index(np.rint(a.T_K * 100).astype(int))
            assert not a.index.has_duplicates
            common = dict(
                experiment=folder,
                control=tag,
                method=k,
                direction=mode,
                available=a.entropy.notna().sum(),
                max_native_pct=a.native_TV_percent.max(),
                median_native_pct=a.native_TV_percent.median(),
                leader=a.entropy.idxmax(),
            )
            if tag == "all" and not pilot:
                b = reference.loc[k]
                a = a.reindex(b.index)
                assert np.array_equal(a.entropy.notna(), b.accepted.astype(bool))
                for left, right in [
                    ("entropy", "score"),
                    ("native_TV_percent", "native_TV_pct"),
                    ("window_TV_percent", "window_TV_pct"),
                ]:
                    if left in a:
                        common[left + "_error"] = (a[left] - b[right]).abs().max()
                        assert common[left + "_error"] < 1e-10
            for col in [
                "window_TV_percent",
                "roton_region_TV_percent",
                "roton_peak_error_percent",
                "maxon_region_TV_percent",
                "maxon_peak_error_percent",
            ]:
                if col in a:
                    common["worst_" + col] = a[col].max()
            inp.append(common)
    save(P, "control_diagnostics", inp)
    j = json.loads((C / "entropy_corner_audit/local_test_summary.json").read_text())
    corner = dict(
        result=j["status"]["status"],
        verification_rows=len(j["verification"]),
        valid=sum(z["numerical_pass"] for z in j["verification"]),
        variation_pct=100
        * (j["new_generator_variation"] / j["old_generator_variation"] - 1),
        corner_pct=100
        * (j["new_score_corner_measure"] / j["old_score_corner_measure"] - 1),
        peak_shift_mK=(j["new_max_T_in_test_K"] - j["old_max_T_in_test_K"]) * 1000,
    )
    assert (
        abs(corner["corner_pct"] + j["score_corner_reduction_percent"]) < 1e-9
        and abs(corner["variation_pct"] + j["variation_reduction_percent"]) < 1e-9
    )
    save(M, "restart_audit", [corner])
    print(corner)
    cond = []
    for name in ["refits", "dense_refits"]:
        r = data(M, name)
        for (p, k, a, n), h in r.groupby(["P", "method", "anchors", "iteration_cap"]):
            st = h.set_index("step")
            y = (
                data(P, "target_brackets")
                .query('grid=="dense" and source=="raw"')
                .set_index("P")
                .loc[p]
            )
            end = st.loc["pass2"]
            row = dict(
                P=p,
                method=k,
                anchors=a,
                cap=n,
                grid_mK=50 if name == "refits" else 10,
                target=y.root,
                final_error_mK=10 * end.top - 1000 * y.root,
                first_forward_error_mK=1000 * (end.first_root - y.root),
                final_hits_dense_bracket=y.lo <= end.top <= y.hi,
                validated=end.validated,
                peak_span_mK=10 * (h.top.max() - h.top.min()),
            )
            for phase in st.index:
                row["peak_" + phase] = st.loc[phase, "top"]
            cond.append(row)
    save(M, "refit_contrasts", cond)


if __name__ == "__main__":
    run()
