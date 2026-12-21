"""Sector decomposition, fixed-population interventions, saved-path and pilot diagnostics."""

from phase4_core import *
from histogram import integrate, partition, gl
from scipy.special import entr

sys.path.insert(0, str(S / "mathematics/phase4/src"))
from fine import values, terms


def control(d, tag, method, field="entropy", sparse=False):
    t = np.arange(10, 211) if not sparse else np.array([50, 60, 65, 70, 75, 80, 90])
    z = d.set_index(np.rint(d.T_K * 100).astype(int))[field].reindex(t).to_numpy()
    good = np.isfinite(z)
    idx = maxima(t, z, 1) if not sparse else []
    loc = t[max(idx, key=lambda i: z[i])] if len(idx) else None
    return dict(
        control=tag,
        method=method,
        accepted=good.sum(),
        grid=len(z),
        start=t[good][0],
        end=t[good][-1],
        global_t=t[np.nanargmax(z)],
        local=loc,
        num_local=len(idx) if not sparse else None,
        missing=" ".join(map(str, t[~good])),
        max_regional_pct=float(d.roton_peak_error_percent.max())
        if "roton_peak_error_percent" in d
        else None,
    )


def run():
    t = np.arange(10, 211)
    base = np.load(SCR / "p250.npy")
    low = np.load(SCR / "sector.npy")
    sector = json.loads((C / "sector_entropy_comparison/input_audit.json").read_text())
    sep = sector["cutoff_population_sensitivity"]
    checks = []
    exp = []
    case = []
    anchors = []
    pilot = []
    corner = []
    response = []
    ctrl = read(C / "peak_structure_shannon_check/temperature_features.csv")
    pol = read(C / "population_balance_control/full_run/temperature_results.csv")
    tests = read(C / "sector_entropy_comparison/full_run/temperature_results.csv")
    for tag, d in pol.groupby("case"):
        case.append(control(d, "balance_" + tag, "rbf"))
    for (tag, m), d in tests.groupby(["sector", "method"]):
        case.append(control(d, "sector_" + tag, m))
    for label in ["population_only_pilot", "population_multiplier_pilot"]:
        a = read(C / label / "results/temperature_results.csv")
        for g, d in a.groupby(["case"] + (["mode"] if "mode" in a else [])):
            row = control(
                d,
                label + "_".join(g),
                "rbf",
                "entropy" if "entropy" in d else "selected_entropy",
                True,
            )
            pilot.append(row)
    full_anchors = json.loads(
        (C / "population_balance_control/input_audit.json").read_text()
    )["anchors"]
    for ix, t0 in enumerate(t):
        # Integrate the high sector separately, avoiding catastrophic cancellation.
        q, e = curve(250, t0)
        s = np.argmin(abs(q - 0.95))
        h, _ = integrate(partition(q[s:], e[s:]), t0 / 100)
        high = h / h.sum()
        m = low[ix].sum()
        l = low[ix] / m
        # Direct separate population ratio, accurate even at the lowest temperature.
        r, _ = integrate(partition(q, e), t0 / 100)
        frac = h.sum() / r.sum()
        v = 1 - frac
        delta = tv(base[ix], v * l + frac * high)
        peak = int(np.argmax(e[(q >= 0.8) & (q <= 1.5)])) + np.flatnonzero(q >= 0.8)[0]
        splitmass = []
        for j in [36, 40, peak]:
            g, _ = integrate(partition(q[: j + 1], e[: j + 1]), t0 / 100)
            splitmass.append(g.sum() / r.sum())
        checks.append(
            dict(
                t=t0,
                high_fraction=frac,
                maxon=q[peak],
                share_at_maxon=1 - splitmass[-1],
                closure=delta,
                low_difference=m - sep[ix]["phonon_fraction"],
                cut90=splitmass[0] - sep[ix]["cutoff_090_fraction"],
                cut100=splitmass[1] - sep[ix]["cutoff_100_fraction"],
            )
        )
        for name, a in [("half", 0.5), ("actual", 1.0), ("double", 2.0)]:
            z = (v * l + frac * a * high) / (v + frac * a)
            target = ctrl[(ctrl.case == name) & np.isclose(ctrl.T_K, t0 / 100)].iloc[0]
            exp.append(
                dict(
                    t=t0,
                    case=name,
                    ratio=height(z)[2],
                    shannon=entr(z).sum(),
                    shannon_delta=entr(z).sum() - target.target_Shannon_nats,
                    ratio_delta=height(z)[2] - target.target_peak_height_ratio,
                    cut_delta=entr(cut(z)).sum() - target.target_Shannon_nats,
                )
            )
        for anchor in full_anchors:
            w = anchor["phonon_fraction"]
            z = w * l + (1 - w) * high
            g = pol[(pol.case == anchor["case"]) & np.isclose(pol.T_K, t0 / 100)]
            anchors.append(
                dict(
                    t=t0,
                    case=anchor["case"],
                    ratio=height(z)[2],
                    shannon=entr(z).sum(),
                    relative=(
                        g.entropy.item() / pol[pol.case == anchor["case"]].entropy.max()
                    )
                    if len(g)
                    else None,
                    weight_error=(
                        m - w if t0 == round(anchor["reference_T_K"] * 100) else None
                    ),
                )
            )
    log = json.loads((C / "entropy_corner_audit/audit.json").read_text())
    responses = read(C / "entropy_response_070K/entropy_responses.csv")
    for k in FAMILIES:
        z = path(k)
        b = z["beta"]
        ok = z["available"]
        score = z["entropy"]
        p = values(k)[0]
        u = np.stack(
            [
                p(r).sum(0) if good else np.full(7, np.nan)
                for r, good in zip(z["forward"], ok)
            ]
        )
        Y = b @ u.T
        ids = (t >= 50) & (t <= 90)
        g = t[ids]
        v = score[ids]
        ixpeak = np.argmax(v)
        a = next(i for i in log["summary"] if i["method"] == k)
        previous = tests[(tests.sector == "all") & (tests.method == k)]
        assert np.array_equal(t[ok], np.rint(previous.T_K * 100)) and np.allclose(
            score[ok], previous.entropy, atol=1e-12, rtol=0
        )
        for tag, r in [
            ("learned", score),
            ("fixed_peak_generator", Y[np.where(ids)[0][ixpeak], :]),
            ("target_Shannon", entr(base).sum(axis=1)),
            ("Shannon", entr(z["forward"]).sum(axis=1)),
        ]:
            jumps = abs(np.diff(r[39:82], n=2))
            rough = sum(jumps) / np.ptp(r[ids])
            corner.append(
                dict(
                    method=k,
                    curve=tag,
                    roughness=rough,
                    interior_only=sum(jumps[1:-1]) / np.ptp(r[ids]),
                    largest_jump_t=g[jumps.argmax()],
                    reported=a["relative_discrete_curvature"].get(tag),
                    unsuccessful_blocks=a["optimizer_status_counts"].get("False", 0),
                )
            )
        for z0 in responses[responses.method == k].itertuples():
            i = round(z0.T_K * 100) - 10
            h = round(z0.h_K * 100)
            valid = bool(ok[i] and ok[i - h] and ok[i + h])
            q0 = z0.T_K / (2 * z0.h_K)
            mx = np.nanmax(score[ok])
            r = terms(
                [
                    Y[l, j]
                    for l, j in [
                        (i - h, i - h),
                        (i - h, i + h),
                        (i + h, i - h),
                        (i + h, i + h),
                    ]
                ]
            )
            response.append(
                dict(
                    method=k,
                    t=i + 10,
                    h=h,
                    valid=valid,
                    mask_diff=int(bool(z0.valid) != valid),
                    raw_abs=abs(r["total"] * q0 - z0.raw_T_dS_dT),
                    norm_abs=abs(r["total"] * q0 / mx - z0.normalized_T_dS_dT),
                    gen_abs=abs(
                        r["generator"] * q0 / mx - z0.normalized_coefficient_change
                    ),
                    prob_abs=abs(
                        r["distribution"] * q0 / mx - z0.normalized_probability_change
                    ),
                    sum_gap=abs(
                        z0.normalized_coefficient_change
                        + z0.normalized_probability_change
                        - z0.normalized_T_dS_dT
                    ),
                )
            )
    a = save(P, "sector_check", checks)
    print(a[["closure", "low_difference", "cut90", "cut100"]].abs().max())
    b = save(P, "multiplier", exp)
    print(b[["shannon_delta", "ratio_delta", "cut_delta"]].abs().max())
    d = save(P, "anchor_controls", anchors)
    print("anchor", d.weight_error.abs().max())
    save(P, "control_coverage", case)
    save(P, "pilots", pilot)
    c = save(M, "corners", corner)
    print(c[["method", "curve", "roughness", "reported"]].to_string(index=False))
    r = save(M, "response_check", response)
    print(r.drop(columns=["method"]).max())


if __name__ == "__main__":
    run()
