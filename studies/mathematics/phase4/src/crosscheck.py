"""Cross-check each coarse pair against the isolated implementation and audit fine reconstructions."""

from tv_order import *


def run():
    z = pd.concat(
        [read(SCR / "independent" / k) for k in ("selected.csv", "secondary.csv")],
        ignore_index=True,
    )
    z = z[z.peak_status == "present"].copy()
    z["P"] = np.rint(z.pressure_atm * 100).astype(int)
    z["peak"] = np.rint(z.peak_K * 100).astype(int)
    z["mask"] = z.center
    z["independent_order"] = z.order.replace(
        {"peak_majorizes": "peak", "later_majorizes": "later"}
    )
    keys = ["P", "method", "peak", "mask"]
    a = (
        data(M, "majorization")
        .query("P!=250")
        .merge(z.drop(columns="order"), on=keys, how="outer", validate="1:1")
    )
    b = data(M, "bounds").query("P!=250 and mult==1")
    assert (
        (a.order == a.independent_order).all()
        and (a.negative == a.n_negative).all()
        and (a.positive == a.n_positive).all()
    )
    x = (
        data(P, "target_brackets")
        .query("grid=='reported' and source=='raw'")
        .set_index("P")
    )
    out = a[keys + ["selected"]].copy()
    out["delta_root_K"] = a.P.map(x.root) - a.cross_K
    out["prefix_max_delta"] = np.maximum(
        abs(a.min_prefix - a.min_prefix_gap), abs(a.max_prefix - a.max_prefix_gap)
    )
    out["prefix_class_match"] = (a.order == a.independent_order).astype(int)
    out["pair_selected_match"] = (a.selected == (a["rank"] == 1).astype(int)).astype(
        int
    )
    for label, src in [("default", "narrow"), ("wide", "wide")]:
        v = a.merge(b.query("box==@label"), on=keys, validate="1:1")
        out[label + "_lower_delta"] = v.lower - v[src + "_lb"]
        out[label + "_extra_bins_lower"] = v[src + "_extra_bins_lb"]
        out[label + "_positive_match"] = (
            (v[src + "_lb"] > 1e-12).astype(int) == v.protected
        ).astype(int)
        out[label + "_negative_match"] = (
            (v[src + "_status"] == "negative_witness").astype(int) == v.negative_example
        ).astype(int)
    print(
        "independent",
        out.filter(regex="delta").abs().max(),
        out.filter(regex="match").min(),
    )
    save(M, "second_method", out)
    # Actual forward arrays, normalized. No TV-ball inference in this comparison.
    arrays = []
    for r in data(P, "peaks").query("P==250").itertuples():
        z = path(r.method)
        p, q = [z["forward"][j - 10] for j in (r.peak, r.next_t)]
        pre = prefix(p, q)
        x, dx = rounded(p)
        y, dy = rounded(q)
        A = areas(x, y, Q)
        for label, m, L in MBOX:
            low, exact = limits(A, m, L)
            hi, ex2 = limits((A[1], A[0], A[3], A[2]), m, L)
            # Derivative oscillation one implies |Delta S| <= TV for a single state.
            arrays.append(
                dict(
                    method=r.method,
                    peak=r.peak,
                    next_t=r.next_t,
                    selected=r.selected,
                    box=label,
                    order=pre["order"],
                    min_prefix=pre["min_prefix"],
                    max_prefix=pre["max_prefix"],
                    lower=float(low - dx - dy),
                    upper=float(-hi + dx + dy),
                    quadratic=float(A[0] - A[1]),
                    attain_both=int(exact and ex2),
                )
            )
    f = save(M, "actual_forward_order", arrays)
    print(f.query("selected==1").to_string(index=False))


if __name__ == "__main__":
    run()
