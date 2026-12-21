"""Four PRB comparisons with labelled data and no dependency on private inputs."""

from graphic import *

root = Path(__file__).resolve().parents[1]
out = Path(os.getenv("ART6", root))


def read(k):
    return pd.read_csv(root / "results" / (k + ".csv"), float_precision="round_trip")


def obj(k):
    return json.loads((root / "results" / (k + ".json")).read_text())


def take(k):
    return read(k).query('pair=="mixture"')


def put(f, i, t, c, g, s):
    savefig(f, out, "PHYS-P6-F%02d" % i, t, c, g, s, "src/figures6.py")


def overview():
    f, (a, b, c, d) = fig(5.88)
    z = read("flanks")
    heat = take("heat_profile")
    ga = read("gaussian_context")
    chk = (
        take("window_shifts")
        .query('kernel=="Gaussian" or kernel=="sharp"')
        .sort_values("rms_mK")
    )
    root = read("zero_bracket").iloc[0]
    for y, k, t, l in [("plus", blue, "+", "-"), ("minus", red, "−", (0, (3, 2)))]:
        a.plot(
            z.q,
            z[y + "_K"] * 1000,
            lw=2.5 if y == "plus" else 1.55,
            color=k,
            ls=l,
            label="Spectrum " + t,
        )
        b.plot(z.q, z[y + "_mK"] * 1000, color=k, ls=l, label=t)
    head(a, "A", "Same minimum, two flanks")
    a.set(
        xlim=(1.847, 1.989),
        ylim=(-6, 232),
        xlabel=r"Momentum $q$ ($\mathrm{\AA}^{-1}$)",
        ylabel="Energy above gap (mK)",
    )
    a.legend(loc="upper center", handlelength=2.4)
    a.text(
        0.50,
        0.54,
        "Curves overlap",
        transform=a.transAxes,
        ha="center",
        color=muted,
        fontsize=8.6,
    )
    head(b, "B", "Resolve the small difference")
    b.set(
        xlabel=r"Momentum $q$ ($\mathrm{\AA}^{-1}$)",
        ylabel=r"Change from baseline ($\mathrm{\mu K}$)",
        xlim=a.get_xlim(),
    )
    zero(b)
    b.legend(ncol=2, loc="lower left", handlelength=1.8)
    head(c, "C", "Nearly equal heat capacities")
    c.plot(heat["T"], heat.ppm, color=cyan)
    c.set(
        xlabel="Temperature (K)",
        ylabel=r"$10^6 (C_+ / C_- - 1)$  (ppm)",
        xlim=(0.35, 0.85),
        ylim=(-0.56, 0.56),
    )
    zero(c)
    c.text(
        0.04,
        0.06,
        "Continuous bound  < 0.414 ppm",
        fontsize=8.4,
        transform=c.transAxes,
        color=cyan,
    )
    head(d, "D", "Order reverses under blur")
    x = ga.sigma.to_numpy()
    v = ga.d_mK.to_numpy()
    d.plot(x, v, color=navy, lw=1.65, label="Gaussian profile")
    d.errorbar(
        chk.rms_mK,
        chk.delta_mK,
        yerr=chk.error_mK,
        fmt="o",
        ms=4.7,
        color=cyan,
        mec="white",
        mew=0.6,
        label="Recomputed",
    )
    zero(d)
    d.scatter(root.secant, 0, marker="D", c=red, s=24, zorder=6)
    d.annotate(
        "19.954 mK",
        xy=(root.secant, 0),
        xytext=(27, 0.087),
        fontsize=9,
        color=red,
        arrowprops=dict(arrowstyle="-", color=red, lw=0.8),
    )
    d.set(
        xlabel="Gaussian RMS (mK)",
        ylabel=r"$T_+ - T_-$  (mK)",
        xlim=(-1, 51),
        ylim=(-0.121, 0.27),
    )
    d.legend(loc="upper right", fontsize=7.8)
    put(
        f,
        1,
        "One pair across resolutions",
        "Fixed post-screen mixture on 1,727 shared knots. A shows both chord spectra relative to the common gap. B resolves each perturbation. C samples 501 temperatures. D uses a 15.625 mK window and fixed labels. Independent two-root numerical error bars are smaller than the symbols. The diamond brackets a Gaussian reversal. No detector or calibration uncertainty is implied.",
        [
            ("AB", z),
            ("C", heat),
            ("D profile", ga),
            ("D checks", chk),
            ("D zero", pd.DataFrame([root])),
        ],
        "flanks heat_profile gaussian_context window_shifts zero_bracket",
    )


def sources():
    f, (a, b) = fig(3.76, rows=1, width_ratios=[1, 1.07])
    z = read("source_tests").query('path==1 and case=="fixed"').reset_index(drop=True)
    w = read("replay_upper").iloc[:7]
    z = z.assign(upper=w.audit_rebounded)
    head(a, "A", "Necessary and sufficient scales", "x")
    pos = np.arange(7)
    a.axvspan(0, 1, color=pale)
    a.axvline(1, c=cyan, lw=1)
    a.hlines(pos, z.required, z.upper, color=muted, lw=1.25)
    a.scatter(
        z.required, pos, s=26, marker="|", c=navy, linewidths=1.7, label="Triple bound"
    )
    a.scatter(
        z.upper,
        pos,
        s=28,
        marker="o",
        c=red,
        edgecolors="white",
        lw=0.45,
        label="Witness",
    )
    a.set(
        yticks=pos,
        yticklabels=[
            "G   28",
            "W   10",
            "P   28",
            "GW   38",
            "GP   56",
            "WP   38",
            "GWP   66",
        ],
        xlim=(-0.06, 1.97),
        ylim=(7.8, -0.9),
        xlabel="Common width multiplier",
    )
    for i, v in enumerate(z.failed):
        a.text(
            1.92,
            i,
            str(v),
            va="center",
            ha="right",
            fontsize=8.7,
            fontweight="bold",
            color=red if v else muted,
        )
    a.text(1.92, -0.67, "Failed", ha="right", va="center", fontsize=7.7, color=muted)
    a.legend(loc="lower left", ncol=2, handletextpad=0.2, columnspacing=0.8, fontsize=8)
    head(b, "B", "A few readings enter many failures")
    v = read("row_participation")
    for k, color, m, name in [
        ("G", blue, "o", "Greywall"),
        ("W", red, "s", "Wiebes"),
        ("P", cyan, "^", "Phillips"),
    ]:
        r = v[v.series == k]
        b.vlines(r["T"], 0, r.uses, lw=0.9, color=color, alpha=0.62)
        b.scatter(
            r["T"],
            r.uses,
            marker=m,
            s=26,
            color=color,
            edgecolors="white",
            lw=0.4,
            label=name,
        )
    b.set(
        xlabel=r"Printed $T_{90}$ (K)",
        ylabel="Uses in 143 failed triples",
        ylim=(-2, 43),
        xlim=(0.33, 0.856),
    )
    b.legend(loc="upper right", fontsize=8)
    for i, off in [(33, (6, 3)), (25, (-17, 4)), (32, (-12, -12))]:
        r = v.iloc[i]
        b.annotate(
            str(i),
            (r["T"], r.uses),
            xytext=off,
            textcoords="offset points",
            fontsize=7.8,
        )
    put(
        f,
        2,
        "Conflict arises across series",
        "Nominal estimated path. G, W and P denote the three series. Row counts appear on the left. A gives three-point lower bounds and verified positive examples. The shaded region ends at nominal widths. B labels zero-based IDs. Overlapping failures share observations.",
        [("A", z), ("B", v)],
        "source_tests replay_upper row_participation",
    )


def bounds():
    f, (a, b, c, d) = fig(5.99)
    head(a, "A", "Change only the error model", "x")
    z = read("certified_bounds").copy()
    z["upper"] = read("replay_upper").iloc[[6, 8, 9]].audit_rebounded.to_numpy()
    cert = obj("contact")
    c1 = cert["proof"]["lower"]
    c2 = cert["atoms"]["upper"]
    z.loc[len(z)] = [
        "offset",
        float(
            read("source_tests").query("path==1 and case=='offset'").required.iloc[0]
        ),
        read("replay_upper").audit_rebounded.iloc[7],
        0.0,
    ]
    z["gap"] = z.upper - z.lower
    pos = np.arange(4)
    a.axvspan(0.84, 1, color=pale)
    zero(a, True, 1)
    a.hlines(pos, z.lower, z.upper, color=blue, lw=3)
    a.scatter(z.lower, pos, marker="|", color=navy, s=65)
    a.scatter(z.upper, pos, c=blue, s=22)
    a.scatter(c1, 0, marker="D", color=red, s=32, zorder=3)
    for i, (lo, up) in enumerate(zip(z.lower, z.upper)):
        a.text(
            (lo + up) / 2,
            i + 0.32,
            f"{np.floor(lo * 1e3) / 1e3:.3f} – {np.ceil(up * 1e3) / 1e3:.3f}",
            ha="center",
            color=muted,
            fontsize=7.8,
        )
    a.set(
        yticks=pos,
        yticklabels=["Adopted", "Uniform 2%", "Reserved", "Offsets"],
        xlim=(0.78, 1.89),
        ylim=(3.66, -0.5),
        xlabel="Multiplier of residual widths",
    )
    head(b, "B", "A continuous dual inequality")
    g = read("dual_nodes")
    ext = read("dual_stationary")
    ext = ext[(ext.E > 0) & (ext.E < 15)]
    b.plot(g.E, g.upper * 1000, color=blue)
    b.scatter(ext.E, ext.H * 1000, c=red, s=20, zorder=3)
    b.set(
        xlim=(0, 14),
        ylim=(-6, 0.5),
        xlabel="Energy (K)",
        ylabel=r"Original $10^3 H(E)$",
    )
    zero(b)
    b.text(
        0.98,
        0.075,
        "Proved through 50 K + tail",
        ha="right",
        transform=b.transAxes,
        color=muted,
        fontsize=8.2,
    )
    head(c, "C", "Four atoms fit all 66 rows")
    rows = read("contact_rows")
    meta = read("source_crosswalk")
    rows = rows.assign(t=meta["T"], value=(rows.low + rows.high) / 2)
    c.axhspan(-1, 1, color=pale)
    c.axhline(c2, color=red, lw=1, ls="--")
    c.axhline(-c2, color=red, lw=1, ls="--")
    for i, k, m, l in [(2, blue, "o", "G"), (3, red, "s", "W"), (4, cyan, "^", "P")]:
        v = rows[rows.source == i]
        c.scatter(
            v.t, v.value, s=24, marker=m, c=k, lw=0.45, edgecolors="white", label=l
        )
    c.set(
        ylim=(-1.65, 1.65), xlabel="Temperature (K)", ylabel="Residual / adopted width"
    )
    head(d, "D", "A hypothetical calibration shift")
    o = read("replay_rows").query("model=='replay_GWP_offset'").reset_index(drop=True)
    d.axhspan(-1, 1, color=pale)
    d.axhline(1, color=cyan, lw=0.8)
    d.axhline(-1, color=cyan, lw=0.8)
    for i, k, m, l in [(2, blue, "o", "G"), (3, red, "s", "W"), (4, cyan, "^", "P")]:
        v = o[o.source == i]
        d.scatter(
            v.Tmodel,
            (v.low + v.high) / 2,
            s=25,
            marker=m,
            c=k,
            lw=0.45,
            edgecolors="white",
            label=l,
        )
    d.set(
        ylim=(-1.3, 1.4),
        xlabel="Model temperature (K)",
        ylabel="Residual / adopted width",
    )
    d.legend(
        ncol=3,
        loc="upper center",
        borderpad=0,
        handletextpad=0.25,
        columnspacing=0.6,
        fontsize=7.6,
    )
    put(
        f,
        3,
        "Continuous bounds and calibration sensitivity",
        "A shows lower and upper certificates rounded for display. Diamond marks the tightened fixed-input solution. The offset floor uses three observations. B shows the original signed functional and a search for extrema. C and D use signed residuals on all 66 rows. The shaded strip marks unit widths. D shifts model temperatures by −1, +1 and 0 mK, holding the nominal conversion fixed.",
        [
            ("A", z),
            ("A contact", pd.DataFrame([dict(lower=c1, upper=c2)])),
            ("B", g),
            ("B extrema", ext),
            ("C", rows),
            ("D", o),
        ],
        "certified_bounds replay_upper contact source_tests dual_nodes dual_stationary contact_rows source_crosswalk replay_rows",
    )


def kernels():
    f, (a, b) = fig(3.69, rows=1, width_ratios=[1.15, 1])
    r = read("window_shifts").query("rms_mK==0 or rms_mK==50").copy()
    replay = read("replay_windows")
    r.loc[r.kernel == "Laplace", "error_mK"] = replay.conservative_mK.max()
    head(a, "A", "One pair, different responses", "x")
    zero(a, True)
    for pair, c, m, lab, h in [
        ("mixture", blue, "o", "Mixture", -0.1),
        ("shell_one", red, "D", "Sharp parent", 0.1),
    ]:
        v = r[r.pair == pair]
        y = np.arange(len(v)) + h
        a.hlines(y, 0, v.delta_mK, lw=1.2, color=c)
        a.errorbar(
            v.delta_mK,
            y,
            xerr=v.error_mK,
            color=c,
            fmt=m,
            lw=1.2,
            label=lab,
            ms=5.5,
            mec="white",
            mew=0.45,
        )
    a.set(
        xlim=(-0.14, 0.55),
        ylim=(6.25, -0.57),
        yticks=range(6),
        yticklabels=["Sharp", "Gaussian", "Logistic", "Skew", "Mirror", "Laplace"],
        xlabel=r"$T_+ - T_-$  (mK)",
    )
    a.legend(loc="lower right")
    a.text(
        0.96,
        0.49,
        "50 mK RMS\nwhen blurred",
        transform=a.transAxes,
        ha="right",
        fontsize=8.8,
        color=muted,
    )
    head(b, "B", "Absolute cost of both spectra", "x")
    v = read("limits").query("pair!='shell_turn'").iloc[::-1]
    h = np.arange(3)
    b.axvspan(0, 1, color=pale)
    for i, (pair, c, m, lab) in enumerate(
        [("mixture", blue, "o", "Mixture"), ("shell_one", red, "D", "Sharp parent")]
    ):
        z = v[v.pair == pair].iloc[0]
        y = h + (i - 0.5) * 0.22
        x = [z.E, z.C, z.upper_ppm]
        b.hlines(y, 0, x, lw=1.5, color=c)
        b.scatter(x, y, c=c, s=30, marker=m)
        for u, j in zip(x, y):
            b.text(
                u + 0.17,
                j,
                ("%.4f" if u < 1 else "%.3f") % u,
                va="center",
                fontsize=8,
                color=c,
            )
    b.set(
        xlim=(0, 6.85),
        ylim=(2.66, -0.6),
        yticks=h,
        yticklabels=["Neutron", "Heat", "Pair ppm"],
        xlabel="Width multipliers or pair ppm",
    )
    put(
        f,
        4,
        "Response stress and absolute fit",
        "Left, fixed labels and 15.625 mK full window. Bars of numerical error are smaller than the symbols. Mirror reverses the asymmetric response only. Right, profiled joint costs over 1,010 and 66 readings and continuous pair heat bound. Unit shading has different physical units by row. The illustrative cuts are 3.5, 6 and 1 ppm.",
        [("A", r), ("B", v)],
        "window_shifts replay_windows limits",
    )


if __name__ == "__main__":
    overview()
    sources()
    bounds()
    kernels()
