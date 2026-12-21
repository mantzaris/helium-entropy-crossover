"""Scientific gallery. All overlays use the same units as the serialized points."""

from charts import *


def gallery(out):
    H = Gallery(out, "PHYS")
    panel, plot, D, end = H.panel, H.draw, H.D, H.finish
    signs = ["o-", "s--", "^-.", "D:", "x-"]

    def wk(ax):
        ax.set_xscale("log", base=2)
        ax.set_xticks([1, 2, 4, 8, 16], [1, 2, 4, 8, 16])

    H.start(1, "Peak height, population and normal density")
    z = D("profiles")
    ax = panel(
        0,
        "Frozen dispersion, 2.50 atm",
        r"Wave number $q$ ($\mathrm{\AA}^{-1}$)",
        r"$E=\epsilon/k_{\rm B}$ (K)",
    )
    for i, (n, label) in enumerate(
        [("shape", "Smooth display fit"), ("acoustic", "Sound slope")]
    ):
        g = z[z.series == n]
        plot(g.x, g.y, label, i, "--" if i else "-")
    ax.annotate(
        "maxon",
        (1.09, 14.2),
        (0.64, 19),
        arrowprops={"arrowstyle": "-", "color": colors[4]},
        fontsize=8,
    )
    ax.annotate(
        "roton",
        (1.93, 8.55),
        (1.78, 3),
        arrowprops={"arrowstyle": "-", "color": colors[4]},
        fontsize=8,
    )
    legend(ax, loc="upper left")
    ax = panel(
        1,
        "Peaks below and above the switch",
        "Energy (K)",
        r"Fraction per K ($\mathrm{K}^{-1}$)",
    )
    for i, t in enumerate(["0.65", "0.75"]):
        g = z[(z.series == t) & (z.x < 10.3)]
        plot(g.x, g.y, t + " K", i, ["-", "--"][i])
        g = z[z.series == "selected " + t]
        plot(g.x, g.y, t + " K peak", i, marks[i], ms=5)
    legend(ax, 2, "upper left")
    ax = panel(
        2, "High-q shares, varying spectrum", r"Temperature $T$ (K)", "Share (%)"
    )
    for i, (n, label) in enumerate([("fr", "Count"), ("rr", "Normal density")]):
        g = z[z.series == n]
        plot(g.x, 100 * g.y, label, i, ["-", "--"][i])
    ax.axhline(50, color="#7d99a3", ls=":", lw=1)
    legend(ax, loc="upper left")
    ax = panel(3, "Three distinct equalities", "Equality rule", "Temperature (K)")
    a = D("audit")
    r = D("roots").query("P==250 and k==4 and sigma==0 and source=='dynamic'")
    for i, n in enumerate(["rr", "window", "fr"]):
        g = z[z.series == n]
        temp = r.root.iloc[0] if i == 1 else np.interp(0.5, g.y, g.x)
        plot([i, i], [0.45, temp], n, i, "-", lw=2)
        plot(i, temp, n, i, marks[i], ms=6)
        ax.text(i, temp + 0.035, f"{temp:.3f}", ha="center", fontsize=8)
    ax.set(
        xlim=(-0.45, 2.45),
        ylim=(0.45, 1.18),
        xticks=[0, 1, 2],
        xticklabels=["Normal", "Peaks", "Count"],
    )
    end(
        "At 2.50 atm the high-q response overtakes its complement before the peak heights agree. The high-q count catches up later. Panel A uses a degree-18 visual fit to the frozen viewer. B uses fixed 1/64 K bins with exact moving-window maxima as symbols. C and D use the varying viewer and interpolated equalities. These are distinct model observables, with no experimental error bars."
    )

    H.start(2, "The effect of changing the histogram origin")
    z = D("trajectories").query("P==250 and source=='frozen' and k==4 and .61<=T<=.85")
    ax = panel(
        0, "Log ratio through the switch", r"Temperature $T$ (K)", r"$R=\log(H/L)$"
    )
    zero(ax)
    for i, s in enumerate([0, 0.020, 0.050]):
        v = z[z.sigma == s]
        plot(v["T"], v.R, f"{s * 1e3:g} mK", i, signs[i], markevery=5)
    legend(ax, 3, "upper left")
    ax.set_ylim(-3.75, 2.8)
    ax = panel(
        1,
        "Origin changes the fixed-bin root",
        "Origin offset (fraction of width)",
        r"Crossing $T_*$ (K)",
    )
    z = D("origins").query("k==4 and sigma==0")
    for i, (k, n) in enumerate(
        [
            ("fixed_total", "Fixed total"),
            ("fixed_own", "Fixed sector"),
            ("sliding_total", "Moving total"),
            ("sliding_own", "Moving sector"),
        ]
    ):
        plot(z.phase, z[k], n, i, signs[i], markevery=(4 * i, 20), ms=3.2, lw=1.35)
    legend(ax, 2, "upper right")
    ax.set_ylim(0.692, 0.743)
    ax = panel(2, "Pooled offsets by band", "Number of offsets", r"Root error (mK)")
    z = D("envelope")
    plot(z.divisor, z.error * 1e3, "Envelope", 0, "o-")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks(z.divisor, z.divisor)
    ax = panel(
        3,
        "Largest outside competitor",
        r"Width $k$ in $k/256$ K",
        "Relative height (%)",
    )
    wk(ax)
    z = D("roots").query("P==250 and source=='frozen'")
    for i, s in enumerate([0, 0.020, 0.050]):
        v = z[z.sigma == s].sort_values("k")
        plot(v.k, 100 * v.third, f"{s * 1e3:g} mK", i, signs[i])
    legend(ax, 3, "upper left")
    ax.set_ylim(3.8, 13.2)
    end(
        "The 2.50 atm frozen model compares all centers whose boxes fit in [0,5] and [7,10] K. Legends give Gaussian standard deviation. Panels A–C use 1/64 K. B overlays total and sector-only heights. C pools heights before root finding. D divides the strongest outside competitor by a winning height at the root. The spread reflects origin and convention, with no inferred sampling distribution."
    )

    H.start(3, "Broadening reduces the width effect")
    z = D("roots").query("source=='frozen' and P==250")
    ax = panel(
        0, "Resolution slices at 2.50 atm", r"Width $k$ in $k/256$ K", r"$T_*$ (K)"
    )
    wk(ax)
    for i, s in enumerate([0, 0.005, 0.020, 0.050]):
        v = z[z.sigma == s].sort_values("k")
        plot(v.k, v.root, f"{s * 1000:g} mK", i, signs[i])
    ax.set_ylim(0.68, 0.838)
    legend(ax, 2, "upper left")
    ax = panel(
        1, "Forecast against integration", r"Width $k$ in $k/256$ K", r"$T_*$ (K)"
    )
    wk(ax)
    for i, s in enumerate([0, 0.02]):
        v = z[z.sigma == s].sort_values("k")
        plot(v.k, v.root, f"{s * 1000:g} mK integral", i, "o-")
        plot(v.k, v.pred, f"{s * 1000:g} mK model", i, "x--")
    ax.set_ylim(0.679, 0.80)
    legend(ax, 2, "upper left")
    ax = panel(
        2,
        "Signed prediction errors",
        r"Width $k$ in $k/256$ K",
        "Prediction − integral (mK)",
    )
    wk(ax)
    zero(ax)
    for i, s in enumerate([0, 0.005, 0.02, 0.05]):
        v = z[z.sigma == s].sort_values("k")
        plot(v.k, v.pred_error * 1000, f"{s * 1000:g} mK", i, signs[i])
    legend(ax, 2, "upper right")
    ax = panel(
        3,
        "SVP reconstruction and viewer",
        r"Gaussian width $\sigma$ (mK)",
        "Coarse − fine (mK)",
    )
    for i, p in enumerate([0, 250]):
        v = (
            D("roots")
            .query(
                "source=='frozen' and P==@p and k in [2,16] and sigma in [0,.005,.02,.05]"
            )
            .pivot(index="sigma", columns="k", values="root")
        )
        plot(
            v.index * 1000,
            (v[16] - v[2]) * 1000,
            ["SVP reconstruction", "2.50 atm model"][i],
            i,
            signs[i],
        )
    legend(ax)
    end(
        "On each frozen spectrum the coarse width is 16/256 K and the fine width is 2/256 K. Gaussian widths are standard deviations. All cases shown had a root. Single-sector controls had none. SVP is a separately reconstructed spectrum at saturated vapor pressure. No observations of the crossing enter these curves."
    )

    H.start(4, "Edge scaling depends on the order of limits")
    ax = panel(
        0, "Parabolic edge response", r"Blur ratio $s=\sigma/w$", "Dimensionless value"
    )
    z = D("fixtures").query("s>0 and s<100")
    plot(z.s, z.A, r"$\mathcal{A}(s)$", 0, "o-")
    plot(z.s, z.scaled, r"$\sqrt{s}\mathcal{A}(s)$", 1, "s--")
    plot(z.s, z.center / z.s, r"$z_*/s$", 2, "^-.")
    ax.set_xscale("log")
    ax.set_yscale("log")
    legend(ax, 3, "lower left")
    ax.set_ylim(0.056, 7)
    ax = panel(
        1,
        "Sampled well, sharp windows",
        r"$u=w/(a h_q^2)$",
        r"$\mathrm{d}\log M/\mathrm{d}\log w$",
    )
    z = D("scaling").query("beta==0")
    for i, t in enumerate([0, 0.375, 0.5]):
        v = z[(z.theta == t) & (z.h == 0.1)]
        plot(v.u, v.exponent, rf"$\theta={t:g}$", i, signs[i], markevery=9, ms=3.2)
    ax.set_xscale("log")
    ax.set_ylim(-0.1, 1.32)
    legend(ax, 3, "upper right")
    ax = panel(
        2,
        "Mesh collapse for an offset of 3/8",
        r"$u=w/(a h_q^2)$",
        "Mass / smooth prediction",
    )
    for i, h in enumerate([0.1, 0.025, 0.00625]):
        v = z[(z.theta == 0.375) & (z.h == h)]
        plot(v.u, v.ratio, rf"$h_q={h:g}$", i, signs[i], markevery=(i * 3, 9), lw=1.3)
    ax.set_xscale("log")
    legend(ax, 1, "lower right")
    ax = panel(3, "Earlier fixed-bin prediction", "Interpolant", "Median error (mK)")
    z = D("audit").set_index("check")
    for i, n in enumerate(["dilute", "sampled"]):
        plot(
            [0, 1],
            [z.recomputed[v + n] for v in ["linear", "pchip"]],
            n.title(),
            i,
            signs[i],
        )
    ax.set(
        xticks=[0, 1], xticklabels=["Linear", "PCHIP"], xlim=(-0.25, 1.25), ylim=(3, 16)
    )
    legend(ax)
    end(
        "A uses two integral representations of the smooth edge. The coincident curves in C use synthetic steps in inverse angstroms, with geometry rescaled before comparison. At offset 1/2 the lowest chord is flat. D retains the earlier fixed-bin adverse control. Neither the smooth law nor the sampled correction has uniform accuracy across interpolants."
    )

    H.start(5, "Pressure predictions depend on interpolation")
    z = D("pressure")
    ax = panel(0, "Frozen viewer, sharp windows", "Viewer pressure (atm)", r"$T_*$ (K)")
    for i, n in enumerate(["fine", "native", "coarse"]):
        plot(z.atm, z[n], ["Fine", "Native", "Coarse"][i], i, signs[i])
    v = (
        D("roots")
        .query("P!=0 and k==4 and source=='frozen' and sigma==0")
        .sort_values("P")
    )
    plot(v.P / 100, v.pred, "Native prediction", 4, "x", ms=6)
    legend(ax, 2)
    ax = panel(1, "Median absolute error", "Viewer pressure (atm)", "Error (mK)")
    for i, n in enumerate(["dilute", "pred"]):
        plot(z.atm, z[n] * 1e3, ["Smooth dilute", "Sampled model"][i], i, signs[i])
    ax.axhline(10, ls=":", lw=1, color=colors[4])
    ax.set_ylim(0, 17)
    legend(ax, 2, "upper left")
    ax = panel(2, "Change from fine to coarse", "Viewer pressure (atm)", "Shift (mK)")
    for i, n in enumerate(["shift", "pred_shift"]):
        plot(z.atm, z[n] * 1e3, ["Integrated", "Forecast"][i], i, signs[i])
    legend(ax)
    ax = panel(
        3,
        "Same forecast, new interpolants",
        "Viewer pressure (atm)",
        "Native residual (mK)",
    )
    zero(ax)
    for i, (kind, g) in enumerate(
        D("interpolants").query("k==4 and sigma==0").groupby("kind")
    ):
        a = g.merge(v[["P", "pred"]], on="P").sort_values("P")
        plot(
            a.P / 100,
            1000 * (a.pred - a.root),
            kind.upper() if i == 2 else kind.title(),
            i,
            signs[i],
        )
    legend(ax, 3, "upper left")
    ax.set_ylim(top=ax.get_ylim()[1] + 8)
    end(
        "Predictions use local geometry alone. Widths are 2, 4 and 16 in units of 1/256 K. The 10 mK criterion applies to the median across pressures. D evaluates one forecast against alternative native-window roots. All eleven pressures were previously seen. The external reconstruction is analyzed separately in F06."
    )

    H.start(6, "Smoothing fails a missing-data test")
    ax = panel(
        0,
        "Missing pressure-column values",
        "Momentum row (zero-based index)",
        "Pressure (bar)",
    )
    z = D("masks")
    for i, (bar, g) in enumerate(z.groupby("bar")):
        v = g[~g.present]
        plot(v.position, np.full(len(v), i), str(bar) + " bar", i, "|", ms=7)
    ax.set_yticks(range(7), [f"{v:g}" for v in sorted(z.bar.unique())])
    ax.set_xlim(-15, 1065)
    ax = panel(
        1, "Acoustic completion on SVP", "Mask label (bar)", "Largest |error| (mK)"
    )
    z = D("mask_recovery").query("case=='primary'")
    zz = z.assign(error=z.error.abs() * 1000)
    for i, (g, n) in enumerate(
        [
            (zz.query("method=='Hermite' and slope_scale==1"), "Hermite"),
            (zz.query("method=='clamped'"), "Clamped"),
            (zz.query("method=='Hermite'"), "Incl. ±2% slope"),
        ]
    ):
        v = g.groupby("bar").error.max()
        plot(range(7), v, n, i, signs[i])
    xt = [f"{v:g}" for v in sorted(z.bar.unique())]
    ax.set_xticks(range(7), xt, rotation=19)
    ax.set_ylim(0, 4.25)
    legend(ax, 2, "upper left")
    ax = panel(
        2,
        "Recovery after pressure smoothing",
        "Mask label (bar)",
        "Largest |error| (mK)",
    )
    z = D("mask_filter")
    for i, (m, g) in enumerate(z.groupby("method")):
        v = (g.error.abs() * 1000).groupby(g.bar).max()
        plot(range(7), v, m, i, signs[i])
    plot([0, 6], [10, 10], "Limit", 4, ":")
    ax.set_xticks(range(7), xt, rotation=19)
    legend(ax, 3, "lower left")
    ax.set_ylim(-4, 44)
    ax = panel(
        3, "Pressure-column roton fits", "Reported pressure (bar)", r"Gap $\Delta$ (K)"
    )
    v = D("roton_fits")
    plot(v.bar, v.gap, "Local weighted fit", 0, "o-", ms=4)
    for i, (m, g) in enumerate(
        D("measurement_scenarios").query("mode=='common' and accepted").groupby("mode")
    ):
        t = g.groupby("bar").gap
        for j, u in enumerate([0.025, 0.975]):
            a = t.quantile(u)
            plot(
                a.index,
                a,
                ("2.5%" if j == 0 else "97.5%") + " scenario",
                j + 1,
                ["--", ":"][j],
                lw=1.1,
            )
    legend(ax)
    end(
        "Each pressure label in A–C denotes a mask applied to the same SVP curve. B and C show worst errors over three sharp widths. C fails the 10 mK transfer gate. D uses the actual energy columns and common-error simulations with a separate raw-minimum fit center. The percentiles are sensitivity scenarios. The final pressure lies beyond viewer support."
    )

    H.start(7, "Similar heat capacities, different crossings")
    ax = panel(
        0, "SVP and the empirical fit", r"Temperature $T$ (K)", "Model / fit − 1 (%)"
    )
    z = D("bulk").query("P==0")
    zero(ax)
    for i, k in enumerate(["residual", "minus", "plus"]):
        plot(
            z.t / 100,
            z[k] * 100,
            ["Nominal", "−3 mK", "+3 mK"][i],
            i,
            ["-", "--", "-."][i],
        )
    legend(ax, 3, "lower left")
    ax.set_ylim(-6.7, 3.7)
    ax = panel(
        1, "Local change at the minimum", r"Temperature $T$ (K)", r"$C_V$ change (ppm)"
    )
    z = D("deformation")
    zero(ax)
    for i, m in enumerate([-0.65, 0.65]):
        g = z[z.amplitude == m]
        plot(g["T"], 1e6 * g.relative, rf"$\gamma={m:+g}$", i, signs[i], markevery=9)
    legend(ax)
    ax = panel(
        2, "Crossings of the same models", r"Width $k$ in $k/256$ K", r"$T_*$ (K)"
    )
    for i, m in enumerate([-0.65, 0.65]):
        g = z[z.amplitude == m].iloc[0]
        plot([2, 4, 16], [g.fine, g.native, g.coarse], rf"$\gamma={m:+g}$", i, signs[i])
    ax.set_xscale("log", base=2)
    ax.set_xticks([2, 4, 16], [2, 4, 16])
    legend(ax)
    ax = panel(
        3,
        "Ideal counts at 2.50 atm",
        "Absolute crossing error (mK)",
        "Cumulative fraction",
    )
    z = D("counts")
    for i, ((s, N), g) in enumerate(z.groupby(["sigma", "N"])):
        v = g.error.abs().sort_values().to_numpy() * 1e3
        plot(
            v,
            np.arange(1, len(v) + 1) / len(g),
            f"{s * 1000:g} mK, " + ("10k" if N == 10000 else "1M"),
            i,
            ["-", "--", "-.", ":"][i],
        )
    ax.set_xlim(0, 50)
    legend(ax, loc="lower right")
    end(
        "A compares a model with a corrected empirical fit at fixed molar volume. The temperature offsets illustrate calibration sensitivity. B and C deform the reconstructed SVP spectrum while matching its heat capacity at 0.85 K. D uses 1,000 Poisson replicates for each Gaussian width and incident population scale. There are no measured crossing points."
    )

    H.start(8, "Negative controls and limits of the local theory")
    ax = panel(0, "Failure of monotonicity", "Temperature (K)", r"Log ratio $R$")
    for i, (n, g) in enumerate(D("counter").groupby("model")):
        plot(g["T"], g.R, n.title(), i, signs[i])
    zero(ax)
    legend(ax, 3, "upper left")
    ax.set_ylim(top=16)
    ax = panel(
        1,
        "Local perturbations, 2.50 atm",
        "Perturbation (%)",
        "Forecast − integrated shift (mK)",
    )
    zero(ax)
    for i, (n, g) in enumerate(D("interventions").groupby("parameter")):
        plot(g.perturb * 100, 1000 * (g.predicted - g.actual), n, i, signs[i])
    legend(ax, 3, "upper left")
    ax.set_ylim(top=ax.get_ylim()[1] * 1.6)
    ax = panel(
        2, "A separate sine dispersion", "Relative energy width", "Relative error"
    )
    a = D("sine").query("w>.0001")
    for i, n in enumerate(["leading", "corrected"]):
        plot(
            a.w,
            abs(a[n] / a.exact - 1),
            ["Leading edge", "First correction"][i],
            i,
            signs[i],
            markevery=5,
        )
    ax.set_xscale("log")
    ax.set_yscale("log")
    legend(ax)
    ax = panel(
        3,
        "Detailed balance for two lines",
        "Temperature (K)",
        "Gain per million loss events",
    )
    for i, (e, g) in enumerate(D("gain").groupby("E")):
        plot(g["T"], g.gain_per_million, f"{e:.2f} K", i, signs[i], markevery=14)
    ax.set_yscale("log")
    legend(ax)
    end(
        "A compares a two-line detector with a double-lobed kernel and an additive background. B compares local forecasts and direct integration after isolated model perturbations. C uses a normalized spin-chain boundary under uniform momentum measure. D gives ideal detailed balance before efficiency and background corrections. Neither C nor D is a measured helium crossing."
    )
    H.index()
