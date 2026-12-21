from stress import *
from benchmarks import *

steps = [
    ("pressure", pressure, "viewer"),
    ("origins", origins, "viewer"),
    ("consistency", consistency, "external"),
    ("interventions", interventions, "external"),
    ("scaling", scaling, "synthetic"),
    ("bulk", bulk, "external"),
    ("masks", masks, "external"),
    ("counter", counter, "viewer"),
    ("noise", noise, "external"),
    ("secondary", secondary, "external"),
    ("profiles", profile, "viewer"),
    ("sine", sine, "synthetic"),
    ("deformation", deformation, "external"),
    ("smooth", smooth, "external"),
    ("corrections", corrections, "synthetic"),
    ("diagnostics", checks, "external"),
    ("enclose", enclose, "external"),
    ("instrument", instrument, "external"),
]


tag = "PHYS"


def verify(r):
    forecast(C0.parent, False)
    D = lambda n: pd.read_csv(r / (n + ".csv"))
    for name, size in [
        ("roots", 535),
        ("trajectories", 46010),
        ("origins", 156),
        ("convergence", 120),
        ("pressure", 11),
        ("smooth", 180),
        ("measurement_scenarios", 14000),
        ("roton_fits", 7),
        ("mask_filter", 42),
        ("mask_recovery", 108),
        ("deformation", 255),
        ("enclosures", 24),
        ("scaling", 4575),
        ("counts", 4000),
        ("bulk", 357),
        ("calibration", 2000),
        ("corrections", 114),
        ("sine", 49),
        ("instrument", 8),
    ]:
        assert len(D(name)) == size, name
    s = D("roots")
    assert (
        (s.left <= s.root).all()
        and (s.root <= s.right).all()
        and (s.Rl < 0).all()
        and (s.Rr > 0).all()
    )
    a = s.query("source=='frozen'")
    assert (
        len(a) == 290
        and min(a.min_scan_step) > 0
        and max(a.res.abs()) < 1e-7
        and max(a.third) < 1
    )
    assert a.hi_fraction.min() > 0.98 and a.lo_fraction.min() > 0.999
    sealed = pd.read_csv(C0 / "forecast.csv")
    c = a.merge(sealed, on=["P", "k", "sigma"], validate="1:1")
    assert len(c) == len(sealed) and np.max(abs(c.pred_x - c.pred_y)) < 1e-12
    assert abs(a.pred - a.root - a.pred_error).max() < 1e-12
    assert min(np.diff(D("anomaly").R)) > 0
    assert D("fixtures").error.abs().max() < 1e-9
    assert D("integration_fixtures").energy_err.abs().max() < 1e-7
    c = D("convergence")
    assert (
        c.drift.abs().max() < 1e-4
        and c[["adaptive", "relative", "energy", "doubled"]].abs().max().max() < 1e-7
    )
    assert (
        D("enclosures").radius.max() < 1e-4 and D("thermo").identity.abs().max() < 1e-8
    )
    v = D("pressure")
    assert ((v.coarse - v.fine - v["shift"]).abs() < 1e-11).all()
    assert v.pred.median() < 0.01 and v.pred.median() < 0.75 * v.dilute.median()
    assert D("transfer").query("interpolant=='joined' and sigma==0").wins.iloc[0] == 0
    assert D("mask_recovery").query("case=='primary'").error.abs().max() < 0.01
    assert (
        D("mask_filter").groupby("method").error.apply(lambda x: x.abs().max()) > 0.01
    ).all()
    assert (
        D("masks").groupby("bar").present.sum().tolist() == D("roton_fits").n.tolist()
    )
    assert D("smooth").root.notna().all() and D("smooth").res.abs().max() < 1e-7
    assert max(abs(D("sine").mass - D("sine").exact)) < 1e-11
    assert D("corrections").query("branch=='shell'").res.abs().max() < 0.00025
    z = D("deformation")
    assert (z.lower <= 0).all() and (z.upper >= 0).all()
    w = z.pivot(index="T", columns="amplitude", values="Cv")
    assert abs(w[0.65] / w[-0.65] - 1).max() < 0.000065 and np.ptp(z.native) > 0.03
    print(
        "Verified sealed forecasts, brackets, peak envelopes, masks, model reversals and the matched heat-capacity pair."
    )


def macros(r):
    D = lambda n: pd.read_csv(r / (n + ".csv"))
    z = D("roots")
    f = z.query("source=='frozen'")
    s = f.query("P==0 and k in [2,4,16] and sigma==0").sort_values("k")
    v = f.query("P==250 and k in [2,4,16] and sigma==0").sort_values("k")
    p = D("pressure")
    b = D("deformation")
    d = b.pivot(index="T", columns="amplitude", values="Cv")
    x = D("origins").query("k==4 and sigma==0")
    u = D("convergence")
    m = D("mask_recovery")
    h = D("mask_filter")
    rpt = D("roton_fits")
    w = D("smooth")

    def fmt(y):
        return f"{y:.6f}"

    def mk(y):
        return f"{1000 * y:.3f}"

    def join(items):
        return r"\\ ".join(items) + r"\\"

    values = dict(
        nFrozen=len(f),
        nDiscrete=len(z) - len(f),
        nSmooth=len(w),
        nativeTemp=fmt(v.root.iloc[1]),
        anchorTemp=fmt(s.root.iloc[1]),
        fineTemp=fmt(v.root.iloc[0]),
        coarseTemp=fmt(v.root.iloc[2]),
        viewerShift=mk(np.ptp(v.root)),
        rawScore=mk(p.dilute.median()),
        mainScore=mk(p.pred.median()),
        fracScore=f"{100 * (1 - p.pred.median() / p.dilute.median()):.2f}",
        maxScore=mk(p.pred.max()),
        shiftScore=mk(p.shift_error.abs().median()),
        noShift=mk(p["shift"].abs().median()),
        maxShift=mk(p.shift_error.abs().max()),
        fixedScore=mk(p.fixed.median()),
        thirdPct=f"{f.third.max() * 100:.2f}",
        highPct=f"{f.hi_fraction.min() * 100:.2f}",
        smearScore=mk(h.error.abs().max()),
        maskScore=mk(m.query("case=='primary'").error.abs().max()),
        holeScore=mk(m.query("case=='edge_hole'").error.abs().max()),
        pairShift=mk(np.ptp(b.native)),
        pairFine=mk(np.ptp(b.fine)),
        pairCoarse=mk(np.ptp(b.coarse)),
        pairDiff=f"{abs(d[0.65] / d[-0.65] - 1).max() * 1e6:.2f}",
        phaseMin=fmt(x.fixed_total.min()),
        phaseMax=fmt(x.fixed_total.max()),
        phaseMedian=fmt(x.fixed_total.median()),
        maxConverge=f"{u.drift.abs().max() * 1e11:.3f}",
        maxMass=f"{u[['relative', 'energy', 'doubled', 'adaptive']].abs().max().max() * 1e13:.3f}",
        boundSize=f"{D('enclosures').radius.max() * 1e5:.2f}",
    )
    values["phaseRows"] = join(
        [
            f"{lab} & {g.fixed_own:.6f} & {g.fixed_total:.6f} & {g.sliding_own:.6f} & {g.sliding_total:.6f} & {1e3 * g.interaction:.4f}"
            for lab, g in [
                (f"{1000 * v.sigma:g}", v)
                for v in D("origins").query("k==4 and phase==0").itertuples()
            ]
        ]
    )
    values["pressureRows"] = join(
        [
            f"{g.atm:.2f} & {g.fine:.5f} & {g.native:.5f} & {g.coarse:.5f} & {1e3 * g.dilute:.2f} & {1e3 * g.pred:.2f} & {g.shift * 1e3:.2f} & {1e3 * g.shift_error:+.2f}"
            for g in p.itertuples()
        ]
    )
    values["maskRows"] = join(
        [
            f"{g.bar:.2f} & {g.missing:d} & {g.qr:.4f} & {g.gap:.4f} & {g.a:.2f} & {g.sd_independent * 1e3:.2f} & {1e3 * h[h.bar == g.bar].error.abs().max():.2f}"
            for g in rpt.itertuples()
        ]
    )
    values["pairRows"] = join(
        [
            f"{g.amplitude:+.2f} & {g.c:.5f} & {g.shift_max * 1000:.3f} & {g.fine:.6f} & {g.native:.6f} & {g.coarse:.6f}"
            for g in b.drop_duplicates("amplitude").itertuples()
        ]
    )
    values["countRows"] = join(
        [
            f"{1000 * g.sigma:g} & {g.N:,} & {g.n:,} & {g.multiple} & {1000 * g.mae:.2f} & {1000 * g.lo:.2f} & {1000 * g.hi:.2f}"
            for g in D("stability").itertuples()
        ]
    )
    vals = []
    for label, df in [("2.50", v), ("SVP", s)]:
        for g in df.itertuples():
            a = w[(w.P == g.P) & (w.k == g.k) & (w.sigma == 0)].set_index("kind")
            vals.append(
                f"{label} & {g.k} & {g.root:.6f} & {a.root.pchip:.6f} & {a.root.joined:.6f} & {g.pred:.6f} & {g.pred_error * 1000:+.2f}"
            )
    values["svpRows"] = join(vals)
    values["transferRows"] = join(
        [
            f"{g.interpolant} & {g.count:d} & {1000 * g.dilute:.3f} & {1000 * g.model:.3f} & {1000 * g.worst:.3f} & {g.wins:d}"
            for g in D("transfer").query("sigma==0").itertuples()
        ]
    )
    values["thermoRows"] = join(
        [
            f"{('SVP' if g.P == 0 else ('%.2f' % (g.P / 100)))} & {g.N / 1e24:.3f} & {g.rho:.5f} & {g.U:.1f} & {g.Cv:.1f} & {100 * g.share_N:.3f} & {100 * g.share_rho:.3f}"
            for g in D("thermo").query("cut=='base' and T==.70").itertuples()
        ]
    )
    G = D("fit_spread").query("ac==.1 and span==.076 and k==4").sort_values("P")
    sv = (
        D("interpolants")
        .query("k in [2,4,16] and sigma==0")
        .groupby(["P", "k"])
        .root.agg(np.ptp)
        .groupby("P")
        .max()
    )
    rows = []
    for x0 in G.itertuples():
        lab = f"{x0.P / 100:.2f}" if x0.P else "SVP"
        width = (
            sv[x0.P]
            if x0.P
            else max(
                np.ptp(np.r_[u.root.to_numpy(), u.linear.iloc[0]])
                for _, u in w.query("P==0 and sigma==0 and k in [2,4,16]").groupby("k")
            )
        )
        rows.append(
            f"{lab} & {x0.b:.3f} & {x0.qr:.4f} & {x0.gap:.5f} & {x0.a:.2f} & {1000 * x0.rmse_low:.2f} & {1000 * x0.rmse_high:.2f} & {1000 * width:.2f}"
        )
    values["geoRows"] = join(rows)
    return values
