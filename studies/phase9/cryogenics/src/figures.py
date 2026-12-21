from plotting import *
from liquid import *

read, folder = paths()
F = [make(*v) for v in tables().values()] + [recommended()]
t = np.linspace(0.4, 0.8, 401)
f, (a, b) = axes(h=2.7)
for j in range(1, 4):
    line(a, j - 1, t, 100 * (F[j](t) / F[0](t) - 1), (sources + ["DB spline"])[j], 70)
a.axhline(0, c="black", lw=0.6)
label(a, "(a)  Relative to Greywall", "Temperature (K)", "Capacity difference (%)")
a.legend(loc="lower left")
d = read("operating")
v = d[d.method == "scaled"]
for j, s in enumerate(sources):
    q = v[v.source == s]
    b.bar(
        np.arange(4) + (j - 1) * 0.235,
        q.Q,
        width=0.226,
        color=colors[j],
        label=s,
        hatch=["", "///", "..."][j],
        edgecolor="white",
        lw=0.4,
    )
b.set_xticks(range(4), [".40–.80", ".45–.55", ".65–.75", ".70–.80"])
b.legend()
label(b, "(b)  Reversible liquid heat", "Interval (K)", "Heat (mJ/mol)")
save(f, folder, "liquid")
f, (a, b) = axes(h=2.7)
d = read("offsets")
for i, s in enumerate(sources):
    ids = [0, 1, 2, 3, 4]
    a.scatter(
        d[s].iloc[ids], np.arange(5), marker=mk[i], s=25, c=colors[i], label=s, zorder=4
    )
a.set_yticks(
    np.arange(5), ["Original", "Shared −1", "Shared +1", "G−1, W+1", "G+1, W−1"]
)
a.set_ylim(5.35, -0.55)
a.legend(loc="lower center", ncol=3, columnspacing=0.6, handlelength=0.6)
label(a, "(a)  Pulse of 10 mJ/mol", "Final temperature (mK)", "Offsets (mK)")
d = read("budget")
for i, s in enumerate(sources):
    q = d[(d.source == s) & (d.case == "windows")]
    b.plot(
        np.arange(4) + (i - 1) * 0.12,
        q.positive_mK,
        marker=mk[i],
        c=colors[i],
        ls="none",
        label=s,
    )
b.set_xticks(range(4), [".40–.80", ".45–.55", ".65–.75", ".70–.80"])
b.set_ylim(0.8, 2.45)
b.axhline(1, ls=":", c="black", lw=0.8)
b.legend(loc="upper right")
label(b, "(b)  +1 mK endpoint drift", "Interval (K)", "Allowed positive offset (mK)")
save(f, folder, "pulse")
f, (a, b) = axes(h=2.85)
r = read("lipschitz")
r = r[(r.Q > 9.999) & (r.Q < 10.001) & (r.eta == 0)]
for i, method in enumerate(["median", "split"]):
    v = r[r.method == method].iloc[0]
    sites = [x for x in (v.site1, v.site2) if pd.notna(x)]
    z = np.linspace(0.4, v.b, 401)
    line(
        a,
        i,
        z,
        np.minimum.reduce([abs(z - x) for x in sites]) * F[3](z),
        ["One site", "Two sites"][i],
    )
    a.scatter(sites, [0] * len(sites), marker=mk[i], c=colors[i], s=28)
label(a, "(a)  Where to calibrate", "Temperature (K)", r"$C_0(T)\,d(T,X)$ (mJ/mol)")
a.legend(loc="upper left")
z = read("holdout").groupby("method")
names = ["none", "mid", "median", "quarters", "split"]
for i, y in enumerate(
    [z.err_mK.apply(lambda x: x.abs().max()), z.worst_01pct.max(), z.worst_1pct.max()]
):
    b.scatter(
        y.loc[names],
        np.arange(5) + (i - 1) * 0.15,
        marker=mk[i],
        c=colors[i],
        s=22,
        label=["Ideal", "0.1%", "1%"][i],
    )
b.axvline(1, color="black", ls=":", lw=0.8)
b.set_yticks(np.arange(5), ["None", "Midpoint", "Median", "Quarters", "Split"])
b.set_ylim(4.55, -1.38)
b.legend(ncol=3, handlelength=0.9, columnspacing=0.55, loc="upper center")
label(b, "(b)  Whole-series holdouts", "Worst absolute error (mK)")
save(f, folder, "design")
f, (a, b) = axes(h=2.65)
for i, s in enumerate(sources):
    q = d[d.source == s]
    ys = read("calibration").query("source==@s").set_index("scenario")
    vals = ys.loc[["offset1", "gain1", "axisGain1", "bow1", "scale1"]].drift_mK
    a.scatter(
        np.arange(5) + (i - 1) * 0.14,
        np.array(vals),
        marker=mk[i],
        color=colors[i],
        label=s,
    )
a.set_xticks(range(5), ["Offset", "Gain", "Axis", "Bow", "Scale"])
a.legend(loc="lower left")
label(a, "(a)  Positive perturbations", "", "Final drift (mK)")
v = read("anchors")
for j, k in enumerate(["none", "mid", "median", "split"]):
    r = v[v.method == k].groupby("a").relative_pct.apply(lambda z: z.abs().max())
    line(b, j, np.arange(4), r.values, ["None", "Midpoint", "Median", "Split"][j], 1)
b.set_xticks(range(4), [".40–.80", ".45–.55", ".65–.75", ".70–.80"])
b.legend(ncol=2, loc="upper right", columnspacing=0.6)
b.set_ylim(-0.08, 4.5)
label(b, "(b)  Interval transfer", "Interval (K)", "Worst heat error (%)")
save(f, folder, "transfer")
