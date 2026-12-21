from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from phase3_common import *
from charts import *

out = Path(os.getenv("P3_ART", Path(__file__).resolve().parents[1]))


def graph(tag):
    h = Gallery(out, tag + "-P3")
    return h, h.panel, h.draw, h.D, h.finish


def cats(ax, names, r=0):
    ax.set_xticks(range(len(names)), names, rotation=r, ha="right" if r else "center")


def tag_y(ax, idx, names):
    ax.set_yticks(idx, names)


h, pan, plot, D, end = graph("PHYS")
h.start(1, "Heat-capacity agreement hides a resolution reversal")
plt.close(h.fig)
h.fig, h.axes = plt.subplots(3, 2, figsize=(7.45, 7.05), layout="constrained")
h.fig.get_layout_engine().set(w_pad=0.08, h_pad=0.07, hspace=0.03, wspace=0.03)
h.fig.suptitle(
    h.id + "    " + h.title,
    fontsize=11.8,
    fontweight="bold",
    ha="left",
    x=0.016,
    color="#13354b",
)
a = pan(0, "Modified roton edges", "Wave number (Å⁻¹)", "Above reference gap (mK)")
z = D("profiles")
s = z[abs(z.q - 1.92) <= 0.061]
for i, (k, r) in enumerate(s.groupby("side")):
    plot(r.q, r.relative_gap, ["−0.65", "+0.65"][i], i, ["-", "--"][i])
legend(a)
a.set_xlim(1.86, 1.98)
a = pan(1, "Compensation at 0.85 K", "Temperature (K)", "Relative difference (ppm)")
z = D("bulk_pairs").query('case=="native"')
plot(z["T"], z.cv_ppm, "Heat capacity", 0)
plot(z["T"], z.rho_ppm, "Normal density", 1, "--")
zero(a)
legend(a)
a = pan(2, "Crossings at fixed width", "Gaussian σ (mK)", "Temperature (K)")
z = D("reversal")
d = z.query('case=="native" and k==4')
for i, k in enumerate(["minus_root", "plus_root"]):
    plot(d.sigma, d[k], ["−0.65", "+0.65"][i], i, ["o-", "s--"][i], ms=2.5)
legend(a)
a = pan(3, "Difference reverses sign", "Gaussian σ (mK)", "Positive − negative (mK)")
for i, k in enumerate([2, 4, 16]):
    r = z.query('case=="native" and k==@k')
    plot(r.sigma, r.delta, f"{k * 1000 / 256:.2f} mK", i, ["--", "-", ":"][i])
zero(a)
legend(a)


def extra(x, y, name, k, style, **kw):
    for i, j in zip(x, y):
        h.data.append(
            dict(
                panel="EF"[h.i - 4],
                series=name,
                x=i,
                y=j,
                x_label=h.ax.get_xlabel(),
                y_label="log2 k" if h.i == 4 else "case index",
            )
        )
    h.ax.plot(x, y, style, color=colors[k], label=name, **kw)


h.i = 4
a = h.axes.flat[4]
h.ax = a
a.set_title("E    Computed sign on the model grid", loc="left")
p = z[z.case == "native"].pivot(index="k", columns="sigma", values="delta")
xx = p.columns.values
yy = np.log2(p.index.to_numpy())
arr = p.to_numpy()
from matplotlib.colors import TwoSlopeNorm

im = a.pcolormesh(
    xx,
    yy,
    arr,
    shading="nearest",
    cmap="RdBu_r",
    norm=TwoSlopeNorm(vmin=-7, vcenter=0, vmax=40),
)
a.set_xlabel("Gaussian σ (mK)")
a.set_ylabel("Window (mK)")
a.set_yticks(yy, [f"{2 ** int(i) * 1e3 / 256:.1f}" for i in yy])
a.set_xlim(0, 100)
a.grid(False)
cb = h.fig.colorbar(im, ax=a, pad=0.012)
cb.set_label("Shift (mK)")
for y, row in zip(yy, arr):
    for x, v in zip(xx, row):
        h.data.append(
            dict(
                panel="E",
                series="width " + str(2**y * 1e3 / 256) + " mK",
                x=x,
                y=v,
                x_label="sigma (mK)",
                y_label="shift (mK)",
            )
        )
c = D("crossings")
r = c[c.case == "native"]
extra(
    r.critical,
    np.log2(r.k),
    "Zero locus (log2 k)",
    4,
    "o-",
    ms=3.4,
    markerfacecolor="white",
)
h.i = 5
a = h.axes.flat[5]
h.ax = a
a.set_title("F    Location of the reversal", loc="left")
a.set(xlabel="Critical RMS blur (mK)", ylabel="")
keys = ["native", "amp.15", "pchip", "smooth", "stride10", "logistic", "Laplace"]
for i, k in enumerate(keys):
    y = c[(c.case == k) & (c.k == 4)].critical.iloc[0]
    extra([y], [i], k, i % 5, "D", ms=4.6)
a.set_yticks(
    range(len(keys)),
    [
        "Chords",
        "Amplitude 0.15",
        "PCHIP",
        "Smooth bowl",
        "Stride 10",
        "Logistic",
        "Laplace",
    ],
)
a.invert_yaxis()
a.set_xlim(20, 70)
end(
    "Static SVP model, paired edge perturbations with heat capacity matched at 0.85 K. A common response is applied to both optimized bands. Positive minus negative amplitude gives the plotted shift. C and F use width 15.625 mK. E displays sampled cells with refined zero locations. F varies one assumption at a time. No detector or crossing was measured."
)
h.start(2, "How far apart can compatible crossings lie?")
a = pan(0, "Heat capacity alone", "Relative tolerance", "Largest separation (mK)")
z = D("diameter")
for i, s in enumerate([0, 5, 20, 50]):
    r = z.query('obs=="A" and sigma==@s').sort_values("tol")
    plot(r.tol, r.diameter, f"σ = {s} mK", i, ["o-", "s--", "^-.", "D:"][i])
a.set_xscale("log")
legend(a, 2)
a = pan(
    1, "Adding information at one ppm", "Observation set", "Largest separation (mK)"
)
for i, s in enumerate([0, 20, 50]):
    r = z.query("tol==1e-6 and sigma==@s")
    plot(range(6), r.diameter, f"{s} mK", i, ["o-", "s--", "^-."][i])
cats(a, list("ABCDEF"))
legend(a)
a = pan(2, "Calorimetric conditioning", "Singular value index", "Singular value")
u = D("singular")
for i, (k, r) in enumerate(u.groupby("operator")):
    plot(
        r["index"],
        r.value,
        dict(Cv="Heat capacity", both="Together", rho="Normal density")[k],
        i,
        ["o-", "s--", "^-."][i],
    )
a.set_yscale("log")
legend(a)
a = pan(
    3,
    "A single dispersion measurement",
    "Wave number (Å⁻¹)",
    "Remaining separation (mK)",
)
u = D("one_probe")
for i, s in enumerate([0, 20, 50]):
    r = u.query("tol==1e-6 and sigma==@s and 1.72<=q<=2.12")
    plot(r.q, r.diameter, f"{s} mK", i, ["-", "--", "-."][i])
a.axvline(1.92, c=colors[4], ls=":", lw=1)
a.set_ylim(0,20)
legend(a, 3, 'upper center')
end(
    "Enumeration of 145 constructed SVP spectra at 15.625 mK width. A heat capacity alone, B also normal density, C sound, D four flank energies, E gap, F all. D in the lower right varies a single probe at 0.2 mK pair tolerance. Singular values use the declared coefficient scales. Only the finite dictionary has been exhausted."
)
h.start(3, "Interpolation can change which prediction wins")
z = D("representation")
methods = ["linear", "pchip", "constrained", "quadratic", "quartic", "cubic"]
labs = ["Linear", "PCHIP", "Limited", "Local 2", "Local 4", "Cubic"]
for i, s in enumerate([0, 0.02]):
    a = pan(
        i,
        ["Sharp response", "Common 20 mK Gaussian"][i],
        "Representation",
        "Median absolute error (mK)",
    )
    r = (
        z[z.sigma == s]
        .groupby(["P", "method"])[["geometry", "simple"]]
        .agg(lambda x: np.median(abs(x)))
        .groupby(level=1)
        .median()
        .loc[methods]
    )
    for j, k in enumerate(["geometry", "simple"]):
        plot(range(6), r[k], ["Geometry", "Simple"][j], j, ["o-", "s--"][j])
    cats(a, labs, 24)
    legend(a)
a = pan(2, "Momentum holdouts", "Representation", "Median energy RMSE (mK)")
z = D("reconstruction")
for j, k in enumerate(["alternating", "block", "flanks"]):
    r = z[z.case == k].groupby("method").RMSE.median().loc[methods]
    plot(
        range(6),
        r,
        ["Every fifth", "Center block", "Flanks"][j],
        j,
        ["o-", "s--", "^-."][j],
    )
a.set_yscale("log")
cats(a, labs, 24)
legend(a, 2)
a = pan(
    3,
    "SVP recovery under seven masks",
    "Withheld half-width at 1.92 Å⁻¹ (Å⁻¹)",
    "Worst root error (mK)",
)
z = D("mask_validation")
for i, m in enumerate(["pchip", "local2", "local4"]):
    r = (
        z[(z.method == m) & (z.noise == "none")]
        .groupby("case")
        .error.apply(lambda t: max(abs(t)))
    )
    plot(
        [0, 0.012, 0.03, 0.06],
        r.loc[["clean", "1.92_0.012", "1.92_0.03", "1.92_0.06"]],
        ["PCHIP", "Local 2", "Local 4"][i],
        i,
        ["o-", "s--", "^-."][i],
    )
a.axhline(10, ls=":", lw=1, c=colors[4])
legend(a)
end(
    "A–B score the earlier geometry and simple formulas at the same response, taking median error across three widths and then eleven seen pressures. C tests held viewer energies without fitting crossing outcomes. D uses the seven pressure masks on one SVP reference. The 10 mK line is the earlier transfer threshold."
)
h.start(4, "Resolution changes both contrast and required counts")
z = D("instrument").query("background==0")
a = pan(0, "Fixed-temperature contrast", "RMS blur (mK)", "Log double ratio")
plot(
    z.sigma[z.sigma <= 100],
    z.logcontrast[z.sigma <= 100],
    "Midpoint temperature",
    0,
    "o-",
)
zero(a)
a = pan(1, "Ideal gain counts per window", "RMS blur (mK)", "Expected counts for 3σ")
t = D("instrument")
for i, (k, r) in enumerate(t[t.sigma <= 100].groupby("background")):
    plot(r.sigma, r.gain, f"B/S = {k}", i, ["o-", "s--", "^-."][i], ms=3)
a.set_yscale("log")
legend(a)
a = pan(2, "Energy-gain penalty", "RMS blur (mK)", "Equivalent loss counts")
plot(z.sigma, z.loss, "Loss scale", 1, "s-")
a.set_yscale("log")
a.set_xscale("symlog", linthresh=5)
a.set_xlim(0,670)
a.set_xticks([0,5,20,50,100,500],["0","5","20","50","100","500"])
a = pan(
    3,
    "Moving weights near the minimum",
    "Energy above sampled gap (mK)",
    "Window acceptance",
)
u = D("kernel")
for i, (k, r) in enumerate(u.groupby("sigma")):
    if k == 28.166:
        continue
    plot(r.E, r.K, f"{k:g} mK", i, ["-", "--", ":", "-.", "--"][i])
legend(a)
end(
    "Pair evaluated at the midpoint of its two roots for each resolution. Four independent Poisson windows, equal net counts, an equal-exposure background run and a three-standard-error contrast are assumed. Loss scale uses detailed balance at the gap. The near-zero contrast around 28 mK makes discrimination very expensive. No beam time is inferred."
)
h.start(5, "Validation exposes two different sources of error")
a = pan(
    0, "Perturbation near the common root", "Gaussian σ (mK)", "Linearized shift (mK)"
)
z = D("mechanism")
for i, k in enumerate([0.01, 0.65]):
    m = z[z.gamma == k]
    n = z[z.gamma == -k]
    plot(
        m.sigma,
        (m.response.to_numpy() - n.response.to_numpy()) * 0.65 / k,
        ["Small signal × 65", "Full perturbation"][i],
        i,
        ["o-", "s--"][i],
    )
zero(a)
legend(a)
a = pan(1, "Temperature coverage check", "Relative tolerance", "Sharp separation (mK)")
r = D("uniform")
t = D("nonlinear")
for i, (d, col) in enumerate(
    [(t[t.sigma == 0], "diameter"), (r[r.sigma == 0], "shift")]
):
    plot(d.tol, d[col], ["51 nodes", "Uniform check"][i], i, ["o-", "s--"][i])
a.set_xscale("log")
legend(a)
a = pan(2, "Noise and masked recovery", "Reconstruction", "Median absolute error (mK)")
d = D("mask_validation")
for i, k in enumerate(["independent", "correlated"]):
    r = d[d.noise == k].groupby("method").error.apply(lambda s: np.median(abs(s)))
    plot(range(3), r.loc[["pchip", "local2", "local4"]], k.title(), i, ["o-", "s--"][i])
cats(a, ["PCHIP", "Local 2", "Local 4"])
legend(a)
a = pan(
    3,
    "Control with a known smooth minimum",
    "Missing half-width (Å⁻¹)",
    "Worst root error (mK)",
)
d = D("bowl")
for i, k in enumerate(["pchip", "local2", "local4"]):
    r = d[d.method == k].groupby("half").error.apply(lambda x: max(abs(x)))
    plot(r.index, r, ["PCHIP", "Local 2", "Local 4"][i], i, ["o-", "s--", "^-."][i])
legend(a)
end(
    "A uses a root-linearization diagnostic with recomputed peak centers. B reduces the perturbation to 92 percent for the uniform-temperature check. C compares independent errors with a common standardized energy error. D tests a known quartic bowl. Its recovery does not validate that bowl for the tabulated SVP spectrum."
)
h.index()
