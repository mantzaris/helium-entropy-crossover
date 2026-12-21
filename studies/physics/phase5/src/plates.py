"""Offline vector composites. All numeric marks are exported with their sources."""

import os, hashlib, json
from pathlib import Path

os.environ["SOURCE_DATE_EPOCH"] = "1797638400"
import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle

base = Path(__file__).resolve().parents[1]
out = Path(os.getenv("P5_ART", base))
data = Path(os.getenv("P5_TABLES", base / "results"))
(out / "results").mkdir(parents=True, exist_ok=True)
ink = "#14334a"
blue = "#126494"
teal = "#007765"
rust = "#bd4824"
purple = "#714595"
gray = "#587181"
labels = ["#165f8b", "#c14b22", "#047764", "#734696", "#49616d"]
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.3,
        "axes.titlesize": 9.35,
        "axes.titleweight": "bold",
        "axes.titlepad": 7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#92a8b4",
        "axes.labelcolor": ink,
        "axes.labelsize": 8.2,
        "axes.labelpad": 3.0,
        "text.color": ink,
        "xtick.color": "#354e5e",
        "ytick.color": "#354e5e",
        "axes.grid": True,
        "grid.color": "#dce6eb",
        "grid.linewidth": 0.48,
        "axes.axisbelow": True,
        "xtick.labelsize": 7.7,
        "ytick.labelsize": 7.7,
        "legend.frameon": True,
        "legend.framealpha": 0.93,
        "legend.edgecolor": "none",
        "legend.fontsize": 7.2,
        "legend.handlelength": 1.75,
        "legend.labelspacing": 0.23,
        "legend.columnspacing": 0.95,
        "legend.borderpad": 0.3,
        "pdf.fonttype": 42,
        "lines.linewidth": 1.6,
        "lines.markersize": 3.2,
        "axes.formatter.useoffset": False,
    }
)
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
gallery = []


def start(k, title):
    global fig, axs, code, points, src, header
    code = f"PHYS-P5-F{k:02d}"
    points = []
    src = {}
    header = title
    fig, axs = plt.subplots(2, 2, figsize=(7.55, 5.23), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.075, h_pad=0.075, wspace=0.04, hspace=0.068)
    fig.suptitle(title, fontsize=12.4, fontweight="bold", ha="left", x=0.017, color=ink)


def read(k):
    f = data / (k + ".csv")
    src[k] = sha(f)
    return pd.read_csv(f)


def panel(k, title, x, y):
    global ax, panel_id
    ax = axs.flat[k]
    panel_id = "ABCD"[k]
    ax.set_title(panel_id + "    " + title, loc="left")
    ax.set(xlabel=x, ylabel=y)
    ax.tick_params(length=3, width=0.65)
    return ax


def keep(x, y, name, **extra):
    x, y = np.atleast_1d(x), np.atleast_1d(y)
    assert len(x) == len(y)
    for i, (a, b) in enumerate(zip(x, y)):
        record = dict(
            panel=panel_id,
            series=name,
            x=a,
            y=b,
            x_label=ax.get_xlabel(),
            y_label=ax.get_ylabel(),
        )
        for k, v in extra.items():
            record[k] = np.atleast_1d(v)[i]
        points.append(record)


def plot(x, y, name, color=blue, style="-", **kw):
    keep(x, y, name)
    ax.plot(x, y, style, color=color, label=name, **kw)


def base0():
    ax.axhline(0, color="#597481", lw=0.8, zorder=1)


def legend(loc="best", n=1, **kw):
    ax.legend(loc=loc, ncols=n, **kw)


def end(caption):
    d = out / "figures" / code
    d.mkdir(parents=True, exist_ok=True)
    for ext in ["pdf", "png"]:
        fig.savefig(d / (code + "." + ext), dpi=360, metadata={"Title": header})
    plt.close(fig)
    pd.DataFrame(points).to_csv(d / "points.csv", index=False, float_format="%.15g")
    meta = dict(
        figure=code,
        title=header,
        caption=caption,
        inputs=src,
        dpi=360,
        hashes={
            p.name: sha(p)
            for p in [d / "points.csv", d / (code + ".pdf"), d / (code + ".png")]
        },
    )
    (d / "metadata.json").write_text(json.dumps(meta, sort_keys=True, indent=2) + "\n")
    gallery.append(
        dict(
            figure=code,
            title=header,
            caption=caption,
            points=len(points),
            inputs=" ".join(src),
        )
    )


q = r"Wave number $q$ ($\mathrm{\AA}^{-1}$)"
blur = "Gaussian RMS width (mK)"
dy = r"$T_{+}-T_{-}$ (mK)"
start(1, "Where the composite agrees with neutron energies")
a = read("energy_groups")
z = read("energy_residuals")
f = read("flanks")
panel(0, "Roton minimum", q, "Energy above 741.8 μeV (μeV)")
b = a[a.q.between(1.86, 1.98)]
keep(b.q, b.contrast_ueV, "Grouped observations", yerr=b.marginal_ueV)
ax.errorbar(
    b.q,
    b.contrast_ueV,
    yerr=b.marginal_ueV,
    fmt="o",
    ms=3.6,
    color=blue,
    lw=1,
    capsize=2,
    label="Grouped observations",
)
plot(b.q, b.smooth_ueV, "Smooth refit", rust, "--")
ax.xaxis.set_major_locator(MaxNLocator(5))
legend("upper center")
panel(1, "Residuals on all 1,010 observed knots", q, "Residual / listed energy error")
ax.axhspan(-1, 1, color="#e6f1ee", zorder=0)
plot(z.q, z.smooth, "Smooth refit", rust, ".", ms=1.75, alpha=0.82)
plot(z.q, z.native, "Composite", blue, ".", ms=2.6)
ax.text(1.15, -2.28, "880 identical entries", ha="center", fontsize=7.8)
ax.annotate(
    "−5.20",
    (2.112, -5.2),
    xytext=(1.53, -4.95),
    arrowprops={"arrowstyle": "->", "color": ink, "lw": 0.8},
)
ax.set_ylim(-5.7, 2.7)
legend("lower left", 1, markerscale=2)
panel(2, "Outer mismatch begins at 2.100 Å⁻¹", q, "Residual / listed energy error")
b = z[z.q.between(2.074, 2.163)]
ax.axhspan(-1, 1, color="#e6f1ee")
plot(b.q, b.native, "Composite", blue, "o-", lw=1.1, ms=2.9)
plot(b.q, b.smooth, "Smooth refit", rust, "s--", lw=1.0, ms=2.5)
ax.set_ylim(-6.5, 2.8)
legend("lower center", 2)
panel(3, "Changes between two predictions", q, "Energy difference (mK)")
for name, lab, color, ls in [
    ("original", "Original", rust, "-"),
    ("D1", "D = 1", blue, "--"),
    ("uniform", "Earlier 1 ppm", teal, "-."),
]:
    b = f[(f.pair == name) & (f.rms_q == 0) & f.q.between(1.79, 2.06)]
    plot(b.q, b.energy_delta_mK, lab, color, ls, lw=1.35)
base0()
ax.set_ylim(-21, 17)
legend("lower center", 3, fontsize=6.7)
end(
    "The first panel groups energies in 0.010 inverse angstrom bins relative to the calibration gap. Whiskers show mean marginal scales without an independence reduction. The other panels retain the original momenta. The composite and neutron column share a source."
)

start(2, "Calorimetry tests absolute fit and pairwise agreement separately")
d = read("thermal_observations")
a = read("thermal_reference")
g = read("benchmark_thermal")
s = read("series_offsets")
t = "Temperature (K)"
panel(0, "Residuals by calorimeter series", t, "Prediction / reading − 1 (%)")
base0()
for k, lab, col, m in [
    (2, "Greywall", blue, "o"),
    (4, "Phillips", rust, "^"),
    (3, "Wiebes", purple, "s"),
]:
    b = d[d.key == k]
    plot(b["T"], b.native_pct, lab, col, m, ms=3.5)
ax.set_ylim(-6.35, 0.5)
legend("lower center", 3)
panel(1, "Two other reference curves", t, "Prediction / curve − 1 (%)")
plot(a["T"], a.fit_pct, "Corrected fit", blue)
plot(a["T"], a.shared_calc_pct, "Shared calculation", teal, "--")
base0()
ax.set_ylim(-2.75, 1.25)
legend("lower left")
panel(2, "The anchor is imposed at 0.85 K", t, r"Signed $C_{+}/C_{-}-1$ (ppm)")
for name, lab, color, ls in [
    ("original", "Original", rust, "-"),
    ("D1", "D = 1", blue, "--"),
    ("uniform", "Earlier 1 ppm", teal, "-."),
]:
    b = g[g.pair == name]
    plot(b["T"], b.signed_ppm, lab, color, ls)
base0()
ax.set_ylim(-73, 8)
legend("lower left")
panel(
    3,
    "Compatibility of all thermal triples",
    "Allowed thermometer shift (mK)",
    "Log-convexity defect (%)",
)
s1 = s.groupby("radius").log_defect.min()
s2 = (
    s[(s.Greywall == s.Phillips) & (s.Wiebes == s.Phillips)]
    .groupby("radius")
    .log_defect.min()
)
for b, lab, c, ls in [
    (s2, "Common offset", blue, "s--"),
    (s1, "One per series", rust, "o-"),
]:
    plot(b.index, b.cummin() * 100, lab, c, ls)
ax.axhspan(0, 1.42, color="#f9ece5", zorder=0)
ax.set_ylim(-1.47, 1.42)
ax.text(1.65, 0.37, "Incompatible", color=rust, fontsize=7.7)
base0()
legend("lower left")
end(
    "Residuals are for the original composite. Saturation contributions are estimated before comparing 66 adopted values. Panel D profiles all series offsets on the 0.5 mK grid. A positive defect precludes any static positive spectrum under the nominal pointwise allowances. Passing this necessary test does not demonstrate a fit."
)

start(3, "How much sharp separation fits inside the two allowances?")
d = read("allowances")
f = read("achieved_frontier")
z = read("continuous_verified")
cm = LinearSegmentedColormap.from_list(
    "map", ["#e4f2f1", "#8dc5c1", "#2a8891", "#134c71"]
)
for j, (name, title, x, y) in enumerate(
    [
        ("native", "Original catalogue", [1, 6, 6.5, 7, 8, 9], [1, 4, 4.5, 5, 5.5]),
        ("smooth", "Smooth catalogue", [1, 2.5, 3, 3.5, 4, 4.5], [1, 5, 5.5, 6, 7]),
    ]
):
    if j == 0:
        x = [1, 5, 6, 7, 8, 9]
    panel(j, title + " at 100 ppm", "Dispersion allowance", "Calorimetry allowance")
    v = d[(d.model == "common") & (d.family == name) & (d.ppm_limit == 100)]
    ax.grid(False)
    for i, a in enumerate(x):
        for r, b in enumerate(y):
            c = v[(v.E_limit == a) & (v.C_limit == b)].iloc[0]
            val = c.S0 if c.distinct_pairs else np.nan
            keep(
                a,
                b,
                "Sharp range",
                value_mK=val,
                n_unique=c.distinct_spectra,
                n_pairs=c.distinct_pairs,
            )
            fc = "#edf0f2" if not np.isfinite(val) else cm(val / 23.0)
            label = (
                ("×" if not c.distinct_spectra else "–")
                if not np.isfinite(val)
                else f"{val:.1f}"
            )
            ax.add_patch(
                Rectangle(
                    (i - 0.5, r - 0.5), 1, 1, facecolor=fc, edgecolor="white", lw=1.8
                )
            )
            ax.text(
                i,
                r,
                label,
                color="white" if val > 12 else ink,
                ha="center",
                va="center",
                fontsize=8.2,
            )
    ax.set(
        xticks=np.arange(len(x)),
        xticklabels=x,
        yticks=np.arange(len(y)),
        yticklabels=y,
        xlim=(-0.5, len(x) - 0.5),
        ylim=(-0.5, len(y) - 0.5),
    )
    ax.spines[["left", "bottom"]].set_visible(False)
panel(
    2, "Achieved tradeoffs at 100 ppm", "Dispersion allowance", "Calorimetry allowance"
)
for o, l, c, m in [
    ("5", "≥5 mK", blue, "o"),
    ("20", "≥20 mK", rust, "s"),
    ("R", "Reversal", teal, "^"),
]:
    a = f[(f.pool == "all") & (f.limit == 100) & (f.target == o)].sort_values("E")
    plot(a.E, a.C, l, c, m + "-", drawstyle="steps-post", ms=3.0, lw=1.0)
ax.set_ylim(4.32, 6.45)
legend("upper right", 1)
panel(3, "Achieved range at 1 ppm", "Gaussian RMS width (mK)", "Separation (mK)")
for name, x, lab, c, m in [
    ("native", 8, "Original", blue, "o-"),
    ("smooth", 4, "Smooth refit", rust, "s--"),
    ("shell", 3.5, "Curvature cap", teal, "^-"),
]:
    b = z[
        (z.family == name) & (z.Elim == x) & (z.budget == 1) & (z.objective != "R")
    ].copy()
    b["ord"] = b.objective.str[1:].astype(int)
    b = b.sort_values("ord")
    plot(b.ord, b.value, lab, c, m)
legend("upper right")
ax.set_xticks([0, 5, 20, 35, 50])
end(
    "Each tile reports the largest sharp separation in mK among distinct spectra. A cross means no spectrum and a dash means no eligible distinct pair. Tile spacings are categorical. The step curves are sufficient allowances among evaluated examples. Panel D shows multistart lower bounds for different pairs at each resolution, with 51 sampled temperatures."
)

start(4, "The reversal belongs to a fixed pair and a specified response")
d = read("profiles")
r = read("contacts")
c = read("sensitivity")
panel(0, "Compensated family", blur, dy)
for name, lab, color, ls in [
    ("original", "Original", rust, "-"),
    ("D4", "D = 4", purple, ":"),
    ("D2", "D = 2", teal, "-."),
    ("D1", "D = 1", blue, "--"),
]:
    b = d[(d.pair == name) & (d.sigma <= 55)]
    plot(b.sigma, b.d_mK, lab, color, ls)
base0()
legend("upper right")
panel(1, "Before and after the sign change", blur, dy)
for name, lab, color, ls in [
    ("original", "Original", rust, "o-"),
    ("D1", "D = 1", blue, "s--"),
]:
    b = d[(d.pair == name) & d.sigma.between(25, 32.5)]
    plot(b.sigma, b.d_mK, lab, color, ls)
    item = r[r.pair == name].iloc[0]
    keep([item.location], [0], lab + " contact", xerr=item.halfwidth)
    ax.errorbar(
        item.location,
        0,
        xerr=item.halfwidth,
        fmt="o",
        color=color,
        ms=4.2,
        mec="white",
        mew=0.6,
        zorder=6,
    )
base0()
ax.set_ylim(-1.7, 1.6)
legend("upper right")
panel(2, "Two one-ppm constructions", blur, dy)
for name, lab, col, ls in [
    ("uniform", "Earlier 14.626 mK", blue, "-"),
    ("native_one", "New 16.634 mK", purple, "--"),
]:
    b = d[d.pair == name]
    plot(b.sigma, b.d_mK, lab, col, ls)
base0()
ax.set_ylim(-2.2, 17.8)
legend("upper right")
ax.annotate(
    "72.930 mK",
    (72.9296, 0),
    xytext=(48, 5.0),
    arrowprops=dict(arrowstyle="->", lw=0.8, color=ink),
    fontsize=7.5,
)
panel(3, "A smooth refit moves the reversal", blur, dy)
for name, lab, col, ls in [
    ("original", "Original", rust, "-"),
    ("refit_original", "Refit, same amplitude", teal, "--"),
]:
    b = d[d.pair == name]
    plot(b.sigma, b.d_mK, lab, col, ls)
    s = r[r.pair == name].iloc[0].location
    ax.axvline(s, color=col, ls=":", lw=0.95)
    keep(s, 0, lab + " contact")
base0()
legend("upper right")
ax.set_ylim(-8, 34)
end(
    "All windows have full width 15.625 mK. Each trace uses the same signed pair across resolutions. Contact brackets in B are narrower than the markers. In C both curves remain positive at 50 mK. The smooth refit in D was constructed without a crossover objective."
)

start(5, "A reversal persists under a local curvature restriction")
a = read("flanks")
b = read("robust_profile")
r = read("robust_contact")
k = read("crossed")
z = read("tube")
h = read("shifts")
sig = sorted(r.sigma.unique())[1]
panel(0, "A common minimum, different flanks", q, "Energy difference (mK)")
for s, lab, col, ls in [
    (0, "Point evaluation", blue, "-"),
    (0.01, "0.010 Å⁻¹ RMS", rust, "--"),
]:
    f = a[(a.pair == "robust") & (a.rms_q == s)]
    plot(f.q, f.energy_delta_mK, lab, col, ls)
ax.axvline(1.918, color=gray, ls=":", lw=0.9)
base0()
ax.set(xlim=(1.77, 2.07), ylim=(-0.24, 0.18))
legend("lower center", 2)
panel(1, "One pair across all resolutions", blur, dy)
keep(b.sigma, b.d_mK, "Joint mixture", yerr=b.uncertainty_mK)
ax.errorbar(b.sigma, b.d_mK, yerr=b.uncertainty_mK, fmt="o-", color=blue, ms=2.8)
base0()
ax.axvline(sig, ls=":", lw=0.95, color=rust)
ax.annotate(
    f"{sig:.3f} mK",
    (sig, 0),
    xytext=(34, 0.115),
    arrowprops={"arrowstyle": "->", "color": rust, "lw": 0.9},
    color=rust,
)
ax.text(
    95, 0.209, "Numerical bars\nbelow symbol size", ha="right", va="top", fontsize=7.5
)
ax.set_ylim(-0.125, 0.278)
panel(2, "Width and response stress test", "Full window width (mK)", dy)
for resp, lab, col, style in [
    ("sharp", "Sharp", blue, "o-"),
    ("Gaussian", "Gaussian", rust, "s--"),
    ("logistic", "Logistic", teal, "^:"),
]:
    sub = k[
        (k.kernel == ("Gaussian" if resp == "sharp" else resp))
        & k["shape"].isin(["linear", "pchip", "cubic"])
    ]
    key = "d0" if resp == "sharp" else "d50"
    group = sub.groupby("width")[key]
    x = group.mean().index * 15.625
    keep(x, group.mean(), lab, ymin=group.min().values, ymax=group.max().values)
    ax.fill_between(x, group.min(), group.max(), alpha=0.18, color=col)
    ax.plot(x, group.mean(), style, color=col, label=lab)
ax.set_xticks([7.8125, 15.625, 31.25], ["7.813", "15.625", "31.250"])
base0()
ax.set_ylim(-0.24, 0.40)
legend("lower center", 3)
panel(3, "Sharp spread under the cap", "Sharp separation (mK)", "")
ax.set(
    yticks=[0, 1, 2],
    yticklabels=["Mixture", "Achieved", "Enclosure"],
    ylim=(-0.7, 2.65),
    xlim=(0, 1.14),
)
g = z[z.bits == 20]
for j, (lab, v, col) in enumerate(
    [
        ("Mixture", b.d_mK.iloc[0], teal),
        ("Best pair", h[h.pair == "shell_one"].d0.iloc[0], blue),
        ("Enclosure", (max(g["T"]) - min(g["T"])) * 1e3, gray),
    ]
):
    keep(v, j, lab)
    ax.barh(j, v, height=0.48, color=col, alpha=0.91)
    ax.text(v + 0.02, j, f"{v:.3f}", ha="left", va="center", fontsize=8)
ax.grid(axis="y", visible=False)
ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
end(
    "The mixture is fixed before crossing the width, kernel and interpolation choices. Its sharp ordering reverses in all 18 combinations. Panel C shows means and ranges over three representations at 0 and 50 mK RMS. The enclosure applies to the entire specified linear-chord curvature family, before applying heat or dispersion cuts."
)

start(6, "Which neutron measurement can separate the alternatives?")
d = read("probe_curves")
f = read("contrast_design")
g = read("probe_scan")
s = read("probe_contrast")
panel(0, "One additional energy at 1 ppm", q, "Remaining sharp spread (mK)")
for tol, col, ls in [(0.2, blue, "-"), (1, rust, "--"), (3, teal, ":")]:
    b = d[(d.precision == tol) & (d.width == 0.01) & d.q.between(1.79, 2.05)]
    plot(b.q, b.remaining, f"{tol:g} mK", col, ls, lw=1.2)
ax.set_ylim(4, 16.8)
legend("lower center", 3)
panel(
    1,
    "A contrast cancels the energy origin",
    r"Momentum RMS ($\mathrm{\AA}^{-1}$)",
    "Best remaining spread (mK)",
)
for tol, col in [(0.2, blue), (1, rust)]:
    v = g[
        (g.ppm == 1)
        & (g.Elim == 8)
        & (g.pair_tolerance_mK == tol)
        & (g.objective == "sharp")
    ]
    y = f[
        (f.ppm == 1)
        & (f.family == "native")
        & (f.threshold == tol)
        & (f.quantity == "sharp")
    ]
    plot(v.rms_q, v.remaining, f"Point, {tol:g}", col, "o-")
    plot(y.rms_q, y.after, f"Contrast, {tol:g}", col, "s--")
ax.set_xticks([0, 0.005, 0.01, 0.015, 0.02])
ax.set_ylim(0, 17.8)
legend("upper left", 2)
panel(
    2,
    "Signal in a three-point contrast",
    r"Momentum RMS ($\mathrm{\AA}^{-1}$)",
    "Absolute contrast (μeV)",
)
for name, lab, col, ls in [
    ("original", "Original", rust, "o-"),
    ("D1", "D = 1", blue, "s--"),
    ("uniform", "Earlier 1 ppm", purple, "^:"),
    ("robust", "Mixture", teal, "D-."),
]:
    a = s[s.pair == name]
    plot(a.rms_q, abs(a.contrast_ueV), lab, col, ls)
ax.set_yscale("log")
ax.set_ylim(0.004, 3.8)
ax.set_xticks([0, 0.005, 0.01, 0.015, 0.02])
legend("center right", 2, fontsize=6.8)
panel(
    3,
    "Precision limits the value of the scan",
    "Pair discrimination threshold (mK)",
    "Remaining sharp spread (mK)",
)
for wid, col, ls in [(0, blue, "o-"), (0.01, teal, "s--"), (0.02, rust, "^:")]:
    a = f[
        (f.family == "native")
        & (f.ppm == 1)
        & (f.quantity == "sharp")
        & (f.rms_q == wid)
    ]
    plot(a.threshold, a.after, f"{wid:.3f} Å⁻¹", col, ls)
ax.set_xscale("log")
ax.set_xticks([0.2, 1, 3, 10], ["0.2", "1", "3", "10"])
ax.set_ylim(0, 18)
legend("lower right")
end(
    "The original distinct catalogue is screened at one sampled ppm within the common 8 by 5 allowance. A point measures energy, while the contrast is the mean of symmetric flanks minus the gap. The threshold in B is in mK on the final scalar, so costs differ. Panel C optimizes the offset separately for each named example."
)
pd.DataFrame(gallery).to_csv(out / "results/PHYS-P5_figures.csv", index=False)
print("Figures", len(gallery), "coordinates", sum(v["points"] for v in gallery))
