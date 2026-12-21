"""Physical Review B. Temperature brackets are sampling intervals only."""

from phase4_core import *
from charts import Gallery, colors, marks, legend, zero

root = Path(os.getenv("P4_TABLES", S)) / "physics/phase4"
out = Path(os.getenv("P4_ART", root))
names = ["Spline", "Chebyshev", "RBF"]


class Plot(Gallery):
    def D(self, n):
        p = root / "results" / (n + ".csv")
        self.sources[n] = sha(p)
        return read(p)


g = Plot(out, "PHYS-P4")
g.start(1, "Where do the learned scores peak as pressure changes?")
allp = g.D("paired").query("P!=250 and grid=='reported'")
bt = g.D("target_brackets").query("P!=250 and grid=='reported' and source=='raw'")
paths = g.D("paths").query("P!=250")
for j, k in enumerate(FAMILIES):
    z = allp[allp.method == k]
    a = z[z.selected == 1]
    hits = a[a.inside == True]
    miss = paths[(paths.method == k) & paths.peak.isna()]
    ax = g.panel(
        j,
        f"{names[j]}    {len(hits)} of {len(a)} in bracket",
        "Pressure (atm)",
        "Temperature (K)",
    )
    for key in ("lo", "hi"):
        g.draw(bt.P / 100, bt[key] / 100, key, 4, "_", ms=5, alpha=0.66)
    ax.vlines(bt.P / 100, bt.lo / 100, bt.hi / 100, colors="#839ca9", lw=2.4)
    g.draw(bt.P / 100, bt.root, "Target", 0, "-", lw=1.25)
    sec = z[z.selected == 0]
    g.draw(sec.P / 100, sec.peak / 100, "Secondary", 4, "+", ms=4.5, alpha=0.7)
    g.draw(
        a.P / 100, a.peak / 100, "Selected", 1, marks[j], ms=4.7, mec="white", mew=0.38
    )
    g.draw(
        hits.P / 100,
        hits.peak / 100,
        "In bracket",
        2,
        "o",
        mfc="none",
        mew=1.15,
        ms=8.5,
    )
    if len(miss):
        g.draw(miss.P / 100, miss.P * 0 + 0.205, "Absent", 4, "x", ms=5)
    ax.set(
        xlim=(-0.7, 20.8),
        ylim=(0.145, 1.165),
        xticks=[0.1, 5, 10, 15, 20],
        yticks=[0.205, 0.3, 0.5, 0.7, 0.9, 1.1],
    )
    ax.set_yticklabels(["n/a", "0.3", "0.5", "0.7", "0.9", "1.1"])
    ax.set_xticklabels(["0.1", "5", "10", "15", "20"])
ax = g.panel(
    3, "Signed errors of selected peaks", "Pressure (atm)", "Peak − target (mK)"
)
zero(ax)
for j, k in enumerate(FAMILIES):
    a = allp[(allp.method == k) & (allp.selected == 1)]
    g.draw(
        a.P / 100,
        a.error_mK,
        names[j],
        j,
        marks[j],
        ms=[6.3, 4.7, 3.4][j],
        fillstyle="none",
        mew=1.05,
    )
ax.set(xlim=(-0.7, 20.8), ylim=(-380, 620), xticks=[0.1, 5, 10, 15, 20])
ax.set_xticklabels(["0.1", "5", "10", "15", "20"])
legend(ax, 3, "upper center")
g.finish(
    "A–C show the largest eligible fitted score peak in orange, other strict maxima as plus signs and missing peaks as crosses at n/a. Rings mark inclusive hits. Grey bars span adjacent target height-ratio samples around one. The line joins ratio interpolants for moving spectra in aligned 15.625 mK bins. D shows the signed difference in temperature. The 21 pressures exclude the fine reference. Symbols can coincide."
)

g.start(2, "Peak exchange in target and reconstructed spectra")
f = g.D("fine_forward")
w = g.D("windows")
ax = g.panel(
    0, "At 2.50 atm, the forward peaks lag", "Temperature (K)", "High / low peak height"
)
z = f[(f.t >= 62) & (f.t <= 80)]
t = z[z.method == "rbf"]
ax.axhline(1, color="#8295a4", lw=1, ls=":")
g.draw(t.t / 100, t.target_ratio, "Target", 4, "-", lw=2.1)
for i, k in enumerate(FAMILIES):
    t = z[z.method == k]
    g.draw(t.t / 100, t.forward_ratio, names[i], i, marks[i] + "-", lw=1.2, ms=3.4)
ax.set_ylim(0, 3.35)
legend(ax, 2, "upper left")
ax = g.panel(1, "Widths on the frozen spectra", "Pressure (atm)", "Crossing (K)")
for j, (v, k) in enumerate(zip([2, 4, 16], [3, 0, 2])):
    z = w[(w.kind == "sliding") & (w.k == v)]
    g.draw(
        z.P / 100,
        z.root,
        ["7.8125", "15.625", "62.5"][j] + " mK",
        k,
        marks[j] + "-",
        ms=3,
        lw=1.2,
    )
z = w[(w.kind == "aligned") & (w.phase == 0)]
g.draw(z.P / 100, z.root, "Aligned 15.625", 1, "x--", ms=4, lw=0.85)
ax.set_ylim(0.49, 0.8)
legend(ax, 1, "upper right")
ax = g.panel(2, "Shifting the fixed grid", "Pressure (atm)", "Fixed − sliding (mK)")
zero(ax)
ref = w[(w.kind == "sliding") & (w.k == 4)].set_index("P").root
for j, a in enumerate([0, 0.25, 0.5, 0.75]):
    z = w[(w.kind == "aligned") & (w.phase == a)].set_index("P")
    g.draw(
        z.index / 100,
        (z.root - ref) * 1e3,
        ["0", "¼", "½", "¾"][j] + " bin",
        j,
        marks[j] + "-",
        lw=1,
        ms=3.1,
    )
ax.set_ylim(-48, 54)
legend(ax, 4, "upper center")
ax = g.panel(
    3,
    "Reversals along the pressure grid",
    "Upper pressure of adjacent pair (atm)",
    "Successive change (mK)",
)
zero(ax)
for j, k in enumerate(["aligned", "sliding", "pchip"]):
    z = w[(w.kind == k) & (w.k == 4) & (w.phase.fillna(0) == 0)]
    g.draw(
        z.P.iloc[1:] / 100,
        np.diff(z.root) * 1e3,
        ["Aligned", "Sliding", "PCHIP"][j],
        [1, 0, 3][j],
        marks[j] + "-",
        ms=3.3,
        lw=1.1,
    )
ax.set_ylim(-39, 34)
legend(ax, 3, "upper center")
g.finish(
    "A uses the highest [7,10) K density divided by the maximum below 7 K in moving aligned target and forward bins at 2.50 atm. B–D use the 0.35 K dispersion and whole windows within [0,5] and [7,10] K. B shows sliding widths and the zero-origin aligned grid. C gives fixed-grid shifts with left edges (j + phase) times 15.625 mK. D compares adjacent-pressure increments for that width with zero origin and two sliding interpolants. The dashed horizontal line at zero or one is a reference."
)

g.start(3, "Population and peak geometry are separate controls")
a = g.D("anchor_controls")
b = g.D("sector_check")
c = g.D("paired_fixed").query("P!=250")
ax = g.panel(
    0, "A population share is an integral", "Temperature (K)", "Sector share (%)"
)
z = b[b.t.between(42, 130)]
g.draw(z.t / 100, 100 * z.high_fraction, "Above 0.95", 0, "-")
g.draw(z.t / 100, 100 * (1 - z.high_fraction), "Below 0.95", 1, "--")
ax.set_ylim(-3, 124)
legend(ax, 2, "upper right")
for j, title, ykey, ylab in [
    (1, "Fix the sector weights and retrain", "relative", "Score / accepted maximum"),
    (2, "Peak heights with fixed weights", "ratio", "Target high / low height"),
]:
    ax = g.panel(j, title, "Temperature (K)", ylab)
    for i, (key, label) in enumerate(
        [("fixed_060", "0.60 K"), ("fixed_070", "0.70 K"), ("fixed_080", "0.80 K")]
    ):
        z = a[(a.case == key) & a.t.between(30, 110)]
        g.draw(z.t / 100, z[ykey], label, i, ["-", "--", "-."][i], lw=1.65)
        if j == 1:
            ix = z.relative.idxmax()
            g.draw(
                [z.loc[ix, "t"] / 100],
                [z.loc[ix, "relative"]],
                "_peak " + label,
                i,
                marks[i],
                ms=4,
            )
    if j == 2:
        ax.set_yscale("log")
        ax.set_ylim(0.064, 11)
        ax.axhline(1, ls=":", color=colors[4], lw=1)
    else:
        ax.set_ylim(0, 1.22)
    legend(ax, 3, "upper center")
ax = g.panel(
    3,
    "Fixed functionals on the target",
    "Pressure (atm)",
    "Peak − target crossing (mK)",
)
zero(ax)
for i, (k, label) in enumerate(
    [("Shannon", "Shannon"), ("Renyi2", "Rényi 2"), ("minEntropy", "Min-entropy")]
):
    z = c[c.method == k]
    g.draw(z.P / 100, z.error_mK, label, i, marks[i], ms=4)
ax.set_ylim(-56, 300)
legend(ax, 3, "upper center")
g.finish(
    "A shows integrated sector occupation at the 0.95 inverse angstrom split at 2.50 atm. B and C use the supplied 2.50 atm population interventions with separate RBF retraining at each anchor. Lines break at rejected scores. Symbols show selected maxima. D compares fixed target statistics on the 21 coarse paths with the same moving-bin crossing. Min-entropy and the crossing use the same highest bins."
)
g.index()
