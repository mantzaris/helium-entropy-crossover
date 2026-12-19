"""Regenerate the figures from derived tables only. Run with PYTHONPATH=src."""

from pathlib import Path
import hashlib, itertools, json, sys, os
import numpy as np, pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import MaxNLocator, FuncFormatter
from functools import lru_cache
from helium_entropy.sources import RES, write, sha
from captions import META, PUBLIC_IDS
from scipy.special import zeta
from datetime import datetime, timezone

os.environ["SOURCE_DATE_EPOCH"] = "1797638400"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.3,
        "axes.titlesize": 9.4,
        "axes.labelsize": 9.1,
        "axes.titleweight": "bold",
        "axes.titlepad": 7,
        "axes.titlelocation": "left",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#9cabb8",
        "axes.linewidth": 0.6,
        "axes.labelcolor": "#263847",
        "text.color": "#163245",
        "xtick.color": "#3b505e",
        "ytick.color": "#3b505e",
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "lines.linewidth": 1.35,
        "legend.fontsize": 7.85,
        "legend.framealpha": 0.86,
        "legend.edgecolor": "none",
        "legend.handlelength": 1.55,
        "legend.labelspacing": 0.25,
        "legend.borderpad": 0.18,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": True,
        "mathtext.fontset": "dejavusans",
        "savefig.dpi": 300,
    }
)
B, O, G, V, K, Y, R = (
    "#0072B2",
    "#D55E00",
    "#008261",
    "#7B4EA3",
    "#233C50",
    "#B08000",
    "#B94A66",
)
C = [B, G, O, V, K, Y, R]
styles = ["-", "--", "-.", ":"]
W = [2, 4, 16]
T = "Temperature (K)"
E = "Energy / $k_B$ (K)"
P = "Pressure (atm)"
U = "Width (mK)"
A = "Peak temperature (K)"
TV = "TV (%)"


def unit(a):
    a = np.array(a, float)
    return (a - np.nanmin(a)) / np.ptp(a[np.isfinite(a)])


@lru_cache(None)
def cached(n):
    return pd.read_csv(RES / (n + ".csv"))


def D(n):
    sources.add(n)
    return cached(n).copy()


def rec(label, x, y, value=None):
    x, y = np.broadcast_arrays(x, y)
    f = dict(panel=pid, series=label, x=x.ravel(), y=y.ravel())
    if value is not None:
        f["value"] = np.broadcast_to(value, x.shape).ravel()
    frames.append(pd.DataFrame(f))


def line(x, y, l, c=K, ls="-", m=None, **kw):
    rec(l, x, y)
    return ax.plot(x, y, color=c, label=l, ls=ls, marker=m, markersize=3.6, **kw)[0]


def dots(x, y, l, c=K, m="o", s=18, **kw):
    rec(l, x, y)
    return ax.scatter(
        x, y, s=s, c=c, label=l, marker=m, zorder=4, linewidths=0.75, **kw
    )


def bars(x, y, l, c=K, w=0.68):
    rec(l, x, y)
    return ax.bar(x, y, label=l, color=c, width=w, zorder=2)


def h(y=0, c="#748793", ls=":"):
    ax.axhline(y, color=c, lw=0.9, ls=ls, zorder=1)
    rec("Horizontal guide", np.nan, y)


def v(x, c="#748793", ls=":"):
    ax.axvline(x, color=c, lw=1, ls=ls, zorder=1)
    rec("Vertical guide", x, np.nan)


def lab(title, x=T, y="", log=False):
    ax.set_title(f"({pid[-1]})  " + title)
    ax.set(xlabel=x, ylabel=y)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dce4e8", lw=0.55)
    if log:
        ax.set_yscale("log")


def leg(pos="best", nc=1, **kw):
    ax.legend(loc=pos, ncol=nc, columnspacing=0.8, **kw)


def heat(x, y, z, name, cmap="viridis", div=False, bar=True):
    z = np.array(z, dtype=float)
    mx = max(abs(z[np.isfinite(z)]))
    rec(name, *np.meshgrid(x, y), z)
    ax.grid(False)
    im = ax.pcolormesh(
        x,
        y,
        z,
        shading="nearest",
        cmap=cmap,
        norm=TwoSlopeNorm(0, -mx, mx) if div else None,
        rasterized=z.size > 1000,
    )
    if bar:
        cc = fig.colorbar(im, ax=ax, pad=0.025, aspect=24)
        cc.ax.tick_params(labelsize=7.6)
    return im


def note(text, x=0.025, y=0.95, **kw):
    ax.text(x, y, text, transform=ax.transAxes, ha="left", va="top", fontsize=8.2, **kw)


def ref(w=4):
    return D("reference").query("width==@w").sort_values("t")


def ad(w=4, c="base"):
    return D("reference_paths").query("width==@w and change==@c").sort_values("t")


def profile(t, w=4):
    return D("profiles").query("width==@w and t==@t")


def ids(x, names, rot=0):
    ax.set_xticks(x, names, rotation=rot)


def pressures():
    return D("mechanisms").sort_values("P")


def nativemodels():
    return D("models").query("P==250").sort_values("t")


def stamp():
    v(0.7, K, "--")


def panel(k):
    if k == "disp":
        a = D("display_fit")
        lab("Dispersion and maxon split", "Wave number (Å⁻¹)", E)
        line(a.q, a.reference, "Reference fit", K)
        v(1.1, G, "--")
        x = [1.1, 1.925]
        dots(x, np.interp(x, a.q, a.reference), "Extrema", O)
        ax.text(0.42, 15.3, "Maxon", color=K)
        ax.text(1.64, 4.1, "Roton", color=K)
        ax.text(0.12, 24, "Low q", color=B, weight="bold")
        ax.text(1.34, 24, "High q", color=O, weight="bold")
        ax.set(xlim=(0, 3), ylim=(0, 29))
    elif k == "diff":
        a = D("node_error")
        lab("Agreement at all 121 nodes", "Wave number (Å⁻¹)", "Energy difference (K)")
        dots(a.q, a["diff"], "Viewer − archive", B, "o", 7)
        ax.set(ylim=(-1e-12, 1e-12))
        note("Maximum absolute difference = 0 K")
    elif k == "replay":
        lab("Recomputed TV and saved values", T, "TV (%)")
        for i, (name, d) in enumerate(D("legacy").groupby("method")):
            line(d["T"], d.tv_pct, name, C[i], styles[i])
            dots(d["T"][::9], d.saved_tv[::9], "_Saved", C[i], "o", 10)
        leg("best", nc=1)
    elif k == "availability":
        lab("Fit availability", T, "")
        for i, (name, d) in enumerate(D("legacy").groupby("method")):
            good = d.available
            dots(
                d["T"][~good],
                np.full(sum(~good), i),
                "Missing " + name,
                "#c34834",
                "x",
                25,
            )
            dots(d["T"][good], np.full(sum(good), i), name, B, "s", 5)
        d = d[d.common]
        dots(d["T"], np.full(len(d), 3), "common", G, "s", 10)
        ax.set_yticks(range(4), ["Spline 198", "Cheb. 200", "RBF 193", "All 192"])
        ax.set(ylim=(-0.6, 3.6))
    elif k in ["counts", "shares", "rho", "slope"]:
        d = ref()
        x = d["T"]
        if k == "counts":
            lab("Absolute excitation populations", T, "Count (m⁻³)", True)
            line(x, d.N * (1 - d.fr), "Low q", B)
            line(x, d.N * d.fr, "High q", O, "--")
            leg("lower right")
        if k == "shares":
            lab("High-momentum shares", T, "Fraction")
            line(x, d.fr, "Number", B)
            line(x, d.rr, "Normal density", O, "--")
            dots(
                [0.70, 0.70],
                [d.loc[d.t == 70, key].iloc[0] for key in ["fr", "rr"]],
                "0.70 K",
                K,
            )
            h(0.5)
            dots([0.538855, 1.050793], [0.5, 0.5], "Equal shares", K, "D", 14)
            leg("upper left", 1, fontsize=7.35, bbox_to_anchor=(0.47, 0.83))
            ax.set(ylim=(-0.055, 1.06))
        if k == "rho":
            lab("Integrated normal density", T, "Normal density (kg m⁻³)", True)
            line(x, d.rho, "One branch", K)
            note("0.03415 kg m⁻³\nat 0.70 K")
        if k == "slope":
            lab("Logarithmic slope", T, "d log ρₙ / d log T")
            for i, c in enumerate(["L1", "L2", "L3", "Lfit"]):
                line(
                    x,
                    d[c],
                    ["10 mK", "20 mK", "30 mK", "Quadratic"][i],
                    C[i],
                    styles[i],
                )
            leg("upper right")
            v(0.64, V)
        stamp()
        ax.set_xlim(0.35, 1.2)
    elif k in ["bins60", "bins70", "bins80", "detail"]:
        t = int(k[-2:]) if k != "detail" else 70
        d = profile(t)
        lab(
            "Sector mass at %.2f K" % (t / 100)
            if k != "detail"
            else "Competing maxima at 0.70 K",
            E if k != "detail" else "Offset from sector mode (mK)",
            "Bin mass (%)",
        )
        for nm, l, c in [("lo", "Low q", B), ("hi", "High q", O)]:
            x = d.left
            if k == "detail":
                x = 1000 * (x - x.loc[d[nm].idxmax()])
            line(
                x,
                100 * d[nm],
                l,
                c,
                "-" if nm == "lo" else "--",
                drawstyle="steps-post",
            )
        ax.set_xlim((0, 11) if k != "detail" else (-100, 100))
        if k != "detail":
            ax.set_ylim(-0.025, 1.65)
        leg("lower right" if k == "detail" else "upper center", 2)
    elif k in ["ratio", "winner"]:
        lab(
            "Sector-maximum competition"
            if k == "ratio"
            else "Location of the largest bin",
            T,
            "log(high maximum / low maximum)" if k == "ratio" else E,
        )
        for i, w in enumerate(W):
            d = ref(w)
            line(
                d["T"],
                d.logratio if k == "ratio" else d.winner_E,
                f"{1000 * w / 256:.2f} mK",
                C[i],
                styles[i],
            )
        if k == "ratio":
            h()
            ax.set(xlim=(0.58, 0.9), ylim=(-3.9, 3.7))
            v(0.7017808659)
        leg("lower right" if k == "ratio" else "center right")
    elif k == "legacy":
        lab("Archive scores and slope marker", T, "Score range scaled to [0, 1]")
        for i, (name, d) in enumerate(
            D("legacy").query("45<=t<=105").groupby("method")
        ):
            line(
                d["T"],
                unit(d.score),
                dict(bspline="Spline", chebyshev="Chebyshev", rbf="RBF")[name],
                C[i],
                styles[i],
            )
        v(0.64, V, "--")
        ax.text(0.647, 0.09, "$T_L$", color=V)
        leg("upper right")
    elif k in ["edge", "collapse"]:
        d = D("edge_fixture").query("phase==0 and theta==0 and h==.025")
        lab(
            "First-bin length in a sampled well"
            if k == "edge"
            else "Collapse across four grid spacings",
            "Width / (curvature × spacing²)",
            "Admitted length / spacing",
            True,
        )
        ax.set_xscale("log")
        if k == "edge":
            line(d.ratio, d.length, "Chord", G, "-", "o")
            line(d.ratio, d.smooth, "Smooth, slope ½", O, "--")
            use = d.ratio <= 1
            line(d.ratio[use], 2 * d.ratio[use], "Slope 1", K, ":")
        else:
            for i, (theta, p) in enumerate(
                D("edge_fixture").query("phase==0").groupby("theta")
            ):
                a = p[p.h == 0.025]
                line(a.ratio, a.prediction, f"θ = {theta:g}", C[i], styles[i])
                dots(
                    p.ratio,
                    p.length,
                    "_" + str(theta),
                    C[i],
                    ["o", "s", "^", "D"][i],
                    8,
                )
        leg("lower right")
    elif k == "prediction":
        a = D("resolution").query("phase==0 and kind=='linear'")
        lab("Switch estimates", U, "Sector switch (K)")
        for j, col in enumerate(["dom", "sampled", "dilute"]):
            line(
                a.width * 1000 / 256,
                a[col],
                ["Integral", "Sampled", "Smooth"][j],
                [K, G, O][j],
                styles[j],
                ["o", "s", "^"][j],
            )
        ax.set_xscale("log", base=2)
        ids(a.width * 1000 / 256, ["3.9", "7.8", "15.6", "31.3", "62.5"])
        leg("upper left")
    elif k == "phase":
        lab("Sampled forecast residuals", U, "Prediction − switch (mK)")
        for j, (name, d) in enumerate(D("resolution").groupby("kind")):
            dots(
                np.log2(d.width) + (j - 1) * 0.095,
                d.sampled_error * 1000,
                name,
                C[j],
                ["o", "x", "^"][j],
            )
        ids(range(5), ["3.9", "7.8", "15.6", "31.3", "62.5"])
        h()
        leg("best", nc=3)
    elif k in ["pairs", "weights"]:
        a = D("witness").query("support=='physical' and case==1")
        x = np.arange(1, 8)
        lab(
            "Seven required strict orders"
            if k == "pairs"
            else "Positive cancellation weights",
            "Pair index",
            "Bin mass (%)" if k == "pairs" else "Weight",
        )
        if k == "pairs":
            ax.vlines(x, a.pb * 100, a.pa * 100, color="#adbbc5", lw=2)
            dots(x, a.pa * 100, "Larger", B)
            dots(x, a.pb * 100, "Smaller", O, "x", 23)
            leg("upper right")
        else:
            bars(x, a.weight, "Weight", G)
            ax.set_yscale("log")
            ax.set_ylim(2e-4, 1.5)
            note("Exact residual = 0", 0.44, 0.99)
        ids(x, list(map(str, x)))
    elif k == "floors":
        d = (
            D("feasibility")
            .query("t==70 and feature=='F7' and support=='physical'")
            .iloc[0]
        )
        b = D("joint_packing").query("support=='physical'").union_floor.max()
        a = ad().query("t==70").raw_tv.iloc[0]
        lab("Bounds and achieved errors", "Physical support at 0.70 K", TV, True)
        y = np.array([d.floor1, b, d.moment_floor, a, d.achieved]) * 100
        bars(range(5), y, "TV", [B, B, V, G, K])
        ids(range(5), ["Pair", "Pack", "LP", "Refit", "Shan."])
        ax.set(ylim=(0.01, 8))
    elif k == "feasible":
        d = D("feasibility")
        lab("Order feasibility screen", T, "Feature / support")
        labels = []
        for j, ((feature, supp), a) in enumerate(d.groupby(["feature", "support"])):
            labels.append(feature + " " + supp[0].upper())
            for s, col, mark in [(2, B, "s"), (4, O, "x"), (0, G, "o")]:
                q = a[a.status == s]
                if len(q):
                    dots(q.t / 100, np.full(len(q), j), str(s), col, mark, 9)
        ax.set_yticks(range(6), labels)
        ax.set_ylim(-0.55, 6.55)
        note("Blue: infeasible   ×: unresolved", 0.02, 0.97)
    elif k == "lorenz":
        a = D("lorenz")
        lab(
            "Cumulative masses cross", "Rank, largest mass first", "0.70 K minus 0.80 K"
        )
        line(a["rank"], a["diff"], "Difference", B)
        ax.set_xscale("log")
        h()
        for i in [3, 160]:
            dots([i], [a["diff"].iloc[i - 1]], str(i), O)
    elif k == "dominance":
        a = D("dominance").set_index("t")
        lab(
            "Majorization at native width",
            "Compared temperature (K)",
            "Dominating temperature (K)",
        )
        heat(a.index / 100, a.index / 100, a.values, "Dominates", "Blues", bar=False)
    elif k == "attain":
        a = D("rankings")
        lab("Possible maxima by class", T, "")
        b = a[a.margin > 1e-7]
        dots(b.t / 100, np.zeros(len(b)), "Strict hinge maximum", B, "s", 11)
        dots([0.68, 0.7, 0.71], np.ones(3), "Archived fits", O, "D", 23)
        dots([0.63], [2], "Refit", G, "o", 28)
        ax.set_yticks([0, 1, 2], ["Hinge", "Archive", "Refit"])
        ax.set(xlim=(0.35, 1.225), ylim=(-0.6, 2.6))
    elif k == "reversal":
        d = D("reversal")
        lab("A ranking reversal", T, "Score range scaled to [0, 1]")
        for j, n in enumerate(["prefer70", "prefer80"]):
            line(
                d.t / 100,
                unit(d[n]),
                ["Prefers 0.70", "Prefers 0.80"][j],
                [B, O][j],
                styles[j],
            )
        for t in [0.7, 0.8]:
            v(t)
        leg("lower right")
    elif k == "cross":
        d = D("cross").set_index("t")
        lab(
            "One rule per row", "Histogram temperature (K)", "Generator temperature (K)"
        )
        heat(d.index / 100, d.index / 100, d.values * 1000, "Score × 1000")
    elif k in ["fixed", "increment", "gauge"]:
        a = D("identifiability").query(
            "method=='rbf' and cap_factor==0.1 and which=='r'"
        )
        d = a[a.score == ("J" if k == "gauge" else "raw")]
        if k == "increment":
            lab("Symmetric score increments", T, "Change × 10³")
            for i, y in enumerate([d.gen, d["dist"], d.gen + d["dist"]]):
                line(
                    d.t / 100,
                    y * 1000,
                    ["Generator", "Histogram", "Total"][i],
                    [O, B, K][i],
                    styles[i],
                )
            h()
            leg("best", nc=2)
        else:
            lab(
                "Fixed rows and diagonal"
                if k == "fixed"
                else "Continuation-invariant score",
                T,
                "Score × 10³" if k == "fixed" else "$J_a$",
            )
            for j, n in enumerate(["value", "fixed50", "fixed70", "fixed100"]):
                line(
                    d.t / 100,
                    d[n] * (1000 if k == "fixed" else 1),
                    ["Diagonal", "0.50 K", "0.70 K", "1.00 K"][j],
                    [G, B, V, O][j],
                    styles[j],
                )
            leg("best", 2)
    elif k == "force":
        lab("Cost of forcing a maximum", T, "Cost / original cost")
        for j, (cap, d) in enumerate(
            D("forced").query("method=='rbf' and eps>0").groupby("cap")
        ):
            line(d.t / 100, d.forced / d.base, f"Cap {cap:.3f}", [G, V][j], styles[j])
        h(1)
        v(0.9)
        leg("best")
    elif k == "graph":
        lab("Finite-graph peak sets", T, "Cost allowance")
        a = D("graph").query("admissible and width==4")
        for j, (b, d) in enumerate(a.groupby("budget")):
            dots(d.t / 100, np.full(len(d), j), f"{100 * b:g}%", C[j], "s", 27)
        ax.set_yticks(range(3), ["0%", "1%", "5%"])
        ax.set(xlim=(0.56, 0.84), ylim=(-0.6, 2.6))
    elif k == "forcepath":
        a = D("continuation_rbf_1")
        lab("Unchanged optimizers, new winner", T, "Score × 10³")
        for j, n in enumerate(["original", "shifted"]):
            line(a.t / 100, 1000 * a[n], n.capitalize(), [K, O][j], styles[j])
        v(0.9)
        leg("lower right")

    elif k.startswith("hist"):
        what, t = k[4], int(k[5:])
        d = profile(t)
        title = f"{t / 100:.2f} K" + (" · worst TV" if t == 86 else "")
        lab(
            title,
            E if what == "t" else "",
            {"p": "Bin mass (%)", "r": "Residual (pp)", "t": "Tail mass (%)"}[what]
            if t == 50
            else "",
            what == "t",
        )
        for j, col in enumerate(["p", "F7", "fixed", "adaptive"]):
            if col == "p" and what == "r":
                continue
            y = 100 * (d[col] - d.p if what == "r" else d[col])
            m = d.left.between(8, 16) if what == "t" else d.left < 11
            if what == "t":
                y = np.where(y > 0, y, np.nan)
            line(
                d.left[m],
                y[m],
                ["Target", "Shannon", "Fixed", "Refit"][j],
                [K, V, O, G][j],
                styles[j],
                drawstyle="steps-post",
                lw=1,
            )
        if what == "t":
            ax.set(ylim=(1e-10, 2), xlim=(8, 16))
        else:
            ax.set_xlim(0, 11)
        if what == "r":
            h()
        if what == "p" and t == 50:
            leg("upper right", fontsize=7)
    elif k == "model":
        lab("Conditional reconstruction", T, TV)
        for j, (method, feature, title) in enumerate(
            [
                ("Shannon", "F7", "Shannon F7"),
                ("transferred", "F7", "RBF F7"),
                ("Shannon", "log", "Shannon log"),
                ("transferred", "log", "RBF log"),
            ]
        ):
            d = nativemodels().query("method==@method and feature==@feature")
            line(d.t / 100, d.tv_pct, title, [V, G, K, O][j], styles[j])
        leg("upper left", 2, fontsize=7.2)
    elif k in ["swap", "deltas", "efficiency", "medians"]:
        d = D("models").query(
            "P in [125,375,750,1250,1750] and method in ['transferred','Shannon'] and feature in ['F7','log']"
        )
        if k == "swap":
            lab("Within-state feature change", "F7 TV (%)", "Log-feature TV (%)")
            for j, (m, a) in enumerate(d.groupby("method")):
                b = a.pivot(index=["P", "t"], columns="feature", values="tv_pct")
                dots(b.F7, b.log, m, [V, G][j], ["o", "x"][j], 8, alpha=0.57)
            line([0, 11], [0, 11], "Equality", K, ":")
            leg("upper left")
        if k == "deltas":
            lab("Median paired difference", P, "RBF − Shannon (pp)")
            v0 = d.pivot(
                index=["P", "t"], columns=["method", "feature"], values="tv_pct"
            )
            delta = lambda m: v0[m, "log"] - v0[m, "F7"]
            u = (delta("transferred") - delta("Shannon")).groupby(level=0).median()
            bars(u.index / 100, u, "Difference of changes", O, 1.1)
            h()
        if k == "efficiency":
            lab("Errors at matched states", TV, "Absolute response error (%)", True)
            for j, ((m, f), a) in enumerate(d.groupby(["method", "feature"])):
                dots(
                    a.tv_pct,
                    100 * a.absrel,
                    ("RBF" if m == "transferred" else m) + " " + f,
                    [V, K, G, O][j],
                    ["o", "^", "x", "+"][j],
                    8,
                    alpha=0.65,
                )
            ax.set_xscale("log")
            leg("lower right", 2, fontsize=7)
        if k == "medians":
            lab("Pressure-wise medians", P, TV)
            for j, (m, f) in enumerate(
                [("Shannon", "F7"), ("Shannon", "log"), ("transferred", "F7")]
            ):
                a = d.query("method==@m and feature==@f").groupby("P").tv_pct.median()
                line(
                    a.index / 100,
                    a,
                    ("RBF" if m == "transferred" else m) + " " + f,
                    [V, K, G][j],
                    styles[j],
                    ["s", "^", "o"][j],
                )
            leg("lower right", 1, bbox_to_anchor=(1, 0.15))
    elif k in ["deletions", "deletionTV", "deletionR"]:
        a = D("deletion").query("width==4")
        lab(
            {
                "deletions": "Accepted pilot fits out of 12",
                "deletionTV": "Median paired TV penalty",
                "deletionR": "Median response penalty",
            }[k],
            "Deleted column (zero-based)",
            "",
        )
        labels = []
        mat = []
        for m in ["rbf", "chebyshev"]:
            base = a.query("method==@m and deleted==-1").set_index("t")
            for drop in [False, True]:
                labels.append(
                    ("RBF" if m == "rbf" else "Cheb.") + (" both" if drop else " basis")
                )
                row = []
                for j in range(7):
                    b = a.query(
                        "method==@m and deleted==@j and drop_feature==@drop and status=='ok'"
                    ).set_index("t")
                    if k != "deletions" and not len(b):
                        row.append(np.nan)
                    elif k == "deletions":
                        row.append(len(b))
                    elif k == "deletionTV":
                        row.append((b.tv_pct - base.tv_pct).median())
                    else:
                        row.append(100 * (b.rel.abs() - base.rel.abs()).median())
                mat.append(row)
        mat = np.array(mat)
        heat(
            range(7),
            range(4),
            mat,
            "Count" if k == "deletions" else "Change (pp)",
            "Blues" if k == "deletions" else "RdBu_r",
            k != "deletions",
            False,
        )
        for (i, j), y in np.ndenumerate(mat):
            ax.text(
                j,
                i,
                "×" if np.isnan(y) else f"{y:.0f}" if k == "deletions" else f"{y:.1f}",
                ha="center",
                va="center",
                fontsize=7.5,
                color="white" if abs(y) > 0.52 * np.nanmax(abs(mat)) else K,
            )
        ax.set_yticks(range(4), labels)
        ids(range(7), range(7))
    elif k in ["beta", "lam", "contribution", "rotated"]:
        lab(
            dict(
                beta="Generator coefficients",
                lam="Moment multipliers",
                contribution="Score contributions",
                rotated="After orthogonal rotation",
            )[k],
            T,
            {
                "beta": "β",
                "lam": "λ",
                "contribution": "Contribution",
                "rotated": "Contribution",
            }[k],
        )
        for i, (j, d) in enumerate(D("multipliers").groupby("term")):
            line(
                d.t / 100,
                d[k],
                (["Sum", "Difference"] if k == "rotated" else ["7–10 K", "13.5 K"])[i],
                [O, B][i],
                styles[i],
            )
        leg("best", 2)
        h()
    elif k == "paths":
        lab("Refitted score at three widths", T, "Score range scaled to [0, 1]")
        for j, w in enumerate(W):
            d = ad(w).query("45<=t<=105")
            line(d.t / 100, unit(d.score), f"{w / 256 * 1000:.2f} mK", C[j], styles[j])
        leg("lower center", nc=3)
    elif k == "peakwidth":
        lab("Fixed and refitted peaks", U, A)
        for i, key in enumerate(["fixed", "fixed_native", "refit"]):
            q = (
                D("control_peaks")
                .query("change=='base' and phase==0 and method==@key")
                .sort_values("width")
            )
            line(
                np.arange(3),
                q.peak,
                ["Own 0.70", "Native 0.70", "Refit"][i],
                [V, B, G][i],
                styles[i],
                ["s", "^", "o"][i],
            )
        ids(range(3), ["7.81", "15.63", "62.50"])
        leg("lower right")
    elif k == "window":
        lab("Peak by observation width", U, "Window (mK)")
        a = D("alternative_peaks").query("lo==45 and series=='score' and feature=='F7'")
        m = a.pivot(index="win", columns="width", values="peak").reindex(
            index=[0, 8, 16], columns=W
        )
        for w in W:
            d = ad(w).query("45<=t<=105")
            m.loc[16, w] = d.loc[d.score.idxmax(), "T"]
        heat(range(3), range(3), m.values, "Peak (K)", "YlGnBu", bar=False)
        for (i, j), y in np.ndenumerate(m.values):
            ax.text(
                j,
                i,
                "—" if np.isnan(y) else f"{y:.2f}",
                ha="center",
                va="center",
                color="white" if y > 0.78 else K,
            )
        ids(range(3), ["7.81", "15.63", "62.50"])
        ax.set_yticks(range(3), ["Identity", "31.25", "62.50"])
    elif k == "alt":
        lab("Sensitivity of the native peak", "", A)
        d = (
            D("sensitivity")
            .query('width==4 and change=="base" and P==250')
            .set_index("variant")
        )
        a = [0.63] + [
            d.at[j, "peak"] for j in ["iterations120", "aligned", "phase", "pchip"]
        ]
        dots(np.arange(len(a)), a, "Refit", G, "D", 30)
        ids(range(5), ["Base", "2× iter.", "Aligned", "¼ shift", "PCHIP"], 15)
        h(0.63)
        ax.set(ylim=(0.55, 0.78))
    elif k == "surgery":
        a = profile(70)
        lab("Renormalizing the low sector", E, "Bin mass (%)", True)
        for i, (name, y) in enumerate(
            [("Both sectors", a.p), ("Low only", a.lo / a.lo.sum())]
        ):
            line(
                a.left,
                100 * y.where(y > 0),
                name,
                [K, B][i],
                styles[i],
                drawstyle="steps-post",
            )
        ax.set(xlim=(0, 14), ylim=(1e-7, 2))
        leg("lower left")
    elif k == "remove":
        a = D("controls").query("change=='low' and phase==0 and 45<=t<=105")
        lab("After high-q removal", T, "Score range scaled to [0, 1]")
        for i, n in enumerate(["inherited", "frozen_forward", "refit", "fit_fixed"]):
            line(
                a.t / 100,
                unit(a[n]),
                ["Inherited", "Forward", "Refit", "Fixed"][i],
                [B, O, G, V][i],
                styles[i],
            )
        leg("upper left", 2, fontsize=7.3)
    elif k == "lost":
        a = D("controls").query("change=='low' and phase==0")
        lab("Low-only fit quality", T, TV)
        for i, n in enumerate(["frozen_tv", "refit_tv", "fixed_tv"]):
            line(
                a.t / 100,
                a[n] * 100,
                ["Forward", "Refit", "Fixed"][i],
                [O, G, V][i],
                styles[i],
            )
        ax.axvspan(0.405, 0.445, color=R, alpha=0.17)
        leg("upper left", nc=3)
    elif k == "weight":
        d = D("sensitivity").query(
            "variant=='intervene' and change.str.startswith('wt')", engine="python"
        )
        d = d.assign(x=d.change.str[2:].astype(float))
        d = pd.concat(
            [d, pd.DataFrame([dict(x=1, dom=0.7017808659, peak=0.63)])]
        ).sort_values("x")
        lab("Graded restoration", "High-q mode weight", "Marker (K)")
        for j, n in enumerate(["dom", "peak"]):
            line(
                d.x,
                d[n],
                ["Sector switch", "Refit"][j],
                [B, G][j],
                styles[j],
                ["o", "s"][j],
            )
        leg("upper right")
    elif k in [
        "reserved",
        "scatter",
        "B",
        "table",
        "forecast",
        "pressure",
        "errors",
        "offsets",
    ]:
        a = pressures()
        if k == "reserved":
            lab("Widths within each pressure", P, "Marker (K)")
            for j, w in enumerate(W):
                dots(
                    a.atm + (j - 1) * 0.26,
                    a["A" + str(w)],
                    f"{w / 256 * 1000:.1f} mK",
                    C[j],
                    ["o", "s", "^"][j],
                    25,
                )
                dots(
                    a.atm + (j - 1) * 0.26,
                    a["D" + str(w)],
                    "_Sector switch",
                    C[j],
                    "x",
                    24,
                )
            leg("upper right", 1)
            ax.set(xlim=(0, 19), ylim=(0.41, 1.0))
        elif k == "scatter":
            lab("Change with coarsening", "Sector shift (K)", "Refit shift (K)")
            line([0, 0.30], [0, 0.30], "Equality", K, ":")
            h()
            for i, r in a.dropna(subset=["dA"]).iterrows():
                dots([r.dD], [r.dA], str(r.atm), G, "o", 27)
                ax.annotate(
                    f"{r.atm:g}",
                    (r.dD, r.dA),
                    xytext=(5, -1),
                    textcoords="offset points",
                    fontsize=7.8,
                )
            ax.set(xlim=(-0.01, 0.305), ylim=(-0.015, 0.32))
        elif k == "B":
            lab("Gain over zero", "B (K)", "Pressure (atm)")
            for x in [-0.01, 0, 0.01]:
                v(x)
            dots(a.B, range(5), "Resolved", G, "D", 25)
            ax.set_yticks(range(5), [f"{p:g}" for p in a.atm])
            ax.text(0.018, 4, "Boundary", va="center", color=R, fontsize=8)
            ax.set(xlim=(-0.018, 0.13), ylim=(4.55, -0.55))
            ax.set_xticks([0, 0.04, 0.08, 0.12])
        elif k == "table":
            lab("All five decisions", "", "")
            ax.axis("off")
            cells = []
            for i, r in a.iterrows():
                cells.append(
                    [
                        f"{r.atm:g}",
                        f"{r.dD:.3f}",
                        f"{r.dA:.3f}" if np.isfinite(r.dA) else "edge",
                        f"{r.tracking_error:.3f}" if np.isfinite(r.dA) else "—",
                    ]
                )
                rec("Tracking error K", r.atm, r.tracking_error)
            t = ax.table(
                cellText=cells,
                colLabels=["atm", "Sector", "Refit", "|Error|"],
                bbox=[0, 0.17, 1, 0.82],
                cellLoc="center",
            )
            t.auto_set_font_size(False)
            t.set_fontsize(8.5)
            for (i, j), q in t.get_celld().items():
                q.set_edgecolor("white")
                q.set_facecolor("#eaf0f2" if i else "#193e54")
                if i == 0:
                    q.get_text().set_color("white")
            r0 = D("decisions").query("question=='width'").iloc[0]
            note(f"Median error {r0.lower:.3f}–{r0.upper:.3f} K", 0.04, 0.11)
        else:
            cols = ["dom", "L2", "number", "normal", "constant"]
            names = ["Sector", "Slope", "Number", "Response", "Constant"]
            if k in ["pressure", "offsets"]:
                lab(
                    "Native markers" if k == "pressure" else "Relative to 2.50 atm",
                    P,
                    "Temperature (K)" if k == "pressure" else "Shift (K)",
                )
                for i, col in enumerate(cols[:-1]):
                    anchor = (
                        D("development_markers")
                        .query("P==250 and width==4")[col]
                        .iloc[0]
                    )
                    line(
                        a.atm,
                        a[col] - (anchor if k == "offsets" else 0),
                        names[i],
                        [B, V, O, Y][i],
                        styles[i],
                        "o",
                    )
                dots(a.atm, a.A4 - (0.63 if k == "offsets" else 0), "Refit", G, "D", 27)
                leg("best", 2, fontsize=7.2)
                if k == "offsets":
                    h()
            if k == "forecast":
                lab("Pressure-only forecast errors", P, "Absolute error (K)")
                for i, col in enumerate(cols):
                    line(
                        a.atm,
                        a["forecast_" + col],
                        names[i],
                        [B, V, O, Y, K][i],
                        styles[i % 4],
                        ["o", "^", "s", "D", "x"][i],
                    )
                leg("best", 2, fontsize=7.1)
            if k == "errors":
                lab("Retrospective errors", "Candidate", "Absolute error (K)")
                e = a[["err_" + col for col in cols]]
                spec = D("protocol/spectrum_forecasts").query("width==4").set_index("P")
                e = e.copy()
                e["dispersion"] = np.abs(
                    a.A4
                    - (
                        0.63
                        + spec.sampled.reindex(a.P).values
                        - D("resolution")
                        .query("width==4 and phase==0 and kind=='linear'")
                        .sampled.iloc[0]
                    )
                )
                dots(np.arange(6), e.median(), "Median", B)
                dots(np.arange(6), e.max(), "Worst", O, "x", 30)
                ids(
                    np.arange(6),
                    ["Sector", "Slope", "Count", "Resp.", "Flat", "Spec."],
                    24,
                )
                leg("upper left", 2)

    elif k in ["parity", "errorsR", "cumulative", "boundR", "variance", "counter"]:
        d = ref().set_index("t")
        if k == "parity":
            lab(
                "Against the direct integral",
                "Integrated ρₙ (kg m⁻³)",
                "Decoded ρₙ (kg m⁻³)",
                True,
            )
            ax.set_xscale("log")
            line([1e-4, 6], [1e-4, 6], "Equality", K, ":")
            for j, (m, f) in enumerate(
                [("Shannon", "F7"), ("transferred", "F7"), ("Shannon", "log")]
            ):
                b = nativemodels().query("method==@m and feature==@f")
                dots(
                    d.rho.reindex(b.t),
                    b.rho_recon,
                    ["Shannon F7", "RBF F7", "Shannon log"][j],
                    [V, G, O][j],
                    ["o", "x", "+"][j],
                    10,
                )
            leg("upper left")
        if k == "errorsR":
            lab("RBF response error", T, "Signed error (%)")
            b = ad().set_index("t")
            for j, col in enumerate(["rho_error", "reconstruction", "binning"]):
                line(
                    b.index / 100,
                    100 * b[col] / d.rho,
                    ["Total", "Reconstruction", "Binning"][j],
                    [K, G, O][j],
                    styles[j],
                )
            h()
            leg("lower left", nc=2, fontsize=7.4)
        if k == "cumulative":
            lab("Accumulated error at 0.70 K", E, "Cumulative / total ρₙ (%)")
            b = profile(70)
            for j, col in enumerate(["err_F7", "err_log", "err_adaptive"]):
                line(
                    b.right,
                    b[col] * 100,
                    ["Shannon F7", "Shannon log", "RBF"][j],
                    [V, K, G][j],
                    styles[j],
                )
            q = b.query("mixed==True")
            ax.axvspan(q.left.min(), q.right.max(), color=B, alpha=0.09)
            ax.set_xlim(0, 16)
            leg("lower left")
        if k == "boundR":
            lab(
                "Realized reconstruction error",
                "Adjusted upper bound (kg m⁻³)",
                "Absolute error (kg m⁻³)",
                True,
            )
            ax.set_xscale("log")
            line([1e-8, 2], [1e-8, 2], "Equality", K, ":")
            for j, (m, b) in enumerate(D("response_bounds").groupby("method")):
                dots(b.minimax, b.actual, m, C[j], ["D", "s", "o"][j])
            leg("upper left", 2)
        if k == "variance":
            a = D("observables").query("width==4")
            lab("Within-bin response terms", T, "Contribution / ρₙ (ppm)")
            for i, y in enumerate([a["var"], a["cov"], a.rho - a.projected]):
                line(
                    a.t / 100,
                    y / a.rho * 1e6,
                    ["Variance", "Covariance", "Sum"][i],
                    [B, O, K][i],
                    styles[i],
                )
            h()
            leg("best", 2)
        if k == "counter":
            x = np.linspace(-0.5, 0.5, 101)
            n1 = 0.5 + x
            n2 = 0.5 - x
            lab(
                "One histogram, unequal response",
                "Transfer to low q (per mode)",
                "Response in model units",
            )
            line(x, n1 * (1 + n1) + 4 * n2 * (1 + n2), "Two groups", O)
            h(3.75)
            v(0)
            note("Q = 1 and 4\nTotal occupation = 1", 0.43, 0.93)
    elif k in ["extdisp", "extres", "extsw", "extgap"]:
        if k == "extdisp":
            d = D("display_fit")
            lab(
                "Source contrast at low temperature",
                "Wave number (Å⁻¹)",
                "SVP − 2.50 atm fit (K)",
            )
            line(d.q, d.difference, "Smooth display fits", B)
            h()
        if k == "extres":
            d = D("external_validation")
            lab("Calculation against SVP table", T, "Heat-capacity residual / σ")
            u = d.dropna(subset=["Cv_uncertainty"])
            dots(
                u.t / 100, u.Cv_residual / u.Cv_uncertainty, "Reintegrated", V, "D", 23
            )
            h()
            stamp()
        if k == "extsw":
            a = D("external_switch").query("end==3.6")
            b = D("external_forecasts").query("neighbors==38")
            lab("Second-source switch", U, "Sector switch (K)")
            for i, (s, l) in enumerate(
                [(a.dom, "Integrated"), (b.dilute, "Predicted")]
            ):
                line(np.arange(5), s, l, [B, O][i], styles[i], ["o", "s"][i])
            ids(range(5), ["3.9", "7.8", "15.6", "31.3", "62.5"])
            leg("upper left")
        if k == "extgap":
            d = D("external_inventory")
            lab("Where measured coverage ends", "Pressure (bar)", "Wave number (Å⁻¹)")
            line(d.bar, d["last"], "Last observed", B, "-", "o")
            line(d.bar, d["first"], "First observed", O, "--", "s")
            ax.set_ylim(0, 3.05)
            h(3)
            note("No corrected point series\nor independent slope series", 0.035, 0.58)
            leg("upper center", 2)
    elif k == "blur":
        lab("Observation broadening", "Gaussian σ (mK)", "Sector switch (K)")
        for j, w in enumerate(W):
            d = D("blur").query("width==@w and order==12").sort_values("sigma")
            line(
                d.sigma * 1000,
                d.root,
                f"{w / 256 * 1000:.2f} mK",
                C[j],
                styles[j],
                ["s", "o", "^"][j],
            )
        leg("lower right")
    elif k in ["noise", "fail"]:
        lab(
            "Recovery at 0.70 K" if k == "noise" else "Whole-curve losses",
            "Simulated event count",
            "Median TV to truth (%)" if k == "noise" else "Unresolved (%)",
            k == "noise",
        )
        a = D("noise").query("t==70") if k == "noise" else D("noise_peaks")
        for i, (m, b) in enumerate(a.groupby("method")):
            if k == "noise":
                x = b.events
                y = 100 * b["median"]
            else:
                y = 100 * (1 - b.groupby("events").resolved.mean())
                x = y.index
            line(
                x,
                y,
                {
                    "Shannon-log": "Shannon log",
                    "fixed70": "Fixed",
                    "transferred": "Transfer",
                    "observed": "Counts",
                }[m],
                [V, B, K, G][i],
                styles[i],
                ["o", "^", "x", "s"][i],
            )
        ax.set_xscale("log")
        leg("best", nc=2, fontsize=7.2)
    elif k == "phonon":
        lab("Resolved occupation laws", "Energy / thermal energy", "Scaled density")
        x = np.linspace(0.001, 11, 500)
        line(x, x * x / np.expm1(x) / (2 * zeta(3)), "Bose", B)
        line(x, x * x * np.exp(-x) / 2, "Boltzmann", O, "--")
        v(D("phonon").cross.iloc[0])
        leg("upper right")
    elif k == "contract":
        lab("What coarse bins conceal", "Width / temperature", TV)
        for i, (f, d) in enumerate(D("phonon").groupby("phase")):
            line(
                d.wT,
                d.tv * 100,
                ["Nested", "Shifted"][i],
                [G, V][i],
                styles[i],
                ["o", "x"][i],
            )
        ax.set_xscale("log")
        h(8.8038774)
        leg("lower left")
    elif k in ["cold", "power"]:
        a = D("cold_helium").query("width==4")
        lab(
            "Absolute count ratio" if k == "cold" else "Low-temperature slopes",
            T,
            "Boltzmann / Bose" if k == "cold" else "Logarithmic slope",
        )
        if k == "cold":
            line(a.t / 100, a.ratio, "Reference", G, "-", "o")
            h(1 / zeta(3))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{x:.4f}"))
            note("Dotted: 1 / ζ(3)", 0.36, 0.32)
        else:
            line(a.t / 100, a.L, "Normal density", O, "-", "o")
            line(a.t / 100, a.L_N, "Count", B, "--", "s")
            h(4)
            h(3)
            ax.set_ylim(2.83, 4.32)
            leg("center", 2)
    elif k in ["exponents", "renyi", "critical"]:
        a = D("exponents")
        if k == "exponents":
            lab("Transverse-edge exponents", "Predicted exponent", "Fitted log slope")
            line([0, 1.65], [0, 1.65], "Equality", K, ":")
            for j, (b, d) in enumerate(a.query("alpha==2").groupby("beta")):
                y = np.polyfit(np.log(d.width), np.log(d.edge), 1)[0]
                dots([b], [y], "First" if j == 0 else "_First", B, "o", 35)
                dots(
                    [b],
                    [np.polyfit(np.log(d.width), np.log(d.largest), 1)[0]],
                    "Largest" if j == 0 else "_Largest",
                    O,
                    "x",
                    36,
                )
            leg("upper left")
        if k == "renyi":
            lab("Power-sum slopes", "Order α", "Exponent of width")
            for j, (b, d) in enumerate(a.groupby("beta")):
                results = []
                for alpha, e in d.query("k>=10").groupby("alpha"):
                    results.append(
                        (alpha, np.polyfit(np.log(e.width), np.log(e.moment), 1)[0])
                    )
                xx, yy = np.array(results).T
                line(xx, np.minimum(xx - 1, xx * b), f"β = {b:g}", C[j], styles[j])
                dots(xx, yy, "_Fitted", C[j], ["o", "x", "s", "^"][j], 12)
            leg("upper left", nc=2)
        if k == "critical":
            lab("Critical logarithm", "−log₂(width / K)", "Moment / power law")
            for i, (b, d) in enumerate(a[a.critical].groupby("beta")):
                line(
                    d.k,
                    d.scaled * np.log(1 / d.width),
                    f"β = {b:g}",
                    C[i],
                    styles[i],
                    "o",
                )
            leg("upper left")
    elif k in ["chain", "gridchain"]:
        a = D("chain")
        if k == "chain":
            lab(
                "Pinned-chain edges",
                "Predicted edge mass",
                "Integrated edge mass",
                True,
            )
            q = a.query("k==14 and phase==0")
            line([1e-12, 0.035], [1e-12, 0.035], "Equality", K, ":")
            for j, m in enumerate(["low", "high"]):
                dots(
                    q["pred_" + m],
                    q[m],
                    ["Lower", "Upper"][j],
                    [B, O][j],
                    ["o", "x"][j],
                    19,
                )
            ax.set_xscale("log")
            leg("upper left")
        else:
            q = a.query("omega==2 and K==1 and rt==2 and phase==.75")
            lab("An alignment reversal", "−log₂(width / K)", "Upper / lower mass")
            line(q.k, q.ratio, "Matched fraction", B, "-", "o")
            line(q.k, q.grid_ratio, "Common grid", O, "--", "s")
            h(1)
            leg("best", fontsize=7.3)
    elif k in ["map", "markers", "coverage", "worst"]:
        a = D("states").query("width==4")
        values = sorted(a.P.unique())
        if k == "map":
            lab("Sector log ratio", T, "Pressure (atm)")
            z = a.pivot(index="P", columns="t", values="logratio")
            heat(z.columns / 100, np.arange(len(z)), z, "Log ratio", "RdBu_r", True)
            ax.set_yticks(np.arange(len(z))[::2], [f"{p / 100:g}" for p in values[::2]])
        if k == "markers":
            lab("Where the markers separate", P, "Temperature (K)")
            s = (
                pd.concat([D("development_markers"), D("reserved_markers")])
                .query("width==4")
                .sort_values("P")
            )
            for j, col in enumerate(["number", "normal", "dom", "L2"]):
                line(
                    s.P / 100,
                    s[col],
                    ["Number", "Response", "Sector", "Slope"][j],
                    [B, O, K, V][j],
                    styles[j],
                )
            d = pressures()
            dots(np.r_[2.5, d.atm], np.r_[0.63, d.A4], "Refit", G, "D", 25)
            leg("best", 2, fontsize=7.2)
        if k == "coverage":
            lab("Adaptive peak coverage", "Width (mK)", "Pressure (atm)")
            a = D("peaks").query("change=='base' and lo==45 and series=='score'")
            ps = sorted(a.P.unique())
            for j, w in enumerate(W):
                d = a[a.width == w].set_index("P").reindex(ps)
                for z in (True, False):
                    u = d.resolved.values == z
                    dots(
                        np.full(u.sum(), j),
                        np.arange(len(d))[u],
                        "Resolved" if z else "Boundary",
                        G if z else R,
                        "s" if z else "x",
                        40,
                    )
            ids(range(3), ["7.81", "15.63", "62.50"])
            ax.set_yticks(range(len(ps)), [f"{p / 100:g}" for p in ps])
            ax.set(xlim=(-0.5, 2.5), ylim=(-0.5, len(ps) - 0.5))
        if k == "worst":
            p0 = pressures().nlargest(1, "tracking_error").P.iloc[0]
            lab(
                f"Largest miss at {p0 / 100:.2f} atm", T, "Score range scaled to [0, 1]"
            )
            for j, w in enumerate([2, 16]):
                d = D("reserved_paths").query("P==@p0 and width==@w and 45<=t<=105")
                line(
                    d.t / 100,
                    unit(d.score),
                    ["Fine", "Coarse"][j],
                    [B, O][j],
                    styles[j],
                )
                v(pressures().query("P==@p0")["D" + str(w)].iloc[0], [B, O][j])
            leg("lower left")
    elif k in ["zoomlo", "zoomhi"]:
        lab(
            "Low-q mode at 0.70 K" if k == "zoomlo" else "High-q mode at 0.70 K",
            E,
            "Mass density (K⁻¹)",
        )
        for j, w in enumerate([2, 16]):
            d = profile(70, w)
            x = d.left
            a, b = (0.3, 2.35) if k == "zoomlo" else (8.4, 8.98)
            sel = x.between(a - 0.1, b + 0.1)
            line(
                x[sel],
                (d.lo if k == "zoomlo" else d.hi)[sel] * 256 / w,
                ["Fine", "Coarse"][j],
                [B, O][j],
                styles[j],
                drawstyle="steps-post",
            )
        ax.set_xlim(a, b)
        ax.set_ylim(bottom=0)
        leg("lower left" if k == "zoomlo" else "upper right", 2)
    elif k == "order":
        lab("Different orders, different extrema", T, "Entropy range scaled to [0, 1]")
        d = ref().query("45<=t<=105")
        for i, c in enumerate(["H1", "H2", "H5", "Hinf"]):
            line(
                d.t / 100,
                unit(d[c]),
                ["Shannon", "Order 2", "Order 5", "Min"][i],
                [V, G, B, O][i],
                styles[i],
            )
        leg("lower center", 2, fontsize=7.4)
    elif k == "sweep":
        lab("Signed well shifts", "Gap intervention (K)", "Temperature (K)")
        d = D("sensitivity").query(
            "variant=='intervene' and change.str.startswith('gap')", engine="python"
        )
        for j, n in enumerate(["dom", "peak"]):
            line(
                [-0.4, 0, 0.4],
                [
                    d[d.change == "gap-0.4"][n].iloc[0],
                    0.7017808659 if j == 0 else 0.63,
                    d[d.change == "gap0.4"][n].iloc[0],
                ],
                ["Sector switch", "Refit"][j],
                [B, G][j],
                styles[j],
                ["o", "s"][j],
            )
        leg("upper left")
    elif k in ["cal", "cals", "calp", "sound"]:
        if k == "sound":
            d = D("sound")
            lab(
                "Independent sound-speed checks",
                "Pressure (bar)",
                "Difference from ultrasound (m/s)",
            )
            for j, n in enumerate(
                ["vs_ultrasound", "calorimetric_offset", "neutron_offset"]
            ):
                dots(
                    d.bar,
                    d[n],
                    ["Cubic law", "Calorimetry", "Neutron"][j],
                    C[j],
                    ["o", "x", "^"][j],
                    22,
                )
            ax.errorbar(
                d.bar,
                d.neutron_offset,
                yerr=d.neutron_sd,
                fmt="none",
                ecolor=O,
                capsize=2,
                lw=0.95,
            )
            rec("Neutron standard error", d.bar, d.neutron_sd)
            h()
            leg("best", fontsize=7.3)
        elif k == "calp":
            d = D("calorimetry").query("P!=0 and t==70")
            lab("Frozen spectra at 0.70 K", P, "Integral / fit − 1 (%)")
            bars(d.P / 100, 100 * d.relative, "Nominal-volume proxy", V, 1.3)
            h()
        else:
            d = D("calorimetry").query("P==0")
            if k == "cal":
                lab("Nominal SVP molar volume", T, "$C_V$ (J mol⁻¹ K⁻¹)", True)
                line(d.t / 100, d.predicted, "SVP integral", B)
                line(d.t / 100, d.fit, "Corrected fit", O, "--")
                leg("upper left")
            else:
                lab("Thermometry sensitivity", T, "Integral / fit − 1 (%)")
                for i, n in enumerate(["relative", "path_minus", "path_plus"]):
                    line(
                        d.t / 100,
                        100 * d[n],
                        ["Nominal", "−3 mK", "+3 mK"][i],
                        [K, B, O][i],
                        styles[i],
                    )
                h()
                v(0.70)
                leg("lower left", nc=3, fontsize=7.1)
    else:
        raise KeyError(k)


BOARDS = {
    "F01": "disp diff replay availability",
    "F02": "counts shares rho slope",
    "F03": "bins60 bins70 bins80 detail ratio winner",
    "F04": "edge collapse prediction phase",
    "F05": "pairs weights floors feasible",
    "F06": "lorenz dominance attain reversal",
    "F07": "cross fixed gauge increment force graph",
    "F08": " ".join("hist" + k + str(t) for k in "prt" for t in [50, 70, 100, 86]),
    "F09": "model swap deltas efficiency",
    "F10": "deletions deletionTV deletionR beta lam rotated",
    "F11": "paths peakwidth window alt",
    "F12": "surgery remove lost weight",
    "F13": "reserved scatter B table",
    "F14": "pressure offsets forecast errors",
    "F15": "parity errorsR cumulative boundR variance counter",
    "F16": "extdisp extres extsw extgap",
    "F17": "blur graph noise fail",
    "F18": "phonon contract cold power",
    "F19": "exponents renyi critical chain gridchain edge",
    "F20": "map markers coverage worst",
    "F21": "order contribution sweep forcepath",
    "F22": "cal cals calp sound",
    "C01": "disp shares ratio legacy",
    "C02": "zoomlo zoomhi prediction scatter B",
    "C03": "cross remove force model",
    "C04": "errorsR medians extres cals",
    "C05": "pairs floors graph forcepath",
}


def render(num):
    global frames, ax, fig, pid, sources
    frames = []
    sources = set()
    slug, title, caption, alt, use = META[num]
    name = num + "_" + slug
    root = Path("figures") / name
    root.mkdir(exist_ok=True, parents=True)
    ps = BOARDS[num].split()
    six = len(ps) == 6
    tall = num == "F08"
    special = num == "C02"
    fig = plt.figure(
        figsize=(
            9.5 if tall else 8.65 if special else 7.55,
            7.45 if tall else 7.25 if six else 5.38,
        ),
        layout="constrained",
        facecolor="white",
    )
    fig.get_layout_engine().set(w_pad=0.075, h_pad=0.075, hspace=0.04, wspace=0.035)
    if special:
        spec = fig.add_gridspec(2, 6)
        slots = [spec[0, :3], spec[0, 3:]] + [spec[1, j : j + 2] for j in [0, 2, 4]]
    else:
        spec = fig.add_gridspec(3 if (six or tall) else 2, 4 if tall else 2)
        slots = list(spec[i] for i in range(len(ps)))
    fig.suptitle(
        f"{num}    {title}",
        fontsize=12.4,
        fontweight="bold",
        color="#10334b",
        x=0.016,
        ha="left",
    )
    register = []
    for i, (a, k) in enumerate(zip(slots, ps, strict=True)):
        pid = num + chr(i + 97)
        ax = fig.add_subplot(a)
        n = len(frames)
        panel(k)
        if ax.get_xlabel() == T and num == "C01":
            ax.set_xlim(0.45, 1.09)
            if k == "ratio":
                ax.set_ylim(-8.5, 4.1)
        assert len(frames) > n
        for df in frames[n:]:
            df["x_label"] = ax.get_xlabel()
            df["y_label"] = ax.get_ylabel()
        register.append(
            dict(
                panel=pid,
                recipe=k,
                x=ax.get_xlabel(),
                y=ax.get_ylabel(),
                title=ax.get_title(),
            )
        )
    out = pd.concat(frames, ignore_index=True)
    out.to_csv(root / "points.csv", index=False, float_format="%.14g")
    check = pd.read_csv(root / "points.csv")
    for col in ["x", "y", "value"]:
        if col in check:
            np.testing.assert_allclose(
                out[col], check[col], rtol=1e-11, atol=1e-13, equal_nan=True
            )
    assert check.panel.tolist() == out.panel.tolist()
    inputs = {n: sha(RES / (n + ".csv")) for n in sorted(sources)}
    digest = hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()
    (root / "config.json").write_text(
        json.dumps(
            dict(
                title=title,
                inputs=inputs,
                panels=register,
                run=digest,
                coordinates=sha(root / "points.csv"),
                dpi=300,
            ),
            indent=2,
        )
        + "\n"
    )
    fig.savefig(
        root / (num + ".pdf"),
        metadata=dict(
            Author="Helium research team · computational record", Title=title
        ),
    )
    fig.savefig(root / (num + ".png"), dpi=300)
    plt.close(fig)
    links = " · ".join(f"[{n}](../../results/{n}.csv)" for n in sorted(sources))
    (root / "README.md").write_text(
        f"# {num} · {title}\n\n![{alt}]({num}.png)\n\n{caption}\n\n{use}. [Vector PDF]({num}.pdf) · [Plotted values](points.csv) · [Panel methods and checksums](config.json)\n\n{links}\n\n"
        + ", ".join(row["panel"] + " " + row["recipe"] for row in register)
        + "\n"
    )
    print(num, len(out), flush=True)
    return dict(
        figure=num,
        title=title,
        folder=name,
        panels=len(ps),
        methods=" ".join(ps),
        points=len(out),
        sources=" ".join(sorted(sources)),
        sha256=digest,
        csv=sha(root / "points.csv"),
        pdf=sha(root / (num + ".pdf")),
        png=sha(root / (num + ".png")),
        use=use,
    )


def main():
    chosen = sys.argv[1:] or [key for key in BOARDS if key in META]
    rows = [render(a) for a in chosen]
    if set(chosen) != set(BOARDS):
        return
    write(RES / "figures.csv", rows)
    md = [
        "# Evidence gallery",
        "Each thumbnail opens the figure, the interpretation, downloadable coordinates, source tables and panel methods. The reference setting is 2.50 atm with 15.625 mK disjoint bins. Temperature grids are deterministic. Symbols mark computed states unless the caption identifies a different source.",
    ]
    for title, group in [
        ("Five synthesis figures", [f"C0{i}" for i in range(1, 6)]),
        ("Reference physics and resolution", list(BOARDS)[:4]),
        ("Identification and estimation", list(BOARDS)[4:11]),
        ("Controls and pressure", list(BOARDS)[11:15]),
        ("Independent checks and scope", list(BOARDS)[15:22]),
    ]:
        md.append("## " + title)
        for key in group:
            slug, name, cap, alt, use = META[key]
            folder = key + "_" + slug
            md.append(
                f"### [{key} · {name}]({folder}/)\n\n[![{alt}]({folder}/{key}.png)]({folder}/)\n\n{cap}\n\n{use}. [PDF]({folder}/{key}.pdf) · [CSV]({folder}/points.csv) · [Configuration]({folder}/config.json)"
            )
    Path("figures/README.md").write_text("\n\n".join(md) + "\n")


if __name__ == "__main__":
    main()
