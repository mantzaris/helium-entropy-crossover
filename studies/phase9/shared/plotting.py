"""Fixed-size vector artwork. Set SOURCE_DATE_EPOCH or omit variable PDF dates."""

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import numpy as np
import pandas as pd
import sys

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.6,
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.6,
        "xtick.labelsize": 7.9,
        "ytick.labelsize": 7.9,
        "axes.linewidth": 0.65,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlepad": 7,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.edgecolor": "#4e5963",
        "text.color": "#172937",
        "axes.labelcolor": "#172937",
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.alpha": 0.65,
        "grid.linewidth": 0.45,
        "grid.color": "#d0d6db",
        "legend.frameon": True,
        "legend.edgecolor": "none",
        "legend.framealpha": 0.94,
        "legend.fancybox": False,
        "legend.fontsize": 7.6,
        "legend.handlelength": 2.2,
        "lines.linewidth": 1.55,
        "lines.markersize": 3.5,
        "pdf.fonttype": 42,
        "figure.constrained_layout.w_pad": 0.065,
        "figure.constrained_layout.h_pad": 0.075,
        "savefig.facecolor": "white",
    }
)
colors = ["#0067a0", "#c14c13", "#008468", "#764e91", "#354552", "#b16b01"]
ls = ["-", "--", "-.", ":", (0, (5, 1, 1, 1)), "-"]
mk = ["o", "s", "^", "D", "v", "P"]


def axes(r=1, c=2, h=2.6, w=6.35, **kw):
    return plt.subplots(r, c, figsize=(w, h), layout="constrained", **kw)


def label(ax, title, x="", y=""):
    ax.set_title(title, loc="left")
    ax.set(xlabel=x, ylabel=y)


def line(ax, i, x, y, name=None, points=0, **opts):
    ax.plot(
        x,
        y,
        ls=ls[i],
        color=colors[i],
        label=name,
        marker=mk[i] if points else None,
        markevery=points or None,
        **opts,
    )


def save(fig, folder, name):
    folder.mkdir(exist_ok=True, parents=True)
    fig.savefig(
        folder / (name + ".pdf"),
        metadata={"CreationDate": None, "ModDate": None, "Creator": "Matplotlib"},
    )
    plt.close(fig)


def paths():
    out = Path(sys.argv[1])
    return lambda n: pd.read_csv(out / "results" / (n + ".csv")), out / "figures"
