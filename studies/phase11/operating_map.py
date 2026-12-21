"""Plot exact grid cells. No interpolation between operating conditions."""

import argparse
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.ticker import FormatStrFormatter

HERE = Path(__file__).resolve().parent


def draw(out):
    d = pd.read_csv(HERE / "results/settings.csv")
    linear = d[d.method == "linear"]
    panels = [
        (
            "(a)  External reading",
            "Scaled PCHIP, 0.640 K",
            d[d.method == "scaled"].retro_in == 0,
            "#21638c",
        ),
        ("(b)  Median misses", "Linear, one site", linear.median_mK > 1, "#a54212"),
        ("(c)  Two-site misses", "Linear, two sites", linear.two_mK > 1, "#a54212"),
    ]
    mpl.rcParams.update(
        {
            "font.size": 8.5,
            "font.family": "DejaVu Sans",
            "pdf.fonttype": 42,
            "axes.linewidth": 0.6,
            "axes.edgecolor": "#45576a",
            "text.color": "#152738",
        }
    )
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(6.89, 2.15))
    fig.subplots_adjust(bottom=0.24, top=0.74, left=0.104, right=0.99, wspace=0.105)
    for ax, (title, method, flag, color) in zip(axes, panels):
        ax.set_facecolor("#edf1f4")
        ax.text(0, 1.31, title, transform=ax.transAxes, weight="bold", fontsize=9)
        ax.text(0, 1.10, method, transform=ax.transAxes, fontsize=8)
        for i, line in enumerate(flag.to_numpy().reshape(21, 181)):
            edges = np.diff(np.r_[0, line, 0].astype(int))
            for l, r in zip(
                np.flatnonzero(edges == 1), np.flatnonzero(edges == -1), strict=True
            ):
                ax.add_patch(
                    Rectangle(
                        (0.975 + l * 0.05, 0.3975 + i * 0.005),
                        (r - l) * 0.05,
                        0.005,
                        linewidth=0,
                        facecolor=color,
                    )
                )
        ax.set(
            xlim=(0.975, 10.025),
            ylim=(0.3975, 0.5025),
            xticks=[1, 3, 5, 7, 9],
            yticks=[0.4, 0.425, 0.45, 0.475, 0.5],
        )
        ax.tick_params(length=2.5, pad=3)
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))
        ax.text(
            0.98,
            1.09,
            f"{flag.sum():,}",
            transform=ax.transAxes,
            ha="right",
            weight="bold",
            color=color,
            fontsize=8.2,
        )
    axes[0].set_ylabel("Start (K)", labelpad=3)
    fig.supxlabel("Pulse (mJ/mol)", y=0.01, fontsize=9)
    fig.savefig(out, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    draw(p.parse_args().output)
