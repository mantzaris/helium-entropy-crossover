"""Shared style and data export for the two Phase 6 figure sets."""

import os

os.environ["SOURCE_DATE_EPOCH"] = "1797638400"
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np, pandas as pd
from pathlib import Path
import json

navy = "#13354b"
cyan = "#007a72"
red = "#b64c25"
blue = "#276397"
gold = "#c28b1e"
muted = "#506779"
grid = "#dce4e7"
pale = "#e8f5f1"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.4,
        "axes.labelsize": 9.5,
        "axes.labelcolor": navy,
        "axes.edgecolor": "#92a8b0",
        "axes.titlecolor": navy,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "ytick.color": muted,
        "xtick.color": muted,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "text.color": navy,
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "legend.frameon": False,
        "legend.fontsize": 8.5,
        "lines.linewidth": 1.8,
        "lines.markersize": 4.2,
        "axes.linewidth": 0.7,
        "axes.axisbelow": True,
        "axes.unicode_minus": True,
        "savefig.facecolor": "white",
    }
)


def head(a, l, t, axis="y"):
    a.set_title(l + "   " + t, fontsize=10.4, fontweight="bold", loc="left", pad=10)
    if axis:
        a.grid(axis=axis, lw=0.55, color=grid)
    a.tick_params(length=3, width=0.7)


def zero(a, vertical=False, x=0):
    (a.axvline if vertical else a.axhline)(
        x, color=muted, ls=(0, (3, 3)), lw=0.95, zorder=1
    )


def fig(h=5.95, cols=2, rows=2, **kwargs):
    f, ax = plt.subplots(rows, cols, figsize=(8.4, h), layout="constrained", **kwargs)
    f.get_layout_engine().set(w_pad=0.075, h_pad=0.065, hspace=0.085, wspace=0.10)
    return f, np.atleast_1d(ax).ravel()


def marker(x):
    return f"{x:+.3f}".replace("-", "−")


def savefig(f, out, idx, title, desc, items, inputs, script):
    path = Path(out) / "figures" / idx
    path.mkdir(parents=True, exist_ok=True)
    table = pd.concat(
        [frame.assign(panel=str(panel)) for panel, frame in items], ignore_index=True
    )
    assert len(table) > 0 and table.panel.notna().all()
    table.to_csv(path / "points.csv", index=False, float_format="%.16g")
    meta = dict(
        figure=idx,
        title=title,
        caption=desc,
        points=len(table),
        inputs=inputs,
        script=script,
    )
    (path / "metadata.json").write_text(
        json.dumps(meta, sort_keys=True, indent=2, ensure_ascii=False) + "\n"
    )
    f.savefig(
        path / (idx + ".pdf"),
        metadata={
            "Title": title,
            "Creator": "Phase 6 research record",
            "Subject": desc,
        },
    )
    f.savefig(path / (idx + ".png"), dpi=380)
    plt.close(f)
    print(idx, len(table))
