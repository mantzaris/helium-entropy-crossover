"""Serialize every plotted data series and store captions and provenance."""

from common import *

os.environ["SOURCE_DATE_EPOCH"] = "1797638400"
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 9.3,
        "axes.titleweight": "bold",
        "axes.titlepad": 7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#9db0bb",
        "axes.labelcolor": "#17364c",
        "axes.labelsize": 8.3,
        "text.color": "#13334a",
        "xtick.color": "#324c5c",
        "ytick.color": "#324c5c",
        "axes.grid": True,
        "grid.color": "#e0e9ed",
        "grid.linewidth": 0.5,
        "axes.axisbelow": True,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.frameon": False,
        "legend.fontsize": 7.35,
        "legend.handlelength": 1.8,
        "legend.columnspacing": 1,
        "legend.labelspacing": 0.22,
        "pdf.fonttype": 42,
        "lines.linewidth": 1.65,
        "lines.markersize": 4,
    }
)
colors = ["#006887", "#c74d23", "#00816c", "#784e99", "#384659", "#b57912", "#c82d67"]
marks = ["o", "s", "^", "D", "x", "v", "+"]


class Gallery:
    def __init__(self, out, tag):
        self.out = out
        self.tag = tag
        self.rows = []

    def D(self, n):
        p = self.out / "results" / (n + ".csv")
        self.sources[n] = digest(p)
        return pd.read_csv(p)

    def start(self, i, title):
        self.title = title
        self.id = f"{self.tag}-F{i:02d}"
        self.sources = {}
        self.data = []
        self.fig, self.axes = plt.subplots(
            2, 2, figsize=(7.45, 5.12), layout="constrained"
        )
        self.fig.get_layout_engine().set(
            w_pad=0.07, h_pad=0.05, hspace=0.047, wspace=0.03
        )
        self.fig.suptitle(
            self.id + "    " + title,
            fontsize=12,
            fontweight="bold",
            ha="left",
            x=0.016,
            color="#13354b",
        )
        return self

    def panel(self, i, title, x, y):
        self.i = i
        ax = self.axes.flat[i]
        ax.set_title("ABCD"[i] + "    " + title, loc="left")
        ax.set(xlabel=x, ylabel=y)
        self.ax = ax
        ax.ticklabel_format(useOffset=False, axis="both")
        return ax

    def draw(self, x, y, name, k=0, style="-", **kw):
        x, y = np.atleast_1d(x), np.atleast_1d(y)
        assert len(x) == len(y)
        self.data.extend(
            [
                dict(
                    panel="ABCD"[self.i],
                    series=name,
                    x=v,
                    y=w,
                    x_label=self.ax.get_xlabel(),
                    y_label=self.ax.get_ylabel(),
                )
                for v, w in zip(x, y)
            ]
        )
        self.ax.plot(x, y, style, color=colors[k], label=name, **kw)

    def finish(self, caption):
        d = self.out / "figures" / self.id
        d.mkdir(exist_ok=True, parents=True)
        for ext in ("pdf", "png"):
            self.fig.savefig(
                d / (self.id + "." + ext), dpi=310, metadata={"Title": self.title}
            )
        plt.close(self.fig)
        csv(d / "points.csv", self.data)
        desc = f"# {self.id} · {self.title}\n\n![{self.title}]({self.id}.png)\n\n{caption}\n\n[Vector PDF]({self.id}.pdf) · [Coordinates](points.csv) · [Provenance](metadata.json)\n\n"
        desc += " · ".join(f"[{s}](../../results/{s}.csv)" for s in self.sources)
        put(d / "README.md", desc + "\n")
        dump(
            d / "metadata.json",
            dict(
                inputs=self.sources,
                caption=caption,
                dpi=310,
                files=filesum(
                    d,
                    [d / "points.csv", d / (self.id + ".png"), d / (self.id + ".pdf")],
                ),
            ),
        )
        self.rows.append(
            dict(
                figure=self.id,
                title=self.title,
                points=len(self.data),
                sources=" ".join(self.sources),
                caption=caption,
            )
        )

    def index(self):
        csv(self.out / "results" / f"{self.tag}_figures.csv", self.rows)
        put(
            self.out / "figures/README.md",
            "# "
            + self.tag
            + " figures\n\n"
            + "\n\n".join(
                "## ["
                + r["figure"]
                + " · "
                + r["title"]
                + "]("
                + r["figure"]
                + "/)\n\n"
                + r["caption"]
                for r in self.rows
            )
            + "\n",
        )


def zero(ax):
    ax.axhline(0, color="#8598a2", linestyle=":", lw=1)


def legend(ax, n=1, loc="best"):
    ax.legend(ncols=n, loc=loc)
