from plotting import *
from bins import score, norm, seven
from mechanism import ramps
from matplotlib.colors import Normalize
from matplotlib.collections import PolyCollection

read, folder = paths()
s = read("switches")
d = read("native")
g = read("loss")
f, (a, b) = axes(h=2.75)
for i, t in enumerate([1, 1.5, 2, 5, np.inf]):
    r = g[g.order == t]
    line(a, i, r["T"], r.loss, r"$\infty$" if np.isinf(t) else f"{t:g}")
    a.scatter(r.loc[r.loss.idxmin(), "T"], 0, s=16, c=colors[i], marker=mk[i], zorder=4)
label(a, "(a)  Peak competition at 2.50 atm", "Temperature (K)", "Entropy loss (nats)")
a.set(xlim=(0.61, 1.03), ylim=(-0.012, 0.36))
a.legend(ncol=3, loc="upper right", columnspacing=0.7)
for i, p in enumerate([0.1, 2.5, 10, 20]):
    z = s[s.atm == p]
    x = np.r_[0, 1 - 1 / z.alpha, 1]
    y = np.r_[z.before.values[0], z.after, z.after.values[-1]]
    b.step(x, y, where="post", color=colors[i], ls=ls[i], label=f"{p:g} atm")
label(
    b,
    "(b)  All orders on a finite grid",
    r"Order $\alpha$  (axis $1-1/\alpha$)",
    "Maximizer (K)",
)
b.set_xticks([0, 1 / 3, 0.5, 0.8, 1], ["1", "1.5", "2", "5", r"$\infty$"])
b.legend(ncol=2, columnspacing=0.6)
save(f, folder, "migration")
f, (a, b) = axes(h=3.15)
boxes = []
heat = []
for p, r in s.groupby("atm"):
    x = np.r_[0, 1 - 1 / r.alpha, 1]
    y = np.r_[r.before.iloc[0], r.after]
    for l, h, v in zip(x, x[1:], y):
        boxes.append([(l, p - 0.22), (h, p - 0.22), (h, p + 0.22), (l, p + 0.22)])
        heat.append(v)
art = PolyCollection(boxes, array=np.array(heat), cmap="viridis", edgecolors="none")
a.grid(False)
a.set_facecolor("#e7e7e7")
a.add_collection(art)
a.set(xlim=(0, 1), ylim=(-0.22, 20.4), yticks=[0.1, 2.5, 5, 7, 10, 12, 15, 17, 20])
a.set_xticks([0, 1 / 3, 0.5, 0.8, 1], ["1", "1.5", "2", "5", r"$\infty$"])
label(a, "(a)  Maximizer (K)", r"Order $\alpha$", "Pressure label (atm)")
f.colorbar(art, ax=a, location="bottom", shrink=0.87, aspect=30, pad=0.03)
e = read("forecast").query("held==1")
for i, c in enumerate(("flat_mK", "err_mK")):
    r = e.groupby("order")[c].mean()
    line(b, i, 1 - 1 / r.index, r, ["Constant 0.80 K", "Two bands"][i], 5)
label(
    b,
    "(b)  Withheld odd labels",
    r"Order $\alpha$  (axis $1-1/\alpha$)",
    "Mean absolute error (mK)",
)
b.set_xticks([0, 1 / 3, 0.5, 0.8, 1], ["1", "1.5", "2", "5", r"$\infty$"])
b.legend(loc="upper left")
save(f, folder, "pressure")
f, (a, b) = axes(h=2.65)
for i, name in enumerate(["resolution", "frozen"]):
    r = read(name)
    g = r.groupby(["width", "phase", "kind"]).peak.agg(["first", "last"])
    z = (1000 * (g["first"] - g["last"])).groupby(level=0).agg(["min", "median", "max"])
    x = np.arange(5) + (i - 0.5) * 0.15
    a.errorbar(
        x,
        z["median"],
        yerr=[z["median"] - z["min"], z["max"] - z["median"]],
        fmt=mk[i],
        color=colors[i],
        capsize=3,
        label=["Moving grid", "Frozen"][i],
    )
a.set_xticks(range(5), ["3.91", "7.81", "15.63", "31.25", "62.5"])
label(a, "(a)  Sensitivity to binning", "Bin width (mK)", r"$T_1^*-T_\infty^*$ (mK)")
a.legend()
t = np.linspace(1.19, 1.62, 801)
p = norm([1, 1, 15] / np.expm1([1, 2, 4] / t[:, None]))
for i, j in enumerate([2, np.inf]):
    z = score(p, j)
    line(b, i, t, z.max() - z, [r"$\alpha=2$", r"$\alpha=\infty$"][i])
    b.axvline([1.37956572, 1 / np.log(2)][i], c=colors[i], ls=":", lw=1)
label(b, "(b)  Three Bose groups", r"$k_BT/E_1$", "Entropy loss (nats)")
b.legend()
save(f, folder, "reversal")
f, (a, b) = axes(h=2.6)
r = read("edges")
for i, n in enumerate([32, 512, 8192]):
    v = r[(r.beta == 0.5) & (r.n == n)]
    line(a, i, 1 - 1 / v.order, v.peak, str(n), 1)
    a.scatter(1 - 1 / v.order, v.pred, c=colors[i], s=14, marker="x")
a.set_xticks([0, 1 / 3, 0.5, 0.8, 1], ["1", "1.5", "2", "5", r"$\infty$"])
label(
    a,
    "(a)  Square-root edge",
    r"Order $\alpha$  (axis $1-1/\alpha$)",
    "Reduced temperature",
)
a.legend()
p = np.load("runs/phase4/private/p10.npy")[25:111]
for i, (l, h) in enumerate([(0.74, 0.97), (0.79, 0.82)]):
    z, R = ramps(p[round(l * 100) - 35], p[round(h * 100) - 35])
    line(b, i, z, R, f"{l:.2f}, {h:.2f} K")
b.axhline(0, c="black", lw=0.6)
b.set(xlim=(4.8, 10))
label(b, "(b)  Surprisal at 0.10 atm", "Surprisal (nats)", "Ramp difference (nats)")
b.legend()
save(f, folder, "diagnostics")
