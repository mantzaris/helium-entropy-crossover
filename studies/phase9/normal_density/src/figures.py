from plotting import *
from shell import Map, field, read as inputs

read, folder = paths()


def pair(h=2.55):
    return axes(h=h, w=5.2)


g = field()
m = Map(g, 0.01)
k = np.linspace(1.5, 2.2, 2801)
e = g(k)
f, (a, b) = pair()
line(a, 0, k, e, "Composite")
a.plot(m.K(k), e, ls="--", c=colors[1], label="Moved", lw=1.15)
a.axhspan(8.7, 10.3, color=colors[0], alpha=0.075)
a.legend(loc="upper center", handlelength=1.6)
label(a, "(a)  Radial shear", r"$k$ ($\mathrm{\AA}^{-1}$)", "Energy (K)")
q = inputs(True)[0]
q = q[(q >= 1.5) & (q <= 2.2)]
b.plot(k, 1000 * (g(m.inverse(k)) - e), color=colors[0], lw=1.1)
b.scatter(
    q,
    1000 * (g(m.inverse(q)) - g(q)),
    s=4,
    c=colors[1],
    label="Measured sites",
    zorder=4,
)
b.axhline(0, color="black", lw=0.6)
b.legend(loc="lower left", handlelength=1)
label(b, "(b)  Fixed momentum", r"$k$ ($\mathrm{\AA}^{-1}$)", r"$\widetilde E-E$ (mK)")
save(f, folder, "dispersion")
d = read("shell_moments")
f, (a, b) = pair()
line(a, 0, d.E, d.volume, "Original")
a.scatter(
    d.E[::20],
    d.moved_volume[::20],
    s=12,
    facecolors="white",
    edgecolors=colors[1],
    label="Moved",
    zorder=3,
)
a.legend()
label(a, "(a)  Enclosed volume", "Threshold (K)", r"$V_0$ ($\mathrm{\AA}^{-3}$)")
v = read("response")
for i, s in enumerate([0.01, -0.01, 0.001, -0.001]):
    z = v[(v.case == "base") & (v.s == s)]
    line(b, i, z["T"], z.ppm, f"{s:+g}")
b.axhline(0, color="black", lw=0.5)
b.set_ylim(-360, 535)
b.legend(ncol=2, handlelength=1.6, columnspacing=0.55, loc="upper center")
label(b, "(b)  Normal response", "Temperature (K)", r"$\Delta\rho_n/\rho_n$ (ppm)")
save(f, folder, "response")
f, (a, b) = pair(2.7)
z = read("restrictions")
w = z[((z.case.isin(["base", "slope", "fixed"])) & (z.s == 0.01)) | (z.case == "cap10")]
for i, (interp, name) in enumerate(
    [("linear", "Chords"), ("pchip", "PCHIP"), ("cubic", "Cubic")]
):
    vals = (
        w[w.kind == interp]
        .set_index("case")
        .loc[["base", "slope", "fixed", "cap10"]]
        .ppm70
    )
    a.scatter(
        np.arange(4) + 0.15 * (i - 1),
        vals,
        color=colors[i],
        marker=mk[i],
        s=23,
        label=name,
    )
a.set_yscale("log")
a.set_ylim(0.002, 850)
a.set_xticks(range(4), ["Free", "Pin 1", "Pin 2", "Cap"])
a.legend(loc="lower left", ncol=2, columnspacing=0.6, handlelength=0.9)
label(a, "(a)  Restrictions", "", "Response at 0.70 K (ppm)")
z = read("anchor_bound")
z = z[z.cap == 10]
line(b, 0, z["T"], z.absolute_ppm, "Direct")
line(b, 1, z["T"], z.centered_ppm, "Centered")
label(b, "(b)  Coincident anchors", "Temperature (K)", "Conditional bound (ppm)")
b.legend()
save(f, folder, "anchors")
f, (a, b) = pair()
p = read("triple")
for i in range(3):
    line(a, i, p.E, p[f"dk{i + 1}"] * 1000, f"Arm {i + 1}")
a.legend(loc="upper left", handlelength=1.3)
a.set_ylim(-0.2, 1.85)
label(a, "(a)  Three inverse arms", "Energy (model units)", r"$10^3\Delta k$")
d = read("sharpness")
for i, j in enumerate([1, 2, 3, 4]):
    q = d[d.m == j]
    line(b, i, q.h, q.err, f"$m={j}$", 1)
b.set_xscale("log")
b.set_yscale("log")
b.legend(loc="lower right", handlelength=1.5, fontsize=7)
label(b, "(b)  Coalescing steps", "Half-width in $x$", "Moment error")
save(f, folder, "branches")
