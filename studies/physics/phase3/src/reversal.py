from spectral import *


def build(label):
    P = 0
    amp = 0.65
    anchor = 0.85
    model = "linear"
    kernel = "Gaussian"
    step = 1
    gap = 0.0
    change = 0.0
    if label.startswith("amp"):
        amp = float(label[3:])
    if label.startswith("anchor"):
        anchor = float(label[6:])
    if label.startswith("stride"):
        step = int(label[6:])
    if label.startswith("pressure"):
        P = int(label[8:])
    if label.startswith("gap"):
        gap = float(label[3:])
    if label.startswith("curve"):
        change = float(label[5:])
    if label in ("pchip", "smooth", "quartic"):
        model = label
    if label in ("Laplace", "logistic", "skew"):
        kernel = label
    q, e = grid(P)
    ix = np.unique(np.r_[np.arange(0, len(q), step), len(q) - 1])
    q, e = q[ix], e[ix]
    i, j = split(q, e)
    u = q - q[j]
    if model in ("smooth", "quartic"):
        # physical coordinate local polynomial and C2 blending, independent of roots
        r = abs(u) < 0.12
        coeff = np.polyfit(u[r], e[r], 4 if model == "quartic" else 2)
        v = np.clip((abs(u) - 0.065) / 0.045, 0, 1)
        a = v**3 * (10 - 15 * v + 6 * v**2)
        e = a * e + (1 - a) * np.polyval(coeff, u)
        j = split(q, e)[1]
    e = e + np.exp(-((u / 0.22) ** 4)) * (gap + change * (e - e[j]))
    group = []
    for sign in (-1, 1):
        y, c = compensated(q, e, amp * sign, anchor)
        kind = {
            "pchip": PchipInterpolator,
            "smooth": CubicSpline,
            "quartic": CubicSpline,
        }.get(model)
        fn = kind(q, y) if kind else "linear"
        group.append((q, y, fn, c))
    return group, kernel, e


def run(job):
    label, k, s = job
    group, kernel, e = build(label)
    row = dict(case=label, k=k, sigma=s)
    for side, (q, y, fn, c) in zip(["minus", "plus"], group):
        z = crossing(
            q, y, k / 256, s / 1000, kernel, fn, n=18 if kernel == "Laplace" else 10
        )
        row.update({side + "_" + key: float(value) for key, value in z.items()})
    row["delta"] = 1000 * (row["plus_root"] - row["minus_root"])
    return row


def refine(job):
    label, k, l, r = job
    f = lambda s: run((label, k, s))["delta"]
    z = brentq(f, l, r, xtol=1e-6)
    return dict(
        case=label,
        k=k,
        left=l,
        right=r,
        critical=z,
        slope=(f(z + 0.02) - f(z - 0.02)) / 0.04,
        check=f(z),
    )


def main():
    labels = [
        "native",
        "amp.15",
        "amp.4",
        "anchor.65",
        "anchor.75",
        "stride2",
        "stride5",
        "stride10",
        "gap-.05",
        "gap.05",
        "curve-.15",
        "curve.15",
        "pchip",
        "smooth",
        "quartic",
        "Laplace",
        "skew",
        "logistic",
        "pressure250",
        "pressure1000",
        "pressure2000",
    ]
    jobs = [
        (l, k, s)
        for l in labels
        for k in (CFG["k"] if l == "native" else [4])
        for s in (
            CFG["sigma_mK"]
            if l == "native"
            else [0, 5, 10, 15, 20, 25, 30, 35, 40, 50, 60, 75, 100]
        )
    ]
    rows = pd.DataFrame(batch(run, jobs, "reversal", 5))
    csv(OUT / "reversal.csv", rows)
    jobs = []
    for (label, k), g in rows.groupby(["case", "k"]):
        d = g.delta.to_numpy()
        x = g.sigma.to_numpy()
        for i in np.flatnonzero(d[1:] * d[:-1] < 0):
            jobs.append((label, int(k), float(x[i]), float(x[i + 1])))
    csv(OUT / "crossings.csv", batch(refine, jobs, "zeros", 4))
    records = []
    profile = []
    for l in labels:
        group, kernel, e = build(l)
        values = []
        for side, (q, y, fn, c) in zip([-1, 1], group):
            values.append(thermal(q, y, kind=fn, n=12))
            if l == "native":
                _, j = split(q, e)
                for x, a, b in zip(q, e, y):
                    if abs(x - q[j]) <= 0.15:
                        profile.append(
                            dict(
                                side=side,
                                q=x,
                                shift=1000 * (b - a),
                                relative_gap=1000 * (b - e[j]),
                            )
                        )
        a, b = values
        for t, r, s in zip(Tobs, a, b):
            records.append(
                dict(
                    case=l,
                    T=t,
                    cv_ppm=1e6 * (s[0] / r[0] - 1),
                    rho_ppm=1e6 * (s[1] / r[1] - 1),
                    cv_minus=r[0],
                    cv_plus=s[0],
                    rho_minus=r[1],
                    rho_plus=s[1],
                    cminus=group[0][-1],
                    cplus=group[1][-1],
                )
            )
    csv(OUT / "bulk_pairs.csv", records)
    csv(OUT / "profiles.csv", profile)


if __name__ == "__main__":
    main()
