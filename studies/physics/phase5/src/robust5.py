"""Follow-up minimax mixture and full crossed sensitivity validation.

This is a post-screen construction. The original sign failures are retained.
The mixture is fixed across every response model.
"""

from witness5 import *
from diagnose5 import tail_low
from scipy.interpolate import CubicSpline
from spectral import thermal
from independent import Smooth


def design():
    d = pd.read_csv(WORK / "sensitivity.csv")
    s = d[d.change.isin(["double", "half", "pchip", "logistic"])]
    h = pd.read_csv(WORK / "shifts.csv")
    cols = []
    par = json.loads((WORK / "selected.json").read_text())
    parents = ["shell_one", "shell_turn"]
    for name in parents:
        a = pd.concat([h[h.pair == name], s[s.pair == name].sort_values("change")])
        cols.append(np.r_[a.d0, -a.d50])
    A = np.column_stack(cols)
    z = linprog(
        [0, 0, -1],
        np.c_[-A, np.ones(len(A))],
        np.zeros(len(A)),
        A_eq=[[1, 1, 0]],
        b_eq=[1],
        bounds=[(0, 1), (0, 1), (None, None)],
        method="highs-ds",
    )
    assert z.success
    w = z.x[0]
    coeff = w * np.array(par[parents[0]]["coeff"]) + (1 - w) * np.array(
        par[parents[1]]["coeff"]
    )
    return dict(
        one_weight=w, turn_weight=1 - w, predicted_margin=z.x[-1], coeff=coeff.tolist()
    )


def blend():
    return realize("shell", json.loads((WORK / "robust.json").read_text())["coeff"])


def variant(arg):
    shape, width, response = arg
    q = data()[0]
    p, m = blend()
    if shape in [
        "sound238.2",
        "sound238.4",
        "hermite",
        "tail2.6",
        "tail2.206",
        "tail3.0",
    ]:
        _, p = tail_low(q, p, shape)
        q, m = tail_low(q, m, shape)
    fn = {"cubic": CubicSpline, "pchip": PchipInterpolator}.get(shape)
    functions = [fn(q, y) if fn else None for y in (p, m)]
    if fn:
        grid = np.arange(0.002, 2.206, 0.0002)
        # Check monotonicity through measured support, permitting the two extrema.
        for f in functions:
            assert np.count_nonzero(np.diff(np.sign(f(grid, 1)))) == 2
    results = []
    w = W * width
    for k in [0, 50]:
        roots = []
        err = []
        for y, f in zip([p, m], functions):
            if not k and fn:
                # Refined chords of the continuous interpolant, no rematching.
                def chk(r):
                    return crossing(q, y, w=w, n=12, kind=f, ref=r)["root"]

                low = chk(2)
                hi = chk(4)
            else:
                hi = root(
                    q,
                    y,
                    k,
                    w=w,
                    n=14,
                    ref=1.5,
                    kernel="normal" if response == "Gaussian" else "logistic",
                    interp=f,
                )["root"]
                low = crossing(
                    q,
                    y,
                    w=w,
                    s=0.001 * k,
                    k=response,
                    n=14,
                    ref=3,
                    kind=f if fn else "linear",
                )["root"]
            roots.append(hi)
            err.append(max(0.0000002, 1000 * abs(hi - low)))
        results.append((roots[0] - roots[1]) * 1e3)
        results.append(sum(err))
    a, b, c, d = results
    mat = np.stack(
        [
            heat(q, y, np.linspace(0.35, 0.85, 501), 10, interp=f)
            for y, f in zip((p, m), functions)
        ]
    )
    f = pair_loss(q, p, m, interp=functions)
    return dict(
        shape=shape,
        width=width,
        kernel=response,
        d0=a,
        error0=b,
        d50=c,
        error50=d,
        R=margin(a, c),
        lower_margin=min(a - b, -c - d),
        mesh501=1e6 * np.expm1(abs(np.log(mat[0] / mat[1])).max()),
        **f,
    )


def main():
    q = data()[0]
    par = design()
    dump("robust", par)
    p, m = blend()
    z = classes()["shell"][0]
    for a in [p, m]:
        assert curvature(q, a, z) < 1
    print(
        "weight", par["one_weight"], "prediction", par["predicted_margin"], flush=True
    )
    print(
        save("robust_interval", [dense(q, p, m, 288)]).to_string(index=False),
        flush=True,
    )
    check_series({"robust": (p, m, "shell")}, "robust")
    jobs = [
        (model, w, k)
        for model in ("linear", "pchip", "cubic")
        for w in [0.5, 1, 2]
        for k in ["Gaussian", "logistic"]
    ]
    jobs.extend(
        (m, 1, "Gaussian")
        for m in [
            "sound238.2",
            "sound238.4",
            "hermite",
            "tail2.6",
            "tail2.206",
            "tail3.0",
        ]
    )
    rows = []
    with Pool(int(os.getenv("P5_WORKERS", "3"))) as pool:
        for r in pool.imap(variant, jobs):
            rows.append(r)
            print(
                r["shape"],
                r["width"],
                r["kernel"],
                round(r["lower_margin"], 6),
                flush=True,
            )
    save("crossed", rows)
    # Full signed profile for the fixed mixture, with two direct orders.
    rec = []

    def value(sig):
        a, b = [root(q, y, sig, n=12)["root"] for y in (p, m)]
        return (a - b) * 1000

    y = [value(k) for k in CFG["track_mK"]]
    for k, d in zip(CFG["track_mK"], y):
        a, b = [crossing(q, z, s=0.001 * k, n=16, ref=3)["root"] for z in (p, m)]
        rec.append(
            dict(
                pair="robust",
                sigma=k,
                d_mK=d,
                uncertainty_mK=max(4e-7, abs(d - (a - b) * 1e3)),
            )
        )
    save("robust_profile", rec)
    contacts = []
    for l, h in zip(rec, rec[1:]):
        if l["d_mK"] * h["d_mK"] < 0:
            sig = brentq(value, l["sigma"], h["sigma"], xtol=1e-8)
            for k in [sig - 0.005, sig, sig + 0.005]:
                for side, v in [("plus", p), ("minus", m)]:
                    z = root(q, v, k, n=15, ref=2)
                    a = crossing(q, v, s=k * 0.001, n=16, ref=3)["root"]
                    contacts.append(
                        dict(
                            pair="robust",
                            sigma=k,
                            side=side,
                            alternate=a,
                            error_mK=abs(z["root"] - a) * 1e3,
                            **z,
                        )
                    )
    save("robust_contact", contacts)
    print("contacts", len(contacts) // 6, flush=True)


if __name__ == "__main__":
    main()
