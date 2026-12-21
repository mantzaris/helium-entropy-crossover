"""Same-pair response profiles, sign brackets and refinement diagnostics."""

from witness5 import *
from diagnose5 import tail_low
from scipy.optimize import brentq
import spectral


@lru_cache(None)
def bank():
    return examples()


def verified(arg):
    name, k = arg
    q = data()[0]
    p, m, cls = bank()[name]
    audits = []
    for z, side in [(p, "plus"), (m, "minus")]:
        r = root(q, z, k, n=11)
        if k in SIG:
            alt = spectral.crossing(q, z, s=k * 0.001, n=16, ref=3)
            fine = root(q, z, k, n=15, ref=1.5)
            r.update(
                alt=alt["root"],
                refined=fine["root"],
                alt_error_mK=(alt["root"] - r["root"]) * 1000,
                refine_error_mK=(fine["root"] - r["root"]) * 1000,
                center_low_error=alt["low"] - r["low_center"],
                center_high_error=alt["high"] - r["high_center"],
            )
            r["num_mK"] = max(abs(r["alt_error_mK"]), abs(r["refine_error_mK"]), 2e-7)
        audits.append(dict(pair=name, side=side, sigma=k, **r))
    shift = (audits[0]["root"] - audits[1]["root"]) * 1e3
    return audits, dict(
        pair=name,
        sigma=k,
        d_mK=shift,
        uncertainty_mK=sum(a.get("num_mK", np.nan) for a in audits),
    )


def refine(arg):
    name, l, h, typ = arg
    q = data()[0]
    p, m, cls = bank()[name]

    @lru_cache(None)
    def value(sig):
        return (root(q, p, sig, n=11)["root"] - root(q, m, sig, n=11)["root"]) * 1e3

    def checked(sig):
        obs = np.array([root(q, z, sig, n=14, ref=1.5)["root"] for z in [p, m]])
        other = np.array(
            [
                spectral.crossing(q, z, s=sig * 0.001, n=16, ref=3)["root"]
                for z in [p, m]
            ]
        )
        return (obs[0] - obs[1]) * 1e3, np.maximum(abs(obs - other) * 1e3, 2e-7).sum()

    if typ == "sign":
        contact = brentq(value, l, h, xtol=1e-7)
    else:
        opt = minimize_scalar(
            lambda s: abs(value(s)),
            bounds=(l, h),
            method="bounded",
            options={"xatol": 1e-4},
        )
        contact = opt.x
    # Resolve small reversals with two independent evaluations on both sides.
    eps = 0.001
    for eps in [0.001, 0.005, 0.02, 0.1]:
        left, dleft = checked(max(0, contact - eps))
        right, dright = checked(contact + eps)
        if (abs(left) > dleft and abs(right) > dright) or typ != "sign":
            break
    return dict(
        pair=name,
        type=typ,
        lo=l,
        hi=h,
        location=contact,
        d=value(contact),
        halfwidth=eps,
        left=left,
        right=right,
        left_error=dleft,
        right_error=dright,
        resolved=bool(left * right < 0 and abs(left) > dleft and abs(right) > dright),
    )


def sensitivity(arg):
    name, kind = arg
    q = data()[0]
    p, m, cls = bank()[name]
    w = W * {"half": 0.5, "double": 2}.get(kind, 1.0)
    modes = [0, 50]
    resp = "logistic" if kind == "logistic" else "Gaussian"
    if kind not in ["half", "double", "logistic", "pchip"]:
        _, p = tail_low(q, p, kind)
        q, m = tail_low(q, m, kind)
    fn = [PchipInterpolator(q, z) if kind == "pchip" else "linear" for z in (p, m)]
    row = dict(pair=name, change=kind)
    for k in modes:

        def result(n, ref):
            return np.array(
                [
                    spectral.crossing(
                        q, z, w=w, s=k * 0.001, n=n, ref=ref, k=resp, kind=f
                    )["root"]
                    for z, f in zip([p, m], fn)
                ]
            )

        a = result(10, 1)
        b = result(14, 2)
        row["d" + str(k)] = 1e3 * (b[0] - b[1])
        row["check" + str(k)] = np.maximum(1e3 * abs(b - a), 2e-7).sum()
    real = [None if isinstance(f, str) else f for f in fn]
    v = np.array([heat(q, z, TS, 10, f) for z, f in zip([p, m], real)])
    row["symmetric_ppm"] = np.expm1(max(abs(np.log(v[0] / v[1])))) * 1e6
    row.update(pair_loss(q, p, m, interp=real))
    row["R"] = margin(row["d0"], row["d50"])
    row["resolved_reversal"] = bool(
        min(abs(row["d0"]) - row["check0"], abs(row["d50"]) - row["check50"]) > 0
        and row["R"] > 0
    )
    return row


def compare_orders(x):
    j = int(x["id"])
    k = int(x["objective"][1:])
    q = data()[0]
    z = realize(x["family"], solver_data()[str(j)])
    rows = []
    for sign, y in zip(["plus", "minus"], z):
        for ref, n in [(1, 9), (2, 12), (3, 16)]:
            a = spectral.crossing(q, y, s=k * 0.001, n=n, ref=ref)
            b = root(q, y, k, n=n, ref=ref)
            rows.append(
                dict(
                    id=j,
                    k=k,
                    side=sign,
                    ref=ref,
                    n=n,
                    fft_low=a["low"],
                    direct_low=b["low_center"],
                    fft_high=a["high"],
                    direct_high=b["high_center"],
                    direct=b["root"],
                    fft=a["root"],
                    difference_mK=1e3 * (a["root"] - b["root"]),
                )
            )
    return rows


def track():
    tic = time.monotonic()
    q = data()[0]
    jobs = []
    for name in bank():
        jobs.extend((name, k) for k in CFG["track_mK"])
    with Pool(int(os.getenv("P5_WORKERS", "3"))) as pool:
        rows = []
        curves = []
        for j, (a, b) in enumerate(pool.imap(verified, jobs)):
            rows.extend(a)
            curves.append(b)
            if (j + 1) % 100 == 0:
                print(
                    "grid",
                    j + 1,
                    len(jobs),
                    round(time.monotonic() - tic, 1),
                    flush=True,
                )
        out = save("root_checks", rows)
        cur = save("profiles", curves)
        print(
            "max errors",
            abs(out[["alt_error_mK", "refine_error_mK"]]).max().to_dict(),
            flush=True,
        )
        work = []
        head = []
        for name, f in cur.groupby("pair", sort=False):
            x = f.sigma.values
            d = f.d_mK.values
            crossings = np.flatnonzero(d[:-1] * d[1:] < 0)
            for j in crossings:
                work.append((name, x[j], x[j + 1], "sign"))
            for j in range(1, len(x) - 1):
                if (
                    min(abs(d[j - 1]), abs(d[j + 1])) > abs(d[j])
                    and j not in crossings
                    and j - 1 not in crossings
                ):
                    work.append((name, x[j - 1], x[j + 1], "minimum"))
            h = dict(pair=name, brackets=len(crossings), min_abs=min(abs(d)))
            for k in SIG:
                row = f[f.sigma == k].iloc[0]
                h["d" + str(k)] = row.d_mK
                h["err" + str(k)] = row.uncertainty_mK
            h["R"] = margin(h["d0"], h["d50"])
            h["resolved"] = bool(
                h["R"] > 0
                and min(abs(h["d0"]) - h["err0"], abs(h["d50"]) - h["err50"]) > 0
            )
            head.append(h)
        print(
            save("shifts", head)[["pair", "d0", "d50", "R", "brackets"]]
            .round(6)
            .to_string(index=False),
            flush=True,
        )
        records = []
        for a in pool.imap(refine, work):
            records.append(a)
            print(
                "contact", a["pair"], round(a["location"], 6), a["resolved"], flush=True
            )
        save("contacts", records)
        jobs = [
            (name, kind)
            for name in bank()
            for kind in ["half", "double", "logistic", "pchip"]
        ]
        jobs.extend(
            (name, kind)
            for name in [
                "original",
                "D1",
                "uniform",
                "native_one",
                "smooth_turn",
                "shell_turn",
            ]
            for kind in [
                "sound238.2",
                "sound238.4",
                "hermite",
                "tail2.206",
                "tail2.6",
                "tail3.0",
            ]
        )
        save("sensitivity", list(pool.imap(sensitivity, jobs)))
        d = pd.read_csv(WORK / "continuous_verified.csv")
        ids = d[abs(d.score_error) > 1e-6].to_dict("records")
        save(
            "fft_refinement",
            [row for items in pool.imap(compare_orders, ids) for row in items],
        )


if __name__ == "__main__":
    track()
