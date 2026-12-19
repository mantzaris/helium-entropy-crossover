"""Resolution, calibration and independent response diagnostics."""

import numpy as np, pandas as pd
from helium_entropy.sources import write, RES, TEMPS, curve
from helium_entropy.physics import state, model, integrate, gauss, geometry, R
from helium_entropy.decisions import switch
from multiprocessing import Pool


def job(args):
    w, sigma, scale, order = args
    out = []
    for t in TEMPS:
        q, e, cut, weight = model(250, t)
        z = integrate(q, e * scale, t / 100, cut, width=w, sigma=sigma, order=order)
        if sigma:
            a, b, d = z.blurred
            tail = ((a + b)[[0, -1]] / z.N).sum()
            tailD = d[[0, -1]].sum() / d.sum()
            a, b = a[1:-1], b[1:-1]
        else:
            a, b = z.lo, z.hi
            tail = tailD = 0
        out.append(
            dict(
                width=w,
                sigma=sigma,
                scale=scale,
                order=order,
                t=t,
                logratio=np.log(b.max() / a.max()),
                count_outside=tail,
                mode_outside=tailD,
                fr=z.fr,
                rr=z.rr,
            )
        )
    d = pd.DataFrame(out)
    rec = switch(d.t / 100, d.logratio)
    return d, dict(
        width=w,
        sigma=sigma,
        scale=scale,
        order=order,
        max_tail=d.count_outside.max(),
        max_mode_tail=d.mode_outside.max(),
        **rec,
    )


def classes():
    rows = []
    for w in [2, 4, 16]:
        for t in TEMPS:
            q, e, cut, _ = model(250, t)
            z = state(250, t, w, details=True)
            n = np.zeros(len(z.E))
            for a, b in zip(e, e[1:]):
                n += (z.E >= min(a, b)) & (z.E < max(a, b))
            near = abs(z.E - z.E[z.hi.argmax()]) <= w / 256 * 2
            for category, idx in [
                ("edge", near),
                ("multiple", (n >= 2) & ~near),
                ("regular", (n == 1) & ~near),
                ("partial", (n == 0) & ~near),
            ]:
                rows.append(
                    dict(
                        t=t,
                        width=w,
                        group=category,
                        bins=int(sum(idx & (z.D > 0))),
                        var=z.var[idx].sum(),
                        cov=z.cov[idx].sum(),
                        mass=z.p[idx].sum(),
                    )
                )
    return rows


def run():
    jobs = [
        (w, a, 1.0, 12) for w in (2, 4, 16) for a in (0, 0.005, 0.02, 0.05, w / 512)
    ]
    jobs += [(w, 0.0, x, 32) for w in (2, 4, 16) for x in (0.999, 1.001)]
    jobs += [(w, 0.005, 1.0, 32) for w in (2, 4, 16)]
    with Pool(3) as pool:
        a, b = zip(*pool.map(job, jobs, chunksize=1))
    write(RES / "blur_states.csv", pd.concat(a))
    write(RES / "blur.csv", b)
    write(RES / "projection_classes.csv", classes())
    print(pd.DataFrame(b)[["width", "sigma", "scale", "order", "root"]])


if __name__ == "__main__":
    run()
