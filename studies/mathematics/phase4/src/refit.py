"""Bounded substitute fits. Same solver and settings at both pressures.
No supplied coarse solver, path masks or fitted arrays are silently substituted.
"""

from phase4_core import *
from helium_entropy.forward import features
from helium_entropy.learned import Shape, Fit
from helium_entropy.library import Library, SHIFT
from helium_entropy.physics import integrate
from helium_entropy.trajectory import best, select, transform, polish, segments
from concurrent.futures import ProcessPoolExecutor
import argparse

T = np.arange(10, 121, 5)


def state(p, t):
    return integrate(*curve(p, t), t / 100, cut=1.1, width=4)


def train(p, method, anchors):
    d = []
    for t in range(10, 10 * anchors + 1, 10):
        z = state(p, t)
        ix = z.p >= 1e-13
        f = features(z.E[ix], z.D[ix] / z.D.sum(), "F7")
        d.append(
            (z.p[ix] / z.p[ix].sum(), f, np.full(sum(ix), 1 / (anchors * sum(ix))))
        )
    a, f, w = map(np.concatenate, zip(*d))
    w = np.sqrt(w[:, None])
    lib = Library(method, max(a), np.eye(dict(rbf=8, chebyshev=9, bspline=10)[method]))
    B = lib.basis(np.log1p(a / SHIFT) / lib.L, 0)
    lib = Library(method, max(a), np.linalg.lstsq(B * w, f * w, rcond=1e-9)[0])
    v = a - a.mean()
    lib.scale = -v @ lib.phi(a, 1) / (v @ v)
    return lib.center()


def run(args, spacing=5):
    T = np.arange(10, 121, spacing)
    p, k, anchors, limit = args
    info = dict(P=p, method=k, anchors=anchors, iteration_cap=limit)
    tic = time.monotonic()
    lib = train(p, k, anchors)
    shape = Shape(lib)
    fits = [Fit(state(p, t), shape, support="cut") for t in T]
    L = transform(lib)
    stages = []
    rows = []
    summary = []

    def record(seq, label):
        y = np.full(len(T), np.nan)
        ratios = y.copy()
        for i, (fit, o) in enumerate(zip(fits, seq)):
            row = dict(
                **info, step=label, t=T[i], validated=o is not None, n_bins=len(fit.p)
            )
            if o is not None:
                y[i] = o["score"]
                assert (
                    abs(tv(o["r"], fit.p) - o["q"][0]) < 1e-14
                    and abs(sum(o["r"]) - 1) < 1.01e-10
                )
                r = np.zeros(N)
                r[np.flatnonzero(fit.ix)] = o["r"]
                ratios[i] = height(r)[-1]
                q = o["q"]
                row.update(
                    score=y[i],
                    ratio=ratios[i],
                    TV=q[0],
                    window=q[1],
                    regional7=q[2],
                    height7=q[3],
                    regional12=q[4],
                    height12=q[5],
                    moment_residual=o["resid"],
                    kkt=o["kkt"],
                )
            rows.append(row)
        ix = maxima(T, y, spacing)
        peak = T[ix[np.argmax(y[ix])]] if len(ix) else np.nan
        roots = brackets(T, ratios, spacing)
        summary.append(
            dict(
                **info,
                step=label,
                validated=np.isfinite(y).sum(),
                top=peak,
                all_peaks=" ".join(map(str, T[ix])),
                first_root=roots[0]["root"] if roots else np.nan,
                n_crossings=len(roots),
                global_t=T[np.nanargmax(y)] if np.isfinite(y).any() else np.nan,
                TVmean=np.mean([o["q"][0] for o in seq if o is not None])
                if any(seq)
                else np.nan,
            )
        )

    n = len(T)
    base = [None] * n
    for label, ids in (
        ("center", range(n)),
        ("up", range(n)),
        ("down", reversed(range(n))),
    ):
        last = None
        sequence = [None] * n
        for i in ids:
            fit = fits[i]
            fit.d.theta = None
            o = fit.optimize(None if label == "center" else last, limit)
            sequence[i] = o
            if o is not None:
                last = o["b"]
            base[i] = best([base[i], o])
            stages.append(
                dict(
                    **info,
                    stage=label,
                    lo=T[i],
                    hi=T[i],
                    status=" ".join(map(str, o["log"])) if o else "rejected",
                    changed=np.nan,
                )
            )
        record(sequence, label)
    record(base, "baseline")
    caps = np.zeros((n, 6))
    layers = []
    for i, (fit, b) in enumerate(zip(fits, base)):
        if b is None or max(b["q"][:2]) >= 0.09999:
            layers.append([])
            continue
        caps[i] = 2 * b["q"]
        caps[i, :2] = np.minimum(caps[i, :2], 0.09999)
        near = [o["b"] for o in base[max(i - 2, 0) : i + 3] if o is not None]
        candidates = near + [
            (1 - x) * a + x * c
            for a, c in zip(near, near[1:])
            for x in (0.1, 0.25, 0.5, 0.75, 0.9)
        ]
        valid = []
        for beta in candidates:
            o = fit.evaluate(beta)
            if o is not None and np.all(o["q"] <= caps[i] + 1e-10):
                valid.append(o)
        layers.append(valid)
    chosen = select(layers, L)
    record(chosen, "graph")
    for j in range(2):
        for a, b in segments([bool(o) for o in chosen]):
            cuts = [a] + list(range(a + (2 if j else 5), b, 5)) + [b]
            for u, v in zip(cuts, cuts[1:]):
                before = chosen[u:v]
                outcome = polish(fits, chosen, caps, list(range(u, v)), L)
                stages.append(
                    dict(
                        **info,
                        stage="polish" + str(j + 1),
                        lo=T[u],
                        hi=T[v - 1],
                        status=str(outcome),
                        changed=sum(x is not y for x, y in zip(before, chosen[u:v])),
                    )
                )
        record(chosen, "pass" + str(j + 1))
    print(info, round(time.monotonic() - tic, 3), summary[-1], flush=True)
    return summary, rows, stages


def dense(args):
    return run(args, 1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--bench", action="store_true")
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--dense", action="store_true")
    opt = parser.parse_args()
    if opt.bench:
        run((1500, "rbf", 12, 24), 1 if opt.dense else 5)
    else:
        jobs = [
            (p, k, a, n)
            for a, n in [(12, 24), (21, 24), (12, 60)]
            for k in ["rbf", "bspline", "chebyshev"]
            for p in (250, 1500)
        ]
        if opt.dense:
            jobs = jobs[:6]
        with ProcessPoolExecutor(max_workers=opt.workers) as pool:
            groups = list(pool.map(dense if opt.dense else run, jobs))
        for name, blocks_ in zip(
            ["refits", "refit_states", "refit_stages"], zip(*groups)
        ):
            save(
                M,
                ("dense_" if opt.dense else "") + name,
                [row for b in blocks_ for row in b],
            )
