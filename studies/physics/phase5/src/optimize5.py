"""Multistart sequential linear programs for the two fully nonlinear spectra."""

from shell5 import *
from catalog5 import catalogue, margin
from scipy.special import ndtr
from multiprocessing import Pool
import time

os.environ.setdefault("PHASE3_OUT", str(WORK.parent / "phase3_import"))
from spectral import crossing

GRID = [
    ("native", 8.0, 5.0),
    ("native", 7.0, 5.0),
    ("smooth", 4.0, 6.0),
    ("smooth", 3.5, 5.5),
    ("shell", 3.5, 6.0),
]
OBJECTIVES = ["S0", "S5", "S20", "S50", "R"]
STARTS = ["best_fit", "previous", "catalogue", "random"]


def log_mass_gradient(q, e, B, t, x, s):
    if s:
        p, u, w = nodes(q, e, 8, 2.1 * s)
        ix = abs(u - x) < 11 * s + W / 2
        p, u, w = p[ix], u[ix], w[ix]
        a, b = (x + W / 2 - u) / s, (x - W / 2 - u) / s
        f = ndtr(a) - ndtr(b)
        D = (np.exp(-b * b / 2) - np.exp(-a * a / 2)) / (s * np.sqrt(2 * np.pi))
    else:
        l, h = x - W / 2, x + W / 2
        a, b = e[:-1], e[1:]
        # Treat an active left limit as [l,h), otherwise (l,h].
        near = abs(e - l) < 1e-9
        other = abs(e - h) < 1e-9
        boundary = (
            B[np.argmin(abs(e - l))]
            if near.any()
            else (B[np.argmin(abs(e - h))] if other.any() else np.zeros(B.shape[1]))
        )
        left_limit = np.any(near[:-1] & (a == b))
        hit = (
            (a >= l - 1e-10) & (a < h - 1e-10)
            if left_limit
            else (a > l + 1e-10) & (a <= h + 1e-10)
        )
        i = np.where(
            ((np.minimum(a, b) < h) & (np.maximum(a, b) > l) & (a != b))
            | ((a == b) & hit)
        )[0]
        z, g = rule(8)
        d = np.diff(e)[i]
        f = np.where(d == 0, 1, d)
        ll = np.clip((l - e[i]) / f, 0, 1)
        hh = np.clip((h - e[i]) / f, 0, 1)
        ll[d == 0] = 0
        hh[d == 0] = 1
        p = (
            q[i, None] + (ll[:, None] + (hh - ll)[:, None] * z) * np.diff(q)[i, None]
        ).ravel()
        u = np.interp(p, q, e)
        w = p * p * (abs(hh - ll)[:, None] * np.diff(q)[i, None] * g).ravel()
        f, D = 1.0, 0.0
    X = np.stack([np.interp(p, q, v) for v in B.T], axis=1)
    n = 1 / np.expm1(u / t)
    G = (w * n * (D - f * (n + 1) / t)) @ X
    if not s:
        for edge, sign in [(l, -1), (h, 1)]:
            i = np.where(
                (np.minimum(a, b) < edge - 1e-10) & (np.maximum(a, b) > edge + 1e-10)
            )[0]
            frac = (edge - e[i]) / np.diff(e)[i]
            pos = q[i] + frac * np.diff(q)[i]
            value = B[i] + frac[:, None] * np.diff(B, axis=0)[i]
            G += (
                sign
                * (pos**2 * abs(np.diff(q)[i] / np.diff(e)[i]) / np.expm1(edge / t))
                @ (boundary - value)
            )
    return G / np.sum(w * n * f)


@lru_cache(maxsize=1500)
def evaluate(name, coeff, k):
    q = data()[0]
    e, B = classes()[name]
    y = e + B @ np.array(coeff)
    res = crossing(q, y, s=k * 0.001, n=9)
    grad = [
        log_mass_gradient(q, y, B, res["root"], res[key], k * 0.001)
        for key in ("low", "high")
    ]
    return 1000 * res["root"], (grad[0] - grad[1]) * 1000 / res["rate"]


def scores(name, A, obj):
    terms = []
    for k, s in [(0, 1), (50, -1)] if obj == "R" else [(int(obj[1:]), 1)]:
        (u, g), (v, h) = [evaluate(name, tuple(a), k) for a in A]
        terms.append((s * (u - v), s * np.r_[g, -h]))
    return terms


@lru_cache(maxsize=600)
def linearize(name, coeff):
    q = data()[0]
    e, B = classes()[name]
    y = e + B @ np.array(coeff)
    t, u, w, g = adopted()
    v, J = derivative(q, y, B, np.r_[TS, t], 4)
    return (
        np.log(v[:51]),
        J[:51] / v[:51, None],
        (v[51:] + saturation(t)) / u - 1,
        J[51:] / u[:, None],
    )


def propose(name, A, box, budget, terms, at, trust):
    q, _, x, y, s = data()
    t, u, w, g = adopted()
    e, B = classes()[name]
    d = len(A[0])
    # two vectors, their unsigned majorants, common calibration variables, score
    n = 4 * d + 3
    rows = []
    rhs = []

    def add(mat, b):
        rows.append(np.atleast_2d(mat))
        rhs.append(np.atleast_1d(b))

    def both(mat, b, v):
        add(mat, v - b)
        add(-mat, v + b)

    M = np.eye(n)
    add(M[: 2 * d] - M[2 * d : 4 * d], np.zeros(2 * d))
    add(-M[: 2 * d] - M[2 * d : 4 * d], np.zeros(2 * d))
    add(M[2 * d : 4 * d].reshape(2, d, n).sum(1), np.ones(2) * (1 - 1e-8))
    for value, G in terms:
        row = M[-1].copy()
        row[: 2 * d] = -G
        add(row, value - G @ at.ravel())
    f = e[np.searchsorted(q, x)] / MU - y
    P = B[np.searchsorted(q, x)] / MU
    ok = abs(f) + abs(P).max(1) + 0.5 > (s - 0.5) * (box[0] - 1e-7)
    Y = []
    for j, a in enumerate(A):
        block = slice(j * d, j * d + d)
        Z = np.zeros((len(x), n))
        Z[:, block] = P
        Z[:, -3] = -0.5
        both(Z[ok], f[ok], (s[ok] - 0.5) * (box[0] - 1e-7))
        v, G, c, J = linearize(name, tuple(a))
        Z = np.zeros((len(c), n))
        Z[:, block] = J
        Z[:, -2] = -0.0025
        both(Z, c - J @ a, (w - 0.0025) * (box[1] - 1e-6))
        Y.append((v - G @ a, G))
    mat = np.zeros((len(TS), n))
    mat[:, : 2 * d] = np.c_[Y[0][1], -Y[1][1]]
    both(
        1e6 * mat,
        1e6 * (Y[0][0] - Y[1][0]),
        np.full(len(TS), 1e6 * np.log1p(budget * 1e-6) * 0.9995),
    )
    bnd = (
        [(max(-1, v - trust), min(1, v + trust)) for v in at.ravel()]
        + [(0, 1)] * (2 * d)
        + [(-1, 1)] * 2
        + [(None, None)]
    )
    fit = linprog(
        -M[-1],
        np.vstack(rows),
        np.concatenate(rhs),
        bounds=bnd,
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-8,
            "dual_feasibility_tolerance": 1e-8,
        },
    )
    if fit.success:
        return fit.x[: 2 * d].reshape(2, d), fit.status
    return A, fit.status


def assess(name, A, direct=False):
    q, _, x, y, s = data()
    e, B = classes()[name]
    Z = e + A @ B.T
    if direct:
        for z, a in zip(Z, A):
            amp, slope = physical(q, e, z)
            assert amp <= 0.009000001 and slope <= 0.700001 and sum(abs(a)) < 1.0000001
            if name == "shell":
                assert curvature(q, z, e) < 1.0001
        f = pair_loss(q, *Z)
        v = np.log(np.array([heat(q, z, TS, 10) for z in Z]))
    else:
        r = Z[:, np.searchsorted(q, x)] / MU - y
        v, _, c, _ = map(np.stack, zip(*(linearize(name, tuple(a)) for a in A)))
        f = metrics(r, c, 0, 1)
    return np.array([f["E"], f["C"], 1e6 * np.expm1(abs(v[0] - v[1]).max())], float)


def initialize(name, box, budget, obj, seed):
    if name == "shell":
        fit = json.loads((WORK / "shell_fit_parameters.json").read_text())[
            "common_both"
        ]
    else:
        fit = json.loads((WORK / "fit_parameters.json").read_text())[
            name + "_common_both"
        ]
    A = catalogue()[0]
    a = np.array(fit)
    if seed == "best_fit":
        return np.array([a, a])
    if seed == "previous":
        coeff = json.loads((WORK / "benchmark_parameters.json").read_text())["uniform"][
            "coeff"
        ]
        return np.stack([coeff, -np.array(coeff)])
    if seed == "catalogue":
        v = pd.read_csv(
            WORK / ("pairs_" + ("smooth" if name == "shell" else name) + ".csv")
        )
        metric = v.R if obj == "R" else abs(v["d" + obj[1:]])
        v = v[(v.ppm <= budget) & (v.E <= box[0]) & (v.C <= box[1])]
        if len(v) and metric.loc[v.index].max() > 1e-6:
            best = v.loc[metric.loc[v.index].idxmax()]
            return A[[int(best.left), int(best.right)]]
        return A[[127, 142]]
    rng = np.random.default_rng(CFG["seed"] + OBJECTIVES.index(obj) * 13 + int(budget))
    a = rng.normal(size=(2, 11))
    return a / abs(a).sum(1, keepdims=True)


def job(arg):
    name, l, h, budget, obj, seed = arg
    box = (l, h)
    A = initialize(name, box, budget, obj, seed)
    bound = np.array([l, h, budget])
    history = []
    best = -np.inf
    answer = None
    trust = 2.0
    failures = []
    for step in range(6):
        terms = scores(name, A, obj)
        if min(-v for v, g in terms) > min(v for v, g in terms):
            A = A[::-1].copy()
            terms = scores(name, A, obj)
        value = min(v for v, g in terms)
        est = assess(name, A)
        good = bool(np.all(est <= bound))
        if good and value > best:
            actual = assess(name, A, True)
            if np.all(actual <= bound):
                best = value
                answer = A.copy()
                loss = actual.tolist()
        history.append([float(value), *map(float, est), good])
        if step == 5:
            break
        old = A.copy()
        start = A.copy()
        # Re-linearize the three nonlinear thermal constraints, holding
        # the objective plane fixed while restoring primal feasibility.
        for inner in range(5):
            A, flag = propose(name, A, box, budget, terms, start, trust)
            if flag:
                failures.append([step, inner, flag])
                break
            if np.all(assess(name, A) <= bound):
                break
        if flag or np.max(abs(A - old)) < 1e-6:
            break
        trust = max(0.03, trust * 0.52)
    result = dict(
        family=name,
        Elim=l,
        Clim=h,
        budget=budget,
        objective=obj,
        start=seed,
        steps=len(history),
        lp_failures=len(failures),
        feasible=answer is not None,
        raw_initial=history[0][0],
        initial_pass=history[0][-1],
    )
    if answer is not None:
        result.update(
            score=float(best), E=loss[0], C=loss[1], ppm=loss[2], coeff=answer.tolist()
        )
    return result, history, failures


def run():
    jobs = [
        (*box, p, obj, seed)
        for box in GRID
        for p in (1, 10, 100)
        for obj in OBJECTIVES
        for seed in STARTS
    ]
    rows = []
    coeff = {}
    steps = []
    clock = time.monotonic()
    with Pool(int(os.getenv("P5_WORKERS", "3"))) as pool:
        for i, (result, progress, failures) in enumerate(pool.imap(job, jobs)):
            if "coeff" in result:
                coeff[str(i)] = result.pop("coeff")
            rows.append(dict(id=i, **result))
            for j, (value, l, h, b, ok) in enumerate(progress):
                steps.append(
                    dict(
                        id=i,
                        step=j,
                        linearization_score=value,
                        E=l,
                        C=h,
                        ppm=b,
                        passed=ok,
                        flags=" ".join(str(k[2]) for k in failures if k[0] == j),
                    )
                )
            if (i + 1) % 10 == 0:
                print(
                    i + 1,
                    "/",
                    len(jobs),
                    "achieved",
                    sum(r["feasible"] for r in rows),
                    round(time.monotonic() - clock, 1),
                    flush=True,
                )
    d = save("starts", rows)
    save("iterations", steps)
    dump("continuous_parameters", coeff)
    win = d.loc[
        d[d.feasible]
        .groupby(["family", "Elim", "Clim", "budget", "objective"])
        .score.idxmax()
    ]
    save("continuous_best", win)
    print(
        win.pivot(
            index=["family", "Elim", "Clim", "budget"],
            columns="objective",
            values="score",
        ).round(5)
    )


if __name__ == "__main__":
    run()
