"""Planted paths. One path per draw, no independence assumption across its states."""

from certificates import *
from multiprocessing import Pool
from scipy.optimize import minimize
from scipy.stats import binomtest


def dtrue(x, d):
    return 0.5 - d / 6 - (1 - d) * x - d * x * x


def G(x, d):
    return (0.5 - d / 6) * x - (1 - d) * x * x / 2 - d * x**3 / 3


def sample(f, w, d):
    cost = f @ w

    def vec(a):
        y = np.maximum(0, a - cost)
        return 2 * y / (1 - d + np.sqrt(np.maximum(0, (1 - d) ** 2 + 4 * d * y)))

    root = brentq(lambda a: sum(vec(a)) - 1, min(cost), min(cost) + 1, xtol=1.0e-15)
    p = vec(root)
    return p, np.r_[0.5 - d / 6 - root, w]


def forward(p, f, d):
    if min(p) <= 0:
        return np.nan, np.nan
    from scipy.linalg import null_space

    Z = null_space(f.T)
    if not Z.size:
        return 0.0, 0.0
    # Solve in the original primal coordinates from a different feasible start
    q = p + 0.35 * min(p) * Z[:, 0] / np.max(abs(Z[:, 0]))
    result = minimize(
        lambda x: -sum(G(x, d)),
        q,
        method="SLSQP",
        jac=lambda x: -dtrue(x, d),
        bounds=[(0, 1)] * len(p),
        constraints={
            "type": "eq",
            "fun": lambda y: f.T @ (y - p),
            "jac": lambda y: f.T,
        },
        options={"ftol": 1e-14, "maxiter": 150},
    )
    return abs(result.fun + sum(G(p, d))), max(abs(f.T @ (result.x - p)))


def generate(n, k, num, irregular, d, rng, mode):
    E = np.linspace(-1, 1, n)
    if irregular:
        E = np.sort(rng.uniform(-1, 1, n))
        E = 2 * (E - E[0]) / (E[-1] - E[0]) - 1
    f = np.vander(E, k + 1, increasing=True)
    out = []
    multipliers = []
    scale = rng.uniform(0.1, 0.29)
    for j, u in enumerate(np.linspace(-1, 1, num)):
        if mode == 1:
            u += 0.32
        w = (
            np.array(
                [u]
                + ([0.55 * np.cos(j * 0.72 + rng.random() * 0.15)] if k == 2 else [])
            )
            * scale
            / n
        )
        p, v = sample(f[:, 1:], w, d)
        if mode == 2 and j == num - 1:
            p = out[0]
            v = multipliers[0]
        assert min(p) > 0 and abs(sum(p) - 1) < 1e-11
        out.append(p)
        multipliers.append(v)
    return np.array(out), f, np.array(multipliers)


def core(P, d, save=False):
    x, c = counts(P)
    g = G(x, d)
    scores = G(P, d).sum(1)
    l, u = box(x, dtrue(x, d), means=1 + d * (x[:-1] + x[1:] - 1))
    tol = 1e-10
    assert np.all(np.diff(g) >= l - 1e-12) and np.all(np.diff(g) <= u + 1e-12)
    assert np.max(abs(c @ np.diff(g) - scores)) < tol
    m = len(P)
    lo = np.zeros((m, m))
    hi = lo.copy()
    err = 0
    rows = []
    for i, j in itertools.combinations(range(m), 2):
        b = c[i] - c[j]
        hi[i, j], v = greedy(b, l, u)
        lo[i, j] = -greedy(-b, l, u)[0]
        lo[j, i] = -hi[i, j]
        hi[j, i] = -lo[i, j]
        diff = scores[i] - scores[j]
        assert lo[i, j] - tol <= diff <= hi[i, j] + tol
        if save:
            value, bound, V, Z = lp(b, l, u)
            err = max(err, abs(value - hi[i, j]))
            assert abs(value - hi[i, j]) < 1e-8
            rows.append(
                dict(
                    i=i,
                    j=j,
                    true=diff,
                    low=lo[i, j],
                    high=hi[i, j],
                    lp=value,
                    dual=bound,
                    gap=bound - value,
                )
            )
    rec = []
    best = max(scores)
    dual = 0
    win = []
    for i in range(m):
        if not save and min(hi[i]) < -tol:
            continue
        r, b, v, y = lp(c[i] - np.delete(c, i, 0), l, u)
        if b >= -tol:
            win.append(i)
        if scores[i] >= best - tol:
            assert b >= -2 * tol
        dual = max(dual, b - r)
        rec.append(
            dict(
                i=i,
                lower=r,
                upper=b,
                gap=b - r,
                true=scores[i],
                planted=scores[i] >= best - tol,
            )
        )
    assert win
    I = np.triu_indices(m, 1)
    width = hi - lo
    rank = np.argsort(np.argsort(-scores))
    shifts = np.maximum(rank - (hi < -tol).sum(1), (lo < tol).sum(1) - 1 - rank)
    return (
        dict(
            width=width[I].mean(),
            maxwidth=width.max(),
            bias=np.mean(abs((lo + hi)[I] / 2 - (scores[:, None] - scores)[I])),
            forced=np.mean((lo[I] > tol) | (hi[I] < -tol)),
            winners=len(win),
            candidate=" ".join(map(str, win)),
            rank_outer=shifts.max(),
            dual_gap=dual,
            planted_top=np.argmax(scores),
            planted_ties=np.sum(scores >= best - tol),
            error=err,
            knots=len(x),
        ),
        rows,
        rec,
    )


def small(out):
    rng = np.random.default_rng(27019)
    stats = []
    cl = []
    winners = []
    supports = {}
    cones = []
    saved = []
    for j in range(120):
        n = 3 + j % 6
        m = 2 + j % 5
        d = [-0.45, 0, 0.45][j // 6 % 3]
        P, f, v = generate(n, 1 if n == 3 else 1 + (j // 6) % 2, m, True, d, rng, j % 3)
        r, rows, ws = core(P, d, True)
        X, C = counts(P)
        l, u = box(X, dtrue(X, d), means=1 + d * (X[:-1] + X[1:] - 1))
        # One latent contrast per independent system; independent primal recovery on a planted state.
        c = np.eye(m)[0] - np.eye(m)[1]
        a = conic(P, [f] * m, c)
        supports[str(j)] = a
        err, res = forward(P[0], f, d)
        exact = sum(G(P[0], d)) - sum(G(P[1], d))
        if np.isfinite(a["upper"]):
            assert a["upper"] + 1e-8 >= exact
        stats.append(
            dict(case=j, n=n, states=m, delta=d, fit_error=err, moment_err=res, **r)
        )
        cl.extend([dict(case=j, **z) for z in rows])
        winners.extend([dict(case=j, **z) for z in ws])
        cones.append(
            dict(case=j, truth=exact, **{k: y for k, y in a.items() if np.isscalar(y)})
        )
        saved.append(dict(case=j, P=P, F=f, lambda_=v))
    dump(out / "small_inputs.json", saved)
    dump(out / "small_witnesses.json", supports)
    csv(out / "small.csv", stats)
    csv(out / "small_cone.csv", cones)
    csv(out / "contrasts.csv", cl)
    csv(out / "winners.csv", winners)
    # Nonmonotone means. Signs of the required first differences conflict.
    bad = []
    for j in range(20):
        p = np.array([0.15 + j * 0.002, 0.55 - j * 0.002, 0.30])
        f = np.c_[np.ones(3), np.arange(3.0)]
        value = mineps([p], [f])
        lower = 0.5 * (2 * p[1] - p[0] - p[2]) / 4
        assert value >= lower - 1e-9
        bad.append(dict(case=j, p0=p[0], p1=p[1], p2=p[2], epsilon=value, proof=lower))
    csv(out / "impossible.csv", bad)
    return [
        "small.csv",
        "small_inputs.json",
        "small_witnesses.json",
        "small_cone.csv",
        "contrasts.csv",
        "winners.csv",
        "impossible.csv",
    ]


def pathjob(job):
    n, k, irr, rep = job
    seed = 27019 + 100000 * n + 1000 * k + irr * 100 + rep
    rng = np.random.default_rng(seed)
    d = [-0.45, 0, 0.45][rep % 3]
    P, f, v = generate(n, k, 9, irr, d, rng, (rep // 3) % 3)
    r, _, w = core(P, d)
    S = G(P, d).sum(1)
    a = np.sort(P, axis=1)[:, ::-1].cumsum(1)
    crosses = sum(
        (min(x - y) < -1e-12 and max(x - y) > 1e-12)
        for x, y in itertools.combinations(a, 2)
    )
    assert np.max(abs(dtrue(P, d) - v @ f.T)) < 1e-12
    return dict(
        n=n,
        k=k,
        irregular=irr,
        rep=rep,
        seed=seed,
        delta=d,
        crossing=crosses,
        regime=(rep // 3) % 3,
        **r,
    ), dict(
        seed=seed,
        P=P,
        multipliers=v,
        F=f,
        moments=P @ f,
        scores=S,
        ranking=np.argsort(-S),
    )


def paths(out):
    jobs = list(itertools.product([8, 32, 128], [1, 2], [False, True], range(30)))
    with Pool(4) as pool:
        start = time.time()
        first = pool.map(pathjob, jobs[:10])
        print(
            "10 path pilot",
            time.time() - start,
            "s, child KiB",
            resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
            flush=True,
        )
        v = first + pool.map(pathjob, jobs[10:])
    csv(out / "paths.csv", [r for r, j in v])
    dump(out / "planted.json", [j for r, j in v])
    return ["paths.csv", "planted.json"]


def reserve(out):
    rng = np.random.default_rng(27019)
    # Irregular graph nodes with degree and distance to the fixed origin. Piecewise excess curvature.
    edges = np.array([0, 0.071, 0.149, 0.37, 1.0])
    k = np.array([0.6, 1.4, 0.8, 1.0])
    k[-1] = (1 - k[:-1] @ np.diff(edges)[:-1]) / (1 - edges[-2])
    area = np.r_[0, np.cumsum(np.diff(edges) * k)]

    def A(x):
        return np.interp(x, edges, area)

    start = sum(k * np.diff(edges) * (1 - (edges[1:] + edges[:-1]) / 2))

    def score(p):
        a = np.clip(p[:, None] - edges[:-1], 0, np.diff(edges))
        return sum(p * start - ((p[:, None] - edges[:-1] - a / 2) * a) @ k)

    rows = []
    systems = []
    samples = []
    plans = []
    for j in range(30):
        pts = rng.uniform(size=(8, 2))
        dist = np.linalg.norm(pts[:, None] - pts, axis=2)
        deg = (dist < 0.5).sum(1) - 1
        f = np.c_[np.ones(8), deg / 7, dist[0]]
        assert np.linalg.matrix_rank(f) == 3
        path = []
        betas = []
        for u in np.linspace(-1, 1, 9):
            w = np.array([0.11 * u, 0.09 * np.cos(u * 4)])
            c = f[:, 1:] @ w
            root = brentq(
                lambda z: sum(np.interp(z - c, area, edges)) - 1, min(c), min(c) + 1
            )
            p = np.interp(root - c, area, edges)
            path.append(p)
            betas.append(np.r_[start - root, w])
            err = start - A(p) - f @ betas[-1]
            assert max(np.where(p > 0, abs(err), np.maximum(0, err))) < 1e-10
        path = np.array(path)
        s = np.array(list(map(score, path)))
        x, c = counts(path)
        D = start - A(x)
        l, h = box(
            x,
            D,
            means=np.array(
                [
                    (A(b) - A(a)) / (b - a)
                    if b - a > 1e-9
                    else k[np.searchsorted(edges, (b + a) / 2, "right") - 1]
                    for a, b in zip(x, x[1:])
                ]
            ),
        )
        g = np.array([score(np.array([a])) for a in x])
        inc = np.diff(g)
        assert (
            max(l - inc) < 1e-10
            and max(inc - h) < 1e-10
            and max(abs(c @ inc - s)) < 1e-10
        )
        win = [i for i in range(9) if lp(c[i] - np.delete(c, i, 0), l, h)[1] >= -1e-10]
        assert np.argmax(s) in win
        eps = mineps(path, [f] * 9)
        rows.append(
            dict(
                rep=j,
                faces=(path == 0).sum(),
                eps=eps,
                top=np.argmax(s),
                possible=len(win),
                width=sum(abs(c[0] - c[-1]) * (h - l)),
            )
        )
        systems.append(
            dict(rep=j, path=path, F=f, edges=edges, k=k, coefficients=betas, scores=s)
        )
        # Finite probe-response partition on a one-dimensional gap. Test three layouts on every held-back path.
        coeff = c[0] - c[-1]
        areas = np.diff(x) ** 2 * abs(coeff)
        for design, sel in [
            ("widest", np.argmax(np.diff(x))),
            ("minimax", np.argmax(areas)),
            ("middle", np.searchsorted(x, 0.5) - 1),
        ]:
            gain = areas[sel] / 8
            plans.append(
                dict(
                    rep=j,
                    design=design,
                    left=x[sel],
                    right=x[sel + 1],
                    worst_removed_capacity=gain,
                    free_width=areas.sum() / 4,
                )
            )
    for N in [1000, 10000, 100000]:
        for rep in range(100):
            obj = systems[rep % 3]
            p = obj["path"]
            f = obj["F"]
            ph = np.array([rng.multinomial(N, v) / N for v in p])
            true = np.argmax(obj["scores"])
            est = np.argmax([score(v) for v in ph])
            e = mineps(ph, [f] * 9)
            samples.append(
                dict(
                    N=N,
                    rep=rep,
                    system=rep % 3,
                    true=true,
                    estimated=est,
                    hit=est == true,
                    min_eps=e,
                    tight_eps=mineps(ph, [f] * 9, 0.9, 1.1),
                    broad_eps=mineps(ph, [f] * 9, 0.1, 3),
                    zeros=(ph == 0).sum(),
                    moment_error=np.max(abs((ph - p) @ f)),
                )
            )
    csv(out / "reserved.csv", rows)
    csv(out / "counts.csv", samples)
    csv(out / "reserved_design.csv", plans)
    dump(out / "reserved_systems.json", systems)
    return [
        "reserved.csv",
        "counts.csv",
        "reserved_design.csv",
        "reserved_systems.json",
    ]
