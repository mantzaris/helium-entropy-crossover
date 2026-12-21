"""Independent spin observables, multiple measurements, saturating constraints."""

from ranking import *
from solver import conic, mineps
from scipy.special import softmax


def spins():
    z = np.arange(4.0) - 1.5
    F = np.c_[np.ones(4), z, z * z]
    # Dimensionless Hamiltonian D S_z^2 - h S_z with D > 0. No fitted features.
    cand = []
    reps = []
    for beta, field in itertools.product(
        [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.65], np.arange(0, 0.61, 0.05)
    ):
        p = softmax(-beta * z * z + field * z)
        if p.min() < 0.05:
            continue
        cand.append(
            dict(
                beta=beta,
                field=field,
                p=p,
                H=-p @ np.log(p),
                energy=p @ (z * z),
                mag=p @ z,
            )
        )
    cand.sort(key=lambda d: -d["H"])
    for i, (u, v) in enumerate(itertools.pairwise(cand)):
        P = np.vstack([u["p"], v["p"]])
        mat = [F, F]
        out = dict(
            case=i,
            physical=u["H"] - v["H"],
            narrow_eps=mineps(P, mat),
            incomparable=np.ptp(
                np.sign(
                    np.cumsum(np.sort(P), 1)[0, :-1] - np.cumsum(np.sort(P), 1)[1, :-1]
                )
            )
            > 1.5,
        )
        for k, b in enumerate([u, v]):
            out.update({key + str(k): x for key, x in b.items() if key != "p"})
        vals = [
            conic(P, mat, s * np.array([1.0, -1.0]), m=0.2, L=6, tol=1e-10, whiten=True)
            for s in (1, -1)
        ]
        a, b = vals
        assert (
            np.isfinite(a["upper"] + b["upper"])
            and max(w["violation"] for w in vals) < 1e-8
        )
        out.update(
            lo=-b["upper"],
            hi=a["upper"],
            inner_lo=-b["lower"],
            inner_hi=a["lower"],
            gap=max(w["gap"] for w in vals),
            res=max(w["violation"] for w in vals),
        )
        out["tag"] = (
            "reversal"
            if out["inner_lo"] < -1e-9 and out["inner_hi"] > 1e-9
            else ("protected" if out["lo"] > 1e-9 else "open")
        )
        reps.append(out)
    example = max(
        [z for z in reps if z["tag"] == "reversal"], key=lambda r: r["physical"]
    )
    i = example["case"]
    P = np.array([v["p"] for v in cand[i : i + 2]])
    dump(
        OUT / "spin_example.json",
        dict(
            tables=P,
            F=F,
            **example,
            negative=conic(P, [F, F], [-1, 1], m=0.2, L=6, tol=1e-10, whiten=True),
        ),
    )
    csv(OUT / "spin.csv", reps)
    canonical = []
    for beta in np.linspace(0, 0.6, 25):
        p = softmax(-beta * z * z)
        canonical.append(
            dict(beta=beta, energy=p @ (z * z), H=-p @ np.log(p), S=0.5 * (1 - p @ p))
        )
    csv(OUT / "canonical.csv", canonical)


def width(P, extra=(), m=0.5, L=1.5, delta=0):
    x, C = counts(P, extra)
    d = 0.5 - delta / 6 - (1 - delta) * x - delta * x * x
    l, u = box(x, d, m, L)
    return sum(greedy(c, l, u)[0] for c in [C[0] - C[1], C[1] - C[0]])


def design():
    P = np.array([[13, 11, 7, 1], [15, 9, 5, 3]]) / 32
    F = np.vander(np.arange(4), 3, increasing=True)
    X, C = counts(P)
    rows = []
    layouts = []
    for n in range(17):
        for scheme in ["optimal", "uniform", "greedy", "widest"]:
            if not n:
                probes = []
            else:
                probes = (
                    layouts[[r["scheme"] for r in layouts].index(scheme)]["knots"]
                    if n == 1
                    else layouts[-4]["knots"]
                )
            if scheme == "optimal":
                probes = [
                    (a + 2 * j / (c + 1)) / 32
                    for i, a in enumerate([1, 5, 9, 13])
                    for c in [n // 4 + (i < n % 4)]
                    for j in range(1, c + 1)
                ]
            elif scheme == "uniform":
                probes = list(np.arange(1, n + 1) / (n + 1))
            elif n:
                x, c = counts(P, probes)
                h = np.diff(x)
                j = np.argmax(h if scheme == "widest" else h * h * abs(c[0] - c[1]))
                probes = probes + [(x[j] + x[j + 1]) / 2]
            layouts.append(dict(scheme=scheme, knots=probes))
            a = width(P, probes)
            rows.append(dict(n=n, scheme=scheme, width=a, possible=2))
    csv(OUT / "design.csv", rows)
    # Endpoint-active and noisy examples; optimize a single additional exact/interior query on a finite grid.
    studies = []
    for k, (p, d) in enumerate(
        [
            (P, 0),
            (np.array([[0.72, 0.18, 0.10], [0.48, 0.36, 0.16]]), 0.36),
            (np.array([[0.58, 0.42], [0.79, 0.21]]), -0.35),
        ]
    ):
        x, c = counts(p)
        for j, (l, r) in enumerate(itertools.pairwise(x)):
            for u in np.linspace(0.0, 1, 21):
                t = l + (r - l) * u
                if u == 1:
                    t = r
                base = width(p, delta=d)
                new = width(p, [t], delta=d)
                h = r - l
                theta = 0.5 + d * (l + r - 1)
                for noise in [0, 0.002, 0.02]:
                    a, b = counts(p, [t])
                    D = 0.5 - d / 6 - (1 - d) * a - d * a * a
                    tol = np.zeros(len(a))
                    tol[a == t] = noise if t not in x else 0.0
                    if noise and t not in x:
                        Z = Polygon(
                            p,
                            np.ones((len(p[0]), 1)),
                            a,
                            b,
                            "B",
                            obs=(np.arange(len(a)), D, tol),
                            pieces=24,
                        )
                        out = [Z.solve(np.array([[s, -s]])) for s in [1, -1]]
                        v = sum(y[0] for y in out)
                        w = sum(y[1] for y in out)
                        assert np.isfinite(v + w)
                    else:
                        v = w = new
                    studies.append(
                        dict(
                            case=k,
                            gap=j,
                            left=l,
                            right=r,
                            u=u,
                            noise=noise,
                            theta=theta,
                            initial=base,
                            width=v,
                            upper=w,
                            gain=base - v,
                        )
                    )
    csv(OUT / "probe_grid.csv", studies)
    # Exact fixed response: marginal value can rise if another gap becomes scarce.
    best = 0
    ex = {}
    for r in np.random.default_rng(849).dirichlet([1.2] * 3, size=(300, 2)):
        x, c = counts(r)
        for a, b in itertools.combinations((x[1:] + x[:-1]) / 2, 2):
            v = [width(r, extra) for extra in [[], [a], [b], [a, b]]]
            gain = v[1] + v[2] - v[3] - v[0]
            if gain > best:
                best = gain
                ex = dict(P=r, a=a, b=b, widths=v, extra=gain)
    dump(OUT / "complementarity.json", ex)


def graphprobe(job):
    name, idx, P, F, d, min_eps = job
    P = np.array(P)
    F = np.array(F)
    x, C = counts(P)
    raw, means, scores = oracle(P, x, d)
    j = scores.argmax()
    # Measure at high-leverage probability knots, not at arbitrary unseen curvature breaks.
    r = np.argsort(-scores)[1]
    h = np.diff(x)
    k = abs(C[j] - C[r]) * h
    priority = np.argsort(-np.r_[k, 0] - np.r_[0, k], kind="stable")
    rows = []
    for n, tol in [
        (0, 0),
        (1, 0),
        (3, 0),
        (8, 0),
        (8, 0.0001),
        (len(x), 0.0001),
        (len(x), 0),
    ]:
        ii = priority[:n]
        a = Polygon(P, F, x, C, "C", obs=(ii, raw[ii], tol), pieces=6)
        I = np.eye(len(P))
        total = 1
        open_ = 0
        for i in range(len(P)):
            if i == j:
                continue
            lo, hi, err, _ = a.solve(I[[i]] - np.delete(I, i, 0))
            total += int(lo > TOL)
            open_ += int(lo <= TOL and hi >= -TOL)
        bounds = [a.solve(np.atleast_2d(s * (I[j] - I[r]))) for s in [-1, 1]]
        assert np.isfinite(sum(y[0] for y in bounds))
        rows.append(
            dict(
                id=idx,
                n=n,
                design="all" if n == len(x) else str(n),
                noise=tol,
                possible=total,
                open=open_,
                width=sum(y[0] for y in bounds),
                outer=sum(y[1] for y in bounds),
            )
        )
    return rows


if __name__ == "__main__":
    tasks = [j for j in datasets() if j[0] == "graph"]
    csv(
        OUT / "graph_probes.csv",
        list(itertools.chain.from_iterable(batch(graphprobe, tasks, "graphprobes", 3))),
    )
    design()
    spins()
