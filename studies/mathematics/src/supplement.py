from synthetic import *
from scipy.sparse import diags, hstack, vstack, eye


def rescue(out):
    D = json.loads((out / "small_inputs.json").read_text())
    orig = pd.read_csv(out / "small_cone.csv")
    rows = []
    saved = {}
    for rec in D:
        i = rec["case"]
        p = np.array(rec["P"])
        f = np.array(rec["F"])
        m = len(p)
        c = np.eye(m)[0] - np.eye(m)[1]
        a = conic(p, [f] * m, c, tol=2.0e-10, whiten=True)
        saved[str(i)] = a
        rows.append(
            dict(
                case=i,
                truth=orig.truth[i],
                **{k: z for k, z in a.items() if np.isscalar(z)},
            )
        )
    data = pd.DataFrame(rows)
    assert (data.upper.dropna() + 1e-8 >= data.truth[data.upper.notna()]).all()
    print(
        "Whitened",
        data.status.value_counts().to_dict(),
        data.gap.abs().max(),
        data.violation.max(),
    )
    csv(out / "retry.csv", data)
    dump(out / "retry_witnesses.json", saved)
    return ["retry.csv", "retry_witnesses.json"]


def sparse_eps(p, f):
    # Use derivative ordinates, not cumulative products. No knot clustering.
    x, idx = np.unique(np.r_[p, 0.0, 1.0], return_inverse=True)
    idx = idx[: len(p)]
    n = len(x)
    k = f.shape[1]
    gaps = np.diff(x)
    D = diags([np.ones(n - 1), -np.ones(n - 1)], [0, 1], shape=(n - 1, n))
    d = hstack([D, csr_matrix((n - 1, k + 1))])
    F = hstack(
        [eye(n, format="csr")[idx], -csr_matrix(f), -np.ones((len(p), 1))], format="csr"
    )
    neg = hstack([-F[p > 0, :-1], -np.ones(((p > 0).sum(), 1))])
    A = vstack([d, -d, F, neg], format="csr")
    rhs = np.r_[1.5 * gaps, -0.5 * gaps, np.zeros(len(p) + (p > 0).sum())]
    # Relative derivative at 0 is set to 0, relative derivative at 1 to -1.
    b = [(0, 0)] + [(-1, 0)] * (n - 2) + [(-1, -1)] + [(None, None)] * k + [(0, None)]
    r = linprog(
        np.r_[np.zeros(n + k), 1],
        A_ub=A,
        b_ub=rhs,
        bounds=b,
        method="highs",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not r.success:
        return np.nan, np.nan, r.status
    return r.fun, float(max(A @ r.x - rhs)), r.status


def helium(out):
    from helium_entropy.sources import archive
    from helium_entropy.forward import features
    from helium_entropy.library import Library

    root = archive("rbf")
    a = np.load(root / "source/inputs/w00625_zero.npz")
    m = a["counts"]
    mass = m / m.sum(1)[:, None]
    lib = Library.legacy("rbf")
    z = np.load(root / "paths/w00625_zero_rbf.npz")
    E = (a["edges"][1:] + a["edges"][:-1]) / 2
    dates = [50, 63, 70, 90, 110] + [
        t for t in range(45, 106) if t not in [50, 63, 70, 90, 110]
    ]
    rows = []
    for t in dates:
        j = t - 10
        ix = mass[j] >= 1.0e-13
        target = mass[j, ix]
        target = target / target.sum()
        if not z["available"][j]:
            continue
        fit = z["forward"][j]
        p = fit[ix]
        f = features(E[ix], a["dos"][j, ix])
        f = np.c_[np.ones(len(f)), f]
        # Separate self moments from original moments. A normalization correction is diagnostic only.
        u = p / p.sum()
        fv = lib.phi(np.array([0.0, 1.0]), 1) @ z["beta"][j]
        for name, v in [("target", target), ("stored_unit", u)]:
            ep, r, status = sparse_eps(v, f)
            rows.append(
                dict(
                    t=t,
                    kind=name,
                    bins=len(v),
                    zero=(v == 0).sum(),
                    storage_error=p.sum() - 1,
                    omitted=sum(fit[~ix]),
                    moment=max(abs((v - target) @ f)),
                    scale=fv[0] - fv[1],
                    epsilon=ep,
                    violation=r,
                    status=status,
                    diagnostic=0.5 * (1 - v @ v),
                )
            )
    data = pd.DataFrame(rows)
    csv(out / "helium.csv", data)
    print(
        "Archive accommodation",
        data.groupby("kind").epsilon.agg(["min", "max", "count"]),
    )
    return ["helium.csv"]


def extra(out):
    rng = np.random.default_rng(27019)
    samples = []
    ctrl = []
    # Predeclared reserved path had no clipped coordinates: a separate sparse-face stressor.
    for obj in json.loads((out / "reserved_systems.json").read_text()):
        f = np.array(obj["F"])
        a = np.array(obj["edges"])
        k = np.array(obj["k"])
        D = np.r_[0, np.cumsum(np.diff(a) * k)]
        for j, coef in enumerate(obj["coefficients"]):
            cost = f[:, 1:] @ (5 * np.array(coef[1:]))
            b = brentq(
                lambda t: sum(np.interp(t - cost, D, a)) - 1, min(cost), min(cost) + 1
            )
            p = np.interp(b - cost, D, a)
            y = -np.interp(p, a, D) + b - cost
            samples.append(
                dict(
                    rep=obj["rep"],
                    state=j,
                    zeros=(p == 0).sum(),
                    simplex=abs(p.sum() - 1),
                    residual=np.max(np.where(p > 0, abs(y), np.maximum(y, 0))),
                    eps=mineps([p], [f]),
                )
            )
    csv(out / "faces.csv", samples)
    # A legal moment path with a small stationarity defect. Compute the true optimum analytically.
    z = np.array([1.0, -3.0, 3.0, -1.0])
    p = np.array(pair(), float)[0]
    for shift in [0, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2]:
        v = p + z * shift
        e = shift * (z @ z) / sum(abs(z))
        reg = sum(G(p, 0)) - sum(G(v, 0))
        ctrl.append(
            dict(
                shift=shift,
                eps=e,
                regret=reg,
                exact=10 * shift**2,
                upper=min(2 * e, 4 * e**2 / 2),
            )
        )
    csv(out / "regret.csv", ctrl)
    return ["faces.csv", "regret.csv"]
