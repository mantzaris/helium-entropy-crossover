"""Separate numerical controls. Repeat the gap cone and test a mean-only polygon."""

from spin6 import *
from scipy.optimize import linprog

sys.path.insert(0, str(BASE.parent / "src"))
sys.path.insert(0, str(ROOT / "studies"))
from solver import conic


def poly(pr, k, sign, n):
    nodes, gap, B, h, A, y, safe, repair, eq, _ = pr
    K = np.asarray([sign * v / U for v in k])
    slope = np.diff(K)
    alpha = h * abs(slope)
    C = h * (K[1:] + K[:-1]) / 2
    # Inner secants to t(1-t) on [0,1]. Shift by 1/(4n^2) for outer support.
    # Only the gaps where K changes affect these variables.
    use = np.where(alpha > 0)[0]
    R = 5.8
    scale = 1e6
    left = np.tile(np.arange(n) / n, len(use))
    right = left + 1 / n
    r = np.arange(len(left))
    mat = sparse.coo_matrix(
        (
            np.r_[left + right - 1, np.ones(len(r))],
            (np.r_[r, r], np.r_[np.repeat(use, n), len(h) + r // n]),
        ),
        shape=(len(r), len(h) + len(use)),
    ).tocsr()
    obj = R * np.r_[C, alpha[use] / 2] * scale
    norm = abs(A).max(axis=1)
    eq = sparse.hstack(
        [sparse.csc_matrix(A / norm[:, None]), sparse.csc_matrix((len(A), len(use)))]
    )
    rhs = (y - 0.2 * A.sum(1)) / R / norm
    sol = linprog(
        -obj,
        A_ub=mat,
        b_ub=left * right,
        A_eq=eq,
        b_eq=rhs,
        bounds=(0, 1),
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not sol.success:
        return dict(inner="", outer="", raw_error="", status=str(sol.status))
    x = sol.x[: len(h)]
    v = sol.x[len(h) :]
    u = x[use]
    err = max(
        abs(A @ (0.2 + R * x) - y).max(), max(v - u * (1 - u)), max(-x), max(x - 1)
    )
    inner = -sol.fun / scale + 0.2 * C.sum()
    # The exact support of the secant approximation differs by at most this
    # deterministic discretization gap. Solver errors are separate.
    return dict(
        inner=inner,
        outer=inner + R * alpha.sum() / (8 * n * n),
        raw_error=err,
        status="ok",
    )


def run():
    a = grid()
    n = len(a)
    prior = read(OUT / "spin_intervals.csv")
    X = np.array([[v / U for v in r["p"]] for r in a])
    z = np.arange(4) - 1.5
    F = np.stack([np.ones(4), z, z * z], axis=1)
    results = []
    pr_full = problem(a)
    for i in range(n - 1):
        if a[i]["key"] == a[i + 1]["key"]:
            continue
        for j, subset in [("pair", slice(i, i + 2)), ("all", slice(None))]:
            x = X[subset]
            t = i if j == "all" else 0
            pr = pr_full if j == "all" else problem(a[subset])
            c = kernel(a[subset], pr[0], t)
            for sign in [1, -1]:
                contra = np.zeros(len(x))
                contra[t : t + 2] = [sign, -sign]
                p = poly(pr, c, sign, 16)
                # Legacy second-order cone uses slope drop and its first moment
                # as distinct variables and full separate feature multipliers.
                r = conic(
                    x,
                    [F] * len(x),
                    contra,
                    m=0.2,
                    L=6.0,
                    tol=1e-10,
                    whiten=(j == "pair"),
                )
                low = (
                    float(prior[i][j + "_inner_hi"])
                    if sign == 1
                    else -float(prior[i][j + "_inner_lo"])
                )
                high = (
                    float(prior[i][j + "_hi"])
                    if sign == 1
                    else -float(prior[i][j + "_lo"])
                )
                results.append(
                    dict(
                        case=i,
                        scope=j,
                        sign=sign,
                        certified_inner=low,
                        certified_outer=high,
                        lp_inner=p["inner"],
                        lp_outer=p["outer"],
                        lp_error=p["raw_error"],
                        lp_status=p["status"],
                        cone_inner=r["lower"],
                        cone_outer=r["upper"],
                        cone_status=r["status"],
                        cone_error=r.get("violation", ""),
                    )
                )
        if i % 20 == 0:
            print("case", i, flush=True)
    save("spin_controls", results)
    print("Controls", len(results))


if __name__ == "__main__":
    run()
