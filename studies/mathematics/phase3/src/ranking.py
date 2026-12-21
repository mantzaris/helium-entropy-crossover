from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from phase3_common import *

BASE, OUT, CFG = start("mathematics")
from scipy import sparse as sp
from scipy.optimize import linprog
from solver import counts, box, greedy
import itertools, warnings
from scipy.optimize import OptimizeWarning

warnings.filterwarnings("ignore", category=OptimizeWarning)
S = 1e4
TOL = 1e-9


def datasets():
    def read(name):
        return json.loads((BASE / "results" / (name + ".json")).read_text())

    def table(name):
        return pd.read_csv(BASE / "results" / (name + ".csv"))

    jobs = []
    for name, key in [("small", "small_inputs"), ("path", "planted")]:
        meta = table("small" if name == "small" else "paths")
        for a, d in zip(read(key), meta.delta):
            jobs.append(
                (name, int(a.get("seed", a.get("case"))), a["P"], a["F"], d, 0.0)
            )
    rng = np.random.default_rng(27019)
    graphs = read("reserved_systems")
    for a in graphs:
        rng.uniform(size=(8, 2))
        jobs.append(("graph", a["rep"], a["path"], a["F"], (a["edges"], a["k"]), 0.0))
    for r in table("counts").itertuples():
        a = graphs[r.system]
        P = np.array([rng.multinomial(r.N, v) / r.N for v in a["path"]])
        job = (
            "count" + str(r.N),
            r.rep,
            P.tolist(),
            a["F"],
            (a["edges"], a["k"]),
            r.min_eps,
        )
        assert (
            oracle(P, np.unique(np.r_[0, P.ravel(), 1]), job[4])[2].argmax()
            == r.estimated
        )
        jobs.append(job)
    return jobs


def oracle(P, x, d):
    h = np.diff(x)
    if np.isscalar(d):
        return (
            0.5 - d / 6 - (1 - d) * x - d * x**2,
            1 + d * (x[:-1] + x[1:] - 1),
            ((0.5 - d / 6) * P - (1 - d) * P**2 / 2 - d * P**3 / 3).sum(1),
        )
    knots, k = map(np.array, d)
    w = np.diff(knots)
    a = np.r_[0, (w * k).cumsum()]
    top = (k * w) @ (1 - (knots[:-1] + knots[1:]) / 2)
    v = top - np.interp(x, knots, a)
    means = np.where(
        h > 1e-10,
        -np.diff(v) / h,
        k[np.searchsorted(knots, (x[:-1] + x[1:]) / 2, "right").clip(1, len(k)) - 1],
    )
    b = np.clip(P[:, :, None] - knots[:-1], 0, w)
    return v, means, (top * P - ((P[:, :, None] - knots[:-1] - b / 2) * b) @ k).sum(1)


def LP(c, A, b, E, f, bounds):
    return linprog(
        c,
        A,
        b,
        E,
        f,
        bounds=bounds,
        method="highs",
        options={
            "threads": 1,
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
            "small_matrix_value": 1e-12,
        },
    )


class Polygon:
    """A single integral per gap. Price the *outer* relaxation using inner LP duals."""

    def __init__(
        self, P, F, x, C, mode, oracle_d=None, eps=0.0, pieces=2, obs=None, extra=None
    ):
        self.P = P
        self.F = F
        self.mode = mode
        self.eps = eps
        m, n = P.shape
        r = F.shape[1]
        self.x = x
        h = np.diff(x)
        l = len(h)
        self.N = N = 2 * l + 1 + (m * r if mode not in "BD" else 0) + 1
        self.C = C
        d = sp.eye(N, format="csr")[: l + 1]
        drop = d[:-1] - d[1:]
        z = sp.eye(N, format="csr")[l + 1 : 2 * l + 1]
        self.G = sp.diags(h) @ ((d[1:] + d[:-1]) * 0.5 + z)
        self.score = C @ self.G
        E = [d[0] - d[-1], sp.csr_matrix(self.G.sum(axis=0))]
        rhs = [S, 0.0]
        A = [drop, -drop]
        b = [1.5 * S * h, -0.5 * S * h]
        err = [np.zeros(l)] * 2
        self.bounds = np.tile([-S, S], (N, 1))
        self.bounds[-1] = [-S * 100, S * 100]
        # Chords of u(1-u); tangent RHS is larger by (step/2)^2
        for j in range(pieces):
            t = j / pieces
            a = 1 - 2 * t - 1 / pieces
            for sign in [-1, 1]:
                A.append(sign * z - 0.5 * a * drop)
                b.append(S * h * 0.5 * (t * (t + 1 / pieces) - 0.5 * a))
                err.append(S * h / (8 * pieces**2))
        self.obs = obs
        if mode in "ED" or obs is not None:
            if obs is None:
                self.obs = obs = (
                    np.arange(l + 1),
                    oracle_d,
                    1e-4 if mode == "E" else 0.0,
                )
            idx, cen, tol = obs
            self.bounds[idx] = S * np.column_stack([cen - tol, cen + tol])
        if mode not in "BD":
            I = np.searchsorted(x, P).ravel()
            K = sp.block_diag([F] * m, format="csr")
            J = d[I] - sp.hstack(
                [sp.csr_matrix((m * n, 2 * l + 1)), K, sp.csr_matrix((m * n, 1))]
            )
            # Bound each multiplier by the norm of a left inverse on positive coordinates.
            for j, row in enumerate(P):
                G = F[row > 0]
                assert np.linalg.matrix_rank(G) == r
                a = (1 + eps) * S * np.sum(abs(np.linalg.pinv(G)), axis=1) * 1.001
                self.bounds[2 * l + 1 + j * r : 2 * l + 1 + (j + 1) * r] = np.c_[-a, a]
            if not eps and np.all(P > 0):
                E.append(J)
                rhs.extend(np.zeros(len(I)))
            else:
                for M in [J, -J[P.ravel() > 0]]:
                    A.append(M)
                    b.append(np.full(M.shape[0], eps * S))
                    err.append(np.zeros(M.shape[0]))
        if extra is not None:
            # Arbitrary calibrated lower bounds on row contrasts
            mat, lower = extra
            A.append(sp.csr_matrix(-mat @ self.score))
            b.append(-S * np.array(lower))
            err.append(np.zeros(len(lower)))
        self.E = sp.vstack(E, format="csr")
        self.f = np.array(rhs)
        self.A = sp.vstack(A, format="csr")
        self.b = np.concatenate(b)
        self.err = np.concatenate(err)
        self.obj = np.eye(1, N, N - 1)[0]
        self.last = None

    def solve(self, mat):
        # rows of mat specify all score advantages under ONE generator
        comp = mat @ self.score
        A = sp.vstack([self.A, sp.csr_matrix(100 * (self.obj - comp))], format="csr")
        b = np.r_[self.b, np.zeros(len(mat))]
        res = LP(-self.obj, A, b, self.E, self.f, self.bounds)
        if not res.success:
            return -np.inf, np.inf, 1.0, str(res.status)
        # Ignore bound prices. Support remaining dual defect on the full variable box.
        u = np.maximum(-res.ineqlin.marginals, 0.0)
        y = -res.eqlin.marginals
        defect = self.obj - A.T @ u - self.E.T @ y
        upper = (
            u @ b
            + u[: len(self.err)] @ self.err
            + y @ self.f
            + np.maximum(defect * self.bounds[:, 0], defect * self.bounds[:, 1]).sum()
        ) / S
        l = len(self.x) - 1
        h = np.diff(self.x)
        d = res.x[: l + 1] / S
        v = (self.G @ res.x) / S
        residual = (
            max(
                np.max(abs(self.E @ res.x - self.f)),
                np.max(A @ res.x - b),
                np.max(self.bounds[:, 0] - res.x),
                np.max(res.x - self.bounds[:, 1]),
                0.0,
            )
            / S
        )
        # Independent integral test. Use absolute drops and moments, never ratios on nearly equal knots.
        D = -np.diff(d) - 0.5 * h
        B = h * d[:-1] - 0.25 * h * h - v
        residual = max(
            residual,
            abs(v.sum()),
            -min(D),
            max(D - h),
            max(0.5 * D * D - B),
            max(B - h * D + 0.5 * D * D),
        )
        scores = np.r_[0, np.cumsum(v)][np.searchsorted(self.x, self.P)].sum(1)
        residual = max(
            residual,
            np.max(abs(self.C @ v - scores)),
            abs(min(mat @ scores) - res.x[-1] / S),
        )
        if self.mode not in "BD":
            z = res.x[2 * l + 1 : -1].reshape(len(self.P), -1) @ self.F.T / S
            a = d[np.searchsorted(self.x, self.P)] - z
            residual = max(residual, np.where(self.P > 0, abs(a), a).max() - self.eps)
        self.last = dict(d=d, v=v, scores=scores)
        lo = float(min(mat @ scores)) if residual <= 1e-8 else -np.inf
        return lo, float(upper), float(residual), "ok" if np.isfinite(lo) else "primal"


def major(H, mat):
    # Closure of all strictly concave normalized scores.
    Z = mat @ H
    n = Z.shape[1]
    a = LP(
        np.r_[np.zeros(n), -1],
        np.c_[-Z * 1e4, np.ones(len(Z))],
        np.zeros(len(Z)),
        np.r_[np.ones(n), 0][None, :],
        [1],
        [(0, 1)] * n + [(None, None)],
    )
    if not a.success:
        return -np.inf, np.inf, 1.0, str(a.status)
    w = np.maximum(a.x[:-1], 0)
    w /= w.sum()
    u = np.maximum(-a.ineqlin.marginals, 0)
    u /= u.sum()
    return min(Z @ w), max(u @ Z), abs(a.fun / 1e4 + min(Z @ w)), "ok"


def analyze(job):
    group, index, P, F, d, minimum = job
    P = np.array(P)
    F = np.array(F)
    m, n = P.shape
    x, C = counts(P)
    h = np.diff(x)
    raw, means, scores = oracle(P, x, d)
    H = np.c_[np.zeros(m), np.cumsum(C * h, axis=1)] - x
    l, u = box(x, raw, means=means)
    idx = np.argmax(scores)
    counts_mode = group.startswith("count")
    cand = []
    pairs = []
    cases = []
    wits = []
    eq = np.max(abs(np.sort(P)[:, None] - np.sort(P)[None, :]), axis=2) < 2e-13
    I = np.eye(m)
    true = scores[:, None] - scores
    # K is affine on each gap. Box support is an outer bound even before unit total.
    A = H[:, None, :] - H[None, :, :]
    right = A[:, :, 1:]
    left = A[:, :, :-1]
    kint = ((right + left) * 0.5) @ h
    area = (
        (abs(right) + abs(left)) * 0.5
        - np.where(
            right * left < 0,
            abs(right * left) / np.maximum(abs(right - left), 1e-100),
            0,
        )
    ) @ h
    bu = kint + 0.5 * area
    for mode in "ABCDEF":
        calls = bad = 0
        maxerr = 0.0
        cost = 0
        cache = {}
        eps = (0.003 if counts_mode else 0.0001) if mode == "F" else 0.0
        meta = dict(group=group, id=index, mode=mode)
        info = dict(
            **meta,
            n=n,
            m=m,
            features=F.shape[1] - 1,
            positive=int((P > 0).sum()),
            knots=len(x),
            top=int(idx),
            eps=eps,
            min_eps=minimum,
        )
        if counts_mode and mode not in "AB" and minimum > eps + 1e-8:
            cases.append(dict(**info, status="incompatible", calls=0, bad=0, cost=0))
            continue

        def solve(mat, pieces):
            nonlocal calls, bad, maxerr, cost
            calls += 1
            if mode == "A":
                v = major(H, mat)
            else:
                if pieces not in cache:
                    cache[pieces] = Polygon(P, F, x, C, mode, raw, eps, pieces)
                v = cache[pieces].solve(mat)
                cost += cache[pieces].N
            bad += int(v[-1] != "ok")
            maxerr = max(maxerr, v[2] if v[2] < 1 else 0)
            return v[:2]

        if mode == "A":
            # Compare exactly normalized probability rows, avoiding spurious tail hinges from rounded graph sums.
            pn = P / P.sum(1)[:, None]
            xa, ca = counts(pn)
            H = np.c_[np.zeros(m), np.cumsum(ca * np.diff(xa), axis=1)] - xa
            A = H[:, None, :] - H[None, :, :]
            upper = A.max(2)
        else:
            upper = bu.copy()
        if mode == "D":
            for i, j in itertools.permutations(range(m), 2):
                upper[i, j] = greedy(C[i] - C[j], l, u)[0]
        if mode == "E":
            # Bound on interval integrals at noisy knot slopes.
            r = C @ (h * (raw[:-1] + raw[1:]) * 0.5)
            upper = np.minimum(
                upper,
                r[:, None]
                - r
                + abs(C[:, None, :] - C[None, :, :]) @ (1e-4 * h + h * h / 8),
            )
        upper[eq] = 0.0
        evidence = (
            true.copy()
            if not (counts_mode and mode == "F")
            else np.full((m, m), -np.inf)
        )
        if mode == "D":
            evidence = upper.copy()
        if mode == "A":
            evidence = upper.copy()
        if counts_mode and mode == "F":
            f = solve(I[:1] * 0, 2)
            if np.isfinite(f[0]):
                a = cache[2].last["scores"]
                evidence = a[:, None] - a
        # Tighten directions not already witnessed or excluded. Never classify a joint win from pairwise scores.
        if mode in "BCEF":
            for i, j in itertools.permutations(range(m), 2):
                if (
                    eq[i, j]
                    or upper[i, j] < -TOL
                    or upper[j, i] < -TOL
                    or evidence[i, j] > TOL
                ):
                    continue
                for pieces in [2, 6, 16]:
                    lo, hi = solve(I[[i]] - I[[j]], pieces)
                    upper[i, j] = min(upper[i, j], hi)
                    if np.isfinite(lo):
                        a = cache[pieces].last["scores"]
                        evidence = np.maximum(evidence, a[:, None] - a)
                    if upper[i, j] < -TOL or evidence[i, j] > TOL:
                        break
        forced = amb = uncertain = tied = 0
        for i, j in itertools.combinations(range(m), 2):
            if eq[i, j]:
                tag = "equivalent"
                tied += 1
            elif min(upper[i, j], upper[j, i]) < -TOL or (
                mode == "A"
                and min(upper[i, j], upper[j, i]) <= 2e-13
                and max(upper[i, j], upper[j, i]) > TOL
            ):
                tag = "forced"
                forced += 1
            elif min(evidence[i, j], evidence[j, i]) > TOL:
                tag = "reversed"
                amb += 1
            else:
                tag = "open"
                uncertain += 1
            pairs.append(
                dict(
                    **meta,
                    i=i,
                    j=j,
                    lower=-upper[j, i],
                    upper=upper[i, j],
                    inner_lo=-evidence[j, i],
                    inner_hi=evidence[i, j],
                    tag=tag,
                )
            )
        status = []
        displacement = []
        for i in range(m):
            js = np.flatnonzero(~eq[i])
            mat = I[[i]] - I[js]
            low = (
                -np.inf
                if counts_mode and mode == "F"
                else float(min(true[i, js], default=0.0))
            )
            high = float(min(upper[i, js], default=0.0))
            source = "planted" if low > -np.inf else "outer"
            if mode == "A" and len(js) and high <= 2e-13:
                source = "dominance"
            if len(js) and high >= -TOL and low <= TOL and source != "dominance":
                for pieces in [1] if mode == "A" else [2, 6, 16, 32]:
                    lo, hi = solve(mat, pieces)
                    high = min(high, hi)
                    if lo > low:
                        low = lo
                        source = "inner" + str(pieces)
                        if mode == "C" and lo > TOL and i != idx:
                            z = cache[pieces].last
                            wits.append(
                                dict(
                                    group=group,
                                    id=index,
                                    candidate=i,
                                    margin=lo,
                                    pieces=pieces,
                                    **{k: v.tolist() for k, v in z.items()},
                                )
                            )
                    if low > TOL or high < -TOL:
                        break
            if not len(js):
                low = high = 0.0
                s = "possible"
            elif high < -TOL or source == "dominance":
                s = "excluded"
            elif low > TOL or (source == "planted" and low >= -2e-14):
                s = "possible"
            else:
                s = "open"
            if not np.isfinite(low):
                low = float(min(-upper[js, i], default=0.0))
                source = "pair lower bound"
            if eq[i].sum() > 1:
                low = min(0.0, low)
                high = min(0.0, high)
            status.append(s)
            first = 1 + int((upper[i] < -TOL).sum())
            last = m - int((upper[:, i] < -TOL).sum())
            base = 1 + int((scores > scores[i] + TOL).sum())
            displacement.append(max(abs(first - base), abs(last - base)))
            cand.append(
                dict(
                    **meta,
                    candidate=i,
                    status=s,
                    source=source,
                    lo=low,
                    hi=high,
                    rank_min=first,
                    rank_max=last,
                    truth_rank=base,
                    planted_gap=float(min(np.delete(true[i], i))),
                )
            )
        npos = status.count("possible")
        uopen = status.count("open")
        flag = "multiple" if npos >= 2 else ("open" if uopen or not npos else "unique")
        cases.append(
            dict(
                **info,
                status=flag,
                possible=npos,
                outer=npos + uopen,
                open=uopen,
                forced=forced,
                reversed=amb,
                tied=tied,
                unknown=uncertain,
                displacement=max(displacement),
                calls=calls,
                bad=bad,
                cost=cost,
                residual=maxerr,
            )
        )
    return cases, cand, pairs, wits


def main():
    jobs = datasets()
    print("cases", len(jobs), flush=True)
    if "--pilot" in sys.argv:
        jobs = [
            jobs[i]
            for i in [0, 1, 55, 120, 181, 230, 380, 461, 483, 487, 491, 511, 650, 773]
        ]
    values = batch(analyze, jobs, "ranking", 5)
    for name, group in zip(
        ["regimes", "margins", "comparisons", "challengers"], zip(*values)
    ):
        rows = list(itertools.chain.from_iterable(group))
        if name == "regimes":
            d = pd.DataFrame(rows)
            print(
                d.groupby(["group", "mode"])
                .status.value_counts()
                .unstack(fill_value=0),
                flush=True,
            )
            print(
                d.groupby("mode")[["bad", "calls", "residual"]].agg(
                    {"bad": "sum", "calls": "sum", "residual": "max"}
                )
            )
        if "--pilot" not in sys.argv:
            if name == "challengers":
                dump(OUT / (name + ".json"), rows)
            else:
                csv(OUT / (name + ".csv"), rows)


if __name__ == "__main__":
    main()
