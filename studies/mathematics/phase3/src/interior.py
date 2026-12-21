"""Sparse interior-point replay. Reuse polygon geometry, replace the LP core."""

import ranking as r
from ranking import *
import clarabel as cl
from types import SimpleNamespace


def sparse_lp(c, A, b, E, f, bounds):
    if len(c) < 200 or not sp.issparse(A):
        return LP(c, A, b, E, f, bounds)
    bd = np.asarray(bounds)
    N = len(c)
    m = len(f)
    h = len(b)
    M = sp.vstack([E, A, sp.eye(N), -sp.eye(N)], format="csc")
    cones = [cl.ZeroConeT(m), cl.NonnegativeConeT(h + 2 * N)]
    st = cl.DefaultSettings()
    st.verbose = False
    st.max_iter = 140
    st.tol_feas = 1e-11
    st.tol_gap_abs = 1e-10
    st.tol_gap_rel = 1e-10
    st.max_threads = 1
    b2 = np.r_[f, b, bd[:, 1], -bd[:, 0]]
    # Objective scaling controls crossing accuracy without changing feasibility.
    sol = cl.DefaultSolver(sp.csc_matrix((N, N)), c * 100, M, b2, cones, st).solve()
    if str(sol.status) not in ("Solved", "AlmostSolved"):
        return SimpleNamespace(success=False, status=sol.status)
    y = np.array(sol.z) / 100
    return SimpleNamespace(
        success=True,
        x=np.array(sol.x),
        fun=sol.obj_val / 100,
        ineqlin=SimpleNamespace(marginals=-y[m : m + h]),
        eqlin=SimpleNamespace(marginals=-y[:m]),
    )


def run(job):
    r.LP = sparse_lp
    return r.analyze(job)


if __name__ == "__main__":
    jobs = datasets()
    if "--pilot" in sys.argv:
        jobs = jobs[390:396] + jobs[425:428] + jobs[460:462]
    d = batch(run, jobs, "interior", 4)
    for name, group in zip(
        ["regimes", "margins", "comparisons", "challengers"], zip(*d)
    ):
        rows = list(itertools.chain.from_iterable(group))
        if name == "regimes":
            v = pd.DataFrame(rows)
            print(
                v.groupby(["group", "mode"]).status.value_counts().unstack(fill_value=0)
            )
            print(
                v.groupby("mode").agg({"bad": "sum", "calls": "sum", "residual": "max"})
            )
        if "--pilot" not in sys.argv:
            if name == "challengers":
                dump(OUT / (name + ".json"), rows)
            else:
                csv(OUT / (name + ".csv"), rows)
