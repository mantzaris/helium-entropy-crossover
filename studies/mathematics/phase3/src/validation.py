"""Independent conic verification of alternatives, dimension and normalization checks."""

from ranking import *
from solver import conic
from scipy.linalg import null_space


def main():
    d = pd.read_csv(OUT / "regimes.csv")
    z = pd.read_csv(OUT / "margins.csv")
    jobs = datasets()
    wanted = d.query("group in ['graph','path'] and mode=='C' and status=='multiple'")
    tests = []
    audit = []
    for g, j, P, F, h, eps in jobs:
        P = np.array(P)
        F = np.array(F)
        pn = P / P.sum(axis=1, keepdims=True)
        x, C = counts(P)
        # Rank vs state count is exact from the feature count only for independent rows of restrictions.
        audit.append(
            dict(
                group=g,
                id=j,
                n=P.shape[1],
                states=len(P),
                rank=np.linalg.matrix_rank(F),
                knots=len(x),
                normalization=abs(P.sum(1) - 1).max(),
                drift=abs(pn - P).max(),
            )
        )
        a = wanted[(wanted.group == g) & (wanted.id == j)]
        if a.empty:
            continue
        true = int(a.top.iloc[0])
        r = z[
            (z.group == g) & (z.id == j) & (z["mode"] == "C") & (z.status == "possible")
        ]
        challenger = int(r.loc[r.candidate != true, "candidate"].iloc[0])
        mat = np.eye(len(P))[challenger] - np.delete(np.eye(len(P)), challenger, 0)
        for case, Y in [
            ("recorded", P),
            ("unit", pn),
            ("round10", np.round(P, 10)),
            ("round8", np.round(P, 8)),
        ]:
            if case.startswith("round"):
                Y = Y / Y.sum(1)[:, None]

            def verify(Y):
                return conic(Y, [F] * len(P), mat, tol=1e-10, whiten=True)

            try:
                sol = verify(Y)
            except (AssertionError, ValueError):
                sol = {"status": "input degenerate"}
            tests.append(
                dict(
                    group=g,
                    id=j,
                    case=case,
                    top=true,
                    challenger=challenger,
                    **{
                        k: sol.get(k, np.nan)
                        for k in ["lower", "upper", "status", "violation", "gap"]
                    },
                )
            )
    csv(OUT / "conic_check.csv", tests)
    csv(OUT / "dimensions.csv", audit)
    small = d[~d.group.str.startswith("count")].copy()
    summary = (
        d.groupby(["group", "mode"])
        .agg(
            systems=("id", "size"),
            incompatible=("status", lambda s: (s == "incompatible").sum()),
            unique=("status", lambda s: (s == "unique").sum()),
            multiple=("status", lambda s: (s == "multiple").sum()),
            unresolved=("status", lambda s: (s == "open").sum()),
            possible=("possible", "sum"),
            outer=("outer", "sum"),
            forced=("forced", "sum"),
            reversal=("reversed", "sum"),
            equivalent=("tied", "sum"),
            open_pairs=("unknown", "sum"),
            max_displacement_bound=("displacement", "max"),
            calls=("calls", "sum"),
            failures=("bad", "sum"),
            variables=("cost", "sum"),
        )
        .reset_index()
    )
    csv(OUT / "summary.csv", summary)
    d = d[d.group == "path"].copy()
    d["strict"] = (d.status == "unique").astype(int)
    csv(
        OUT / "dimension_grid.csv",
        d.groupby(["n", "features", "mode"])
        .agg(
            systems=("id", "size"),
            unique=("strict", "sum"),
            forced=("forced", "sum"),
            reversible=("reversed", "sum"),
            open_pairs=("unknown", "sum"),
        )
        .reset_index(),
    )


if __name__ == "__main__":
    main()
