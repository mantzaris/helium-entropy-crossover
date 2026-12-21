"""Single-crossing diagnostics and out-of-template predictions."""

from bins import *
from scipy.special import expit
import sys, pandas as pd


def ramps(x, y):
    # Compare y (warmer) minus x. Sorted union of knots, combine equal ones.
    p = np.r_[-x[x > 0], y[y > 0]]
    z = -np.log(abs(p))
    i = z.argsort()
    z = z[i]
    R = np.cumsum(np.cumsum(p[i])[:-1] * np.diff(z))
    return z[1:], R


def classify(R, eps):
    ix = np.flatnonzero(abs(R) > eps)
    if not len(ix):
        return "zero"
    s = R[ix] > 0
    if s.all():
        return "early"
    if not s.any():
        return "late"
    if not np.any(np.diff(s.astype(int)) > 0):
        return "one"
    return "fail"


def test_pairs(p):
    signs = []
    ii, jj = np.triu_indices(len(p), 1)
    order = np.argsort(-p, axis=1)
    ps = np.take_along_axis(p, order, axis=1)
    for i, j in zip(ii, jj):
        z, R = ramps(ps[i], ps[j])
        signs.append([classify(R, tol) for tol in (1e-11, 1e-8)])
    for tol, S in zip((1e-11, 1e-8), np.array(signs).T):
        keep = np.ones(len(p), bool)
        keep[ii[S == "late"]] = False
        keep[jj[S == "early"]] = False
        selected = keep[ii] & keep[jj]
        bad = selected & (S == "fail")
        yield dict(
            eps=tol,
            pairs=len(ii),
            early=sum(S == "early"),
            late=sum(S == "late"),
            single=sum(S == "one"),
            unresolved=sum(S == "fail"),
            null=sum(S == "zero"),
            left=sum(keep),
            remaining_fail=sum(bad),
            first_i=temp[ii[bad][0]] if bad.any() else None,
            first_j=temp[jj[bad][0]] if bad.any() else None,
        )


def forecast(out):
    df = pd.read_csv(out / "native.csv")
    data = []
    tests = []
    for atm, g in df.groupby("atm"):
        p = np.load(
            "runs/phase4/private/p%d.npy" % round(100 * atm), allow_pickle=False
        )[25:111]
        cut = int(cfg["split_K"] * 64)
        x = p[:, cut:].sum(1)
        j = np.argmin(abs(temp - cfg["reference_K"]))
        u = norm(p[j, :cut])
        v = norm(p[j, cut:])
        template = np.column_stack([(1 - x[:, None]) * u, x[:, None] * v])
        for a, t in zip(g.order, g.peak):
            z = expit(score(v, a) - score(u, a))
            loss = score(template, a)
            loss = loss.max() - loss
            b = temp[loss.argmin()]
            eps = max(abs(score(p, a) - score(template, a)))
            eligible = temp[loss <= 2 * eps + 1e-12]
            assert t in eligible
            data.append(
                dict(
                    atm=atm,
                    held=int(atm % 2 == 1),
                    order=a,
                    truth=t,
                    xstar=z,
                    mix_steps_down=int((np.diff(x) < 0).sum()),
                    forecast=b,
                    err_mK=1000 * abs(b - t),
                    flat_mK=1000 * abs(temp[j] - t),
                    epsilon=eps,
                    bound_mK=1000 * max(abs(eligible - b)),
                )
            )
        tests.extend(dict(atm=atm, **r) for r in test_pairs(p))
        if len(tests) == 2:
            print("first", tests[0], flush=True)
    d = pd.DataFrame(data)
    d.to_csv(out / "forecast.csv", index=False)
    r = pd.DataFrame(tests)
    r.to_csv(out / "ramps.csv", index=False)
    print(r.groupby("eps").sum().T)
    print(d.groupby("held")[["err_mK", "flat_mK", "bound_mK"]].mean())


def edge(out):
    # Independent conditional profiles, regular uniform versus integrable power law.
    rows = []
    for beta in (0.25, 0.5, 0.7):
        ac = 1 / (1 - beta)
        for n in (32, 128, 512, 2048, 8192):
            masses = np.diff((np.arange(n + 1) / n) ** beta)
            for a in sorted(set([1, 1.5, 2, 3, 5, 10, np.inf, ac])):
                H = score(masses, a)
                if a == 1:
                    approx = np.log(n) - np.log(beta) + (beta - 1) / beta
                elif a == np.inf:
                    approx = beta * np.log(n)
                elif a == ac:
                    approx = (
                        a * beta * np.log(n) - a * np.log(beta) - np.log(np.log(n))
                    ) / (a - 1)
                elif a < ac:
                    approx = np.log(n) + (
                        a * np.log(beta) - np.log(1 - a * (1 - beta))
                    ) / (1 - a)
                else:
                    # infinite-series coefficient, integral tail beyond 2^16
                    N = 2**16
                    d = a * (1 - beta)
                    C = (
                        np.diff(np.arange(N + 1, dtype=float) ** beta) ** a
                    ).sum() + beta**a * N ** (1 - d) / (d - 1)
                    approx = (a * beta * np.log(n) - np.log(C)) / (a - 1)
                # Logistic mixing log odds 6(t-1) in units of an arbitrary reference T.
                convert = lambda h: np.clip(1 + (h - np.log(n)) / 6, 0.05, 1.5)
                rows.append(
                    dict(
                        beta=beta,
                        n=n,
                        order=a,
                        H=H,
                        pred_H=approx,
                        peak=convert(H),
                        pred=convert(approx),
                        error=abs(convert(approx) - convert(H)),
                        flat_error=abs(1 - convert(H)),
                    )
                )
    df = pd.DataFrame(rows)
    df.to_csv(out / "edges.csv", index=False)
    print(df.groupby("beta")[["error", "flat_error"]].mean())


if __name__ == "__main__":
    out = Path(sys.argv[1])
    edge(out)
    forecast(out)
