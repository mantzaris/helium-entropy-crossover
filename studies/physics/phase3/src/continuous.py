"""Uniform temperature check for selected pairs; validation of new mask models on known smooth bowls."""

from diameter import *
from reconstruct import estimate, sound, complete
from evaluation import Spectrum, findroot


def dense(job):
    s, budget = job
    pair = next(
        a
        for a in json.loads((OUT / "nonlinear_pairs.json").read_text())
        if a["sigma"] == s and a["tol"] == budget
    )
    q, e, B = model()
    # prospective shrinkage after detecting a between-node excess on 501 points
    a = 0.92 * np.array(pair["coeff"])
    y = [e + j * B @ a for j in (1, -1)]
    Emax = max(map(max, y))
    M = 2 * Emax / 0.35**3 + Emax**2 / (4 * 0.35**4)
    N = int(np.ceil(0.5 * np.sqrt(M / (8 * 0.05 * budget))))
    temps = np.linspace(0.35, 0.85, N + 1)
    curves = []
    roots = []
    checks = []
    errors = []
    for r in y:
        Q, E, V = quadrature(q, r, 10, 0.125)

        def eval_at(t):
            x = E[None, :] / t[:, None]
            return ((x / (2 * np.sinh(x / 2))) ** 2) @ V

        raw = np.concatenate(
            [eval_at(t) for t in np.array_split(temps, max(1, (N + 1) // 30))]
        )
        curves.append(raw)
        # On the complex disk of cell-local radius six, |Im E| <= .75 K.
        uniform = 2 * 26 * q[-1] * (1 / 12) ** 20 / (1 - 1 / 12)
        errors.append(-np.log1p(-uniform / min(raw)))
        roots.append(crossing(q, r, s=s * 0.001)["root"])
        checks.append(findroot(Spectrum(q, r), 1 / 64, s * 0.001, n=20)["root"])
    L = np.max(abs(np.log(curves[0] / curves[1])))
    add = M * (0.5 / N) ** 2 / 8
    return dict(
        sigma=s,
        tol=budget,
        intervals=N,
        raw=L,
        interp=add,
        quad=sum(errors),
        uniform=np.expm1(L + add + sum(errors)),
        shift=1000 * abs(roots[0] - roots[1]),
        secondary=1000 * abs(checks[0] - checks[1]),
        Emax=Emax,
    )


def bowl(ii):
    p, x, _, de, _ = measured()[ii]
    q, e = grid(0)

    # A smooth independent shape with no noisy center spike. Hold out the minimum and flanks.
    def ideal(a):
        u = a - 1.917
        return 8.60 + 33 * u * u - 14 * u**3 + 51 * u**4

    y = np.where(abs(x - 1.92) < 0.19, ideal(x), np.interp(x, q, e))
    b = sound().iloc[0]
    z, se = complete(x, y, b, "Hermite")

    def replace(t):
        h = abs(t - 1.92)
        return h <= 0.115

    ref = se.copy()
    ref[replace(z)] = ideal(z[replace(z)])
    r0 = crossing(z, ref)["root"]
    rows = []
    for hole in [0.012, 0.03, 0.06]:
        pick = abs(x - 1.92) > hole + 1e-9
        for method in ["local2", "local4", "pchip"]:
            f = estimate(x[pick], y[pick], de[pick], method, 1.92, z[replace(z)])
            v = se.copy()
            v[replace(z)] = f
            rows.append(
                dict(
                    bar=p,
                    half=hole,
                    method=method,
                    error=1000 * (crossing(z, v)["root"] - r0),
                    rms=1e3 * np.mean((f - ideal(z[replace(z)])) ** 2) ** 0.5,
                )
            )
    return rows


if __name__ == "__main__":
    csv(OUT / "bowl.csv", sum(batch(bowl, list(range(7)), "bowl", 3), []))
    csv(
        OUT / "uniform.csv",
        batch(dense, [(s, b) for s in [0, 50] for b in [1e-4, 1e-6]], "dense", 4),
    )
