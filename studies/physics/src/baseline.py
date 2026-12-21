from common import *
from scipy.special import ndtr, pbdv, zeta
from scipy.integrate import quad
from scipy.optimize import minimize_scalar, brentq
from helium_entropy.sources import curve, DEV, TEST
from helium_entropy.external import svp

KB = 1.380649e-23
HB = 6.62607015e-34 / (2 * np.pi)
C = 1e30 / (2 * np.pi**2)


def grid(P, t=35):
    return (
        svp()
        if P == 0
        else curve(int(P), int(t), "development" if P in DEV else "reserved")
    )


def split(q, e):
    ix = np.where((q >= 0.8) & (q <= 1.5))[0]
    i = ix[np.argmax(e[ix])]
    j = i + np.argmin(e[i:])
    return i, j


def nodes(q, e, n=16, maxstep=0.25, cut=None):
    z = np.maximum(1, np.ceil(np.abs(np.diff(e)) / maxstep).astype(int))
    ids = np.repeat(np.arange(len(z)), z)
    left = (
        q[ids]
        + np.diff(q)[ids]
        * (np.arange(len(ids)) - np.repeat(z.cumsum() - z, z))
        / z[ids]
    )
    breaks = np.unique(np.r_[left, q[-1], [] if cut is None else [cut]])
    g, a = np.polynomial.legendre.leggauss(n)
    Q = (breaks[:-1, None] + (1 + g) * np.diff(breaks)[:, None] / 2).ravel()
    return Q, np.interp(Q, q, e), C * Q**2 * (np.diff(breaks)[:, None] * a / 2).ravel()


def thermo(Q, E, M, T, cut):
    x = E / T
    n = 1 / np.expm1(x)
    vs = [
        n,
        HB**2 * 1e20 / (3 * KB * T) * Q**2 * n * (1 + n),
        KB * E * n,
        KB * x**2 * n * (1 + n),
        KB * (x * n - np.log(-np.expm1(-x))),
    ]
    ans = {}
    for k, v in zip(["N", "rho", "U", "Cv", "entropy"], vs):
        a = M * v
        ans[k] = a.sum()
        ans["share_" + k] = a[Q >= cut].sum() / ans[k]
    return ans


def old(P, t, sig=0):
    q, e = grid(P, t)
    T = t / 100
    i, j = split(q, e)
    cut = 1.103 if P == 0 else q[i]
    w = 4 / 256
    edges = np.arange(0, 28, w)
    x = np.unique(
        np.r_[
            q,
            cut,
            np.concatenate(
                [
                    np.interp(
                        edges[(edges > min(a, b)) & (edges < max(a, b))],
                        sorted([a, b]),
                        [l, r] if a < b else [r, l],
                    )
                    for a, b, l, r in zip(e, e[1:], q, q[1:])
                ]
            ),
        ]
    )
    Q, E, M = nodes(x, np.interp(x, q, e), 12)
    N = M / np.expm1(E / T)

    def mass(sel):
        z = E[sel]
        a = N[sel]
        if sig == 0:
            return np.bincount((z / w).astype(int), weights=a, minlength=len(edges))
        u = np.arange(-int(np.ceil(10 * sig / w)) - 1, int(np.ceil(10 * sig / w)) + 2)
        k = (z[:, None] / w).astype(int) + u
        p = ndtr((k * w - z[:, None]) / sig)
        keep = (k[:, :-1] >= 0) & (k[:, :-1] < len(edges))
        return np.bincount(
            k[:, :-1][keep],
            weights=(a[:, None] * np.diff(p))[keep],
            minlength=len(edges),
        )

    return np.log(mass(Q >= cut).max() / mass(Q < cut).max()), thermo(Q, E, M, T, cut)


def audit(out):
    ref = read("reference").query("t==70 and width==4").iloc[0]
    s = old(250, 70)[1]
    a = []

    def row(name, new, ref, lo=None, hi=None):
        a.append(
            dict(
                check=name,
                recomputed=new,
                previous=ref,
                residual=new - ref,
                log_left=lo,
                log_right=hi,
            )
        )

    row("count", s["share_N"], ref.fr)
    row("normal", s["share_rho"], ref.rr)
    for P, sig, t in [(250, 0, 70), (250, 0.05, 79), (0, 0, 73)]:
        lo = old(P, t, sig)[0]
        hi = old(P, t + 1, sig)[0]
        assert lo < 0 < hi
        r = (t - lo / (hi - lo)) / 100
        target = (
            read("blur").query("width==4 and scale==1 and sigma==@sig").iloc[0].root
            if P
            else read("external_switch").query("width==4 and end==3.6").dom.iloc[0]
        )
        row(f"legacy_{P}_{sig}", r, target, lo, hi)
    row(
        "SVP_Cv",
        old(0, 70)[1]["Cv"] * 27.5793e-6,
        read("external_validation").query("t==70").Cv.iloc[0],
    )
    d = read("resolution")
    for kind, values in [("linear", [14.174, 6.485]), ("pchip", [5.246, 7.132])]:
        for key, y in zip(["dilute", "sampled"], values):
            row(kind + key, d[d.kind == kind][key + "_error"].abs().median() * 1000, y)
    assert max(abs(r["residual"]) for r in a[:6]) < 1e-9
    print(pd.DataFrame(a))
    csv(out / "audit.csv", a)
    return ["audit.csv"]


def kernel(z, w, s):
    t = -np.abs(z)
    if not s:
        return (np.abs(z) <= w / 2).astype(float)
    return ndtr((t + w / 2) / s) - ndtr((t - w / 2) / s)


def amp(s):
    if s == 0:
        return 2.0, 0.5, 2.0
    scale = max(1.0, s)
    w = 1 / scale
    sig = s / scale

    def A(y):
        return (
            2
            * np.sqrt(scale)
            * quad(
                lambda v: kernel(y - v * v, w, sig),
                0,
                np.sqrt(max(y + w / 2, 0) + 12 * sig),
                epsabs=1e-13,
                points=np.sqrt(np.maximum(0, [y - w / 2, y + w / 2])),
                limit=160,
            )[0]
        )

    def B(y):
        return (
            2
            * np.sqrt(scale)
            * quad(
                lambda u: (
                    (
                        np.sqrt(max(y + w / 2 - u * sig, 0))
                        - np.sqrt(max(y - w / 2 - u * sig, 0))
                    )
                    * np.exp(-u * u / 2)
                    / np.sqrt(2 * np.pi)
                ),
                -12,
                12,
                points=[(y - w / 2) / sig, (y + w / 2) / sig],
                epsabs=2e-13,
                limit=250,
            )[0]
        )

    sol = minimize_scalar(
        lambda y: -A(y), bounds=(0.0, 2.0), method="bounded", options={"xatol": 2e-10}
    )
    return -sol.fun, sol.x * scale, B(sol.x)


def fixtures(out):
    a = []
    for s in [
        0,
        0.08,
        0.16,
        0.25,
        0.32,
        0.5,
        0.64,
        1,
        1.28,
        2,
        2.56,
        4,
        5.12,
        8,
        12.8,
        16,
        32,
        64,
    ]:
        y, z, b = amp(s)
        a.append(dict(s=s, A=y, center=z, second=b, error=y - b, scaled=np.sqrt(s) * y))
    assert max(abs(r["error"]) for r in a) < 1e-9
    c = lambda y: np.exp(-y * y / 4) * pbdv(-0.5, -y)[0] / np.sqrt(2)
    z = minimize_scalar(lambda y: -c(y), bounds=(0, 2), method="bounded").x
    lim = (
        2
        * quad(lambda u: np.exp(-0.5 * (u * u - z) ** 2) / np.sqrt(2 * np.pi), 0, 9)[0]
    )
    assert abs(c(z) - lim) < 1e-11
    print("limit", z, lim)
    a.append(dict(s=np.inf, A=0, center=z, second=c(z), error=c(z) - lim, scaled=lim))
    csv(out / "fixtures.csv", a)
    rows = []
    for t in [0.035, 0.07, 0.14, 0.28]:
        q = np.linspace(0, 2, 81)
        n = thermo(*nodes(q, 20 * q), t, 1.0)
        y = n["N"] / (2 * C * zeta(3) * (t / 20) ** 3)
        a0 = 37.0
        q0 = 1.9
        gap = 8.5
        v = quad(
            lambda x: (q0 + x) ** 2 * np.exp(-a0 * x * x / t), -0.8, 0.8, epsabs=1e-14
        )[0]
        rows.append(
            dict(
                T=t,
                acoustic=y,
                Cv=n["Cv"] / t**3,
                rho=n["rho"] / t**4,
                shell=v / (q0 * q0 * np.sqrt(np.pi * t / a0)),
                expected=1 + t / (2 * a0 * q0 * q0),
            )
        )
    assert max(abs(z["shell"] - z["expected"]) for z in rows) < 1e-10
    csv(out / "powers.csv", rows)
    return ["fixtures.csv", "powers.csv"]
