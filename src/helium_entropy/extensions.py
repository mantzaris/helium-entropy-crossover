"""Synthetic edge checks in scaled energy. All kernels here have public fixtures."""

from itertools import product
import numpy as np
from scipy.integrate import quad
from scipy.special import zeta
from .sources import write, RES
from .mechanisms import length
from .physics import state
from numpy.polynomial.legendre import leggauss


def fixture():
    nodes, g = leggauss(32)
    # Each clipping interval is left closed, right open. Equal-valued chords are atoms.
    for h, theta, k, phase in product(
        [0.05, 0.025, 0.0125, 0.00625],
        [0, 0.125, 0.25, 0.5],
        range(-6, 7),
        [0, 0.25, 0.5, 0.75],
    ):
        ratio = 2.0**k
        shift = theta**2
        lower, upper = shift - phase * ratio, shift + (1 - phase) * ratio
        x = np.arange(-12, 13) - theta
        a, b = x[:-1] ** 2, x[1:] ** 2
        lo = np.minimum(a, b)
        den = abs(b - a)
        u, v = [
            np.clip((cut - lo) / np.where(den > 0, den, 1), 0, 1)
            for cut in [lower, upper]
        ]
        flat = (den == 0) & (a >= lower) & (a < upper)
        u[flat] = 0
        v[flat] = 1
        span = v - u
        left = np.where(a < b, x[:-1], x[1:])
        scale = 37.4 * h * h
        s = (u[:, None] + v[:, None] + span[:, None] * nodes) / 2
        y = lo[:, None] + den[:, None] * s
        Q = 1.929 + h * (left[:, None] + np.where(a < b, 1, -1)[:, None] * s)
        factor = (
            Q**2 / 1.929**2 * np.expm1(8.57 / 0.7) / np.expm1((8.57 + scale * y) / 0.7)
        )
        weighted = span @ (factor @ g) / 2
        top = length(upper, theta)
        bot = length(lower, theta) if lower > shift else 0.0
        if lower == shift and theta == 0.5:
            assert flat.sum() == 1
        assert abs(span.sum() - (top - bot)) < 1e-12
        yield dict(
            h=h,
            theta=theta,
            phase=phase,
            k=k,
            ratio=ratio,
            width=ratio * scale,
            length=span.sum(),
            prediction=top - bot,
            smooth=2 * (np.sqrt(upper) - np.sqrt(max(0, lower))),
            weighted=weighted,
            atom=flat.sum(),
        )


def cold():
    Z = zeta(3)
    x = -np.log1p(-1 / Z)
    f = lambda u: (
        u * u * np.exp(-u) * 0.5 * (1 / (-np.expm1(-u) * Z) - 1) if u > 0 else 0
    )
    cont = quad(f, 0, x, epsabs=1e-14)[0]
    direct = quad(
        lambda u: abs(f(u)) * 0.5, 0, np.inf, epsabs=1e-12, epsrel=1e-12, limit=300
    )[0]
    assert abs(cont - direct) < 1e-10
    # Exactly one positive crossing. All complete cells below it contribute their full signed mass.
    for k, phase in product(range(-7, 6), [0.0, 0.375]):
        r = 2.0**k
        edges = np.r_[0, np.arange((1 - phase) * r, 64 + r, r)]
        j = np.searchsorted(edges, x)
        a, b = edges[j - 1 : j + 1]
        tv = quad(f, 0, a)[0] + max(0, quad(f, a, b)[0])
        yield dict(
            k=k,
            phase=phase,
            wT=r,
            tv=tv,
            cont=cont,
            direct=direct,
            MB_BE=1 / Z,
            cross=x,
            tail_start=edges[-1],
        )


def edges():
    for d, nu in [(1, 2), (1, 4), (2, 2), (3, 2)]:
        beta = d / nu
        for k in range(4, 15):
            w = 2.0 ** (-k)
            # Uniform transverse measure in the unit ball, gap 1 K and constant positive weight.
            p = np.diff(np.linspace(0, 1, 2**k + 1) ** beta)
            for a in [0.5, 4 / 3, 1.5, 2.0, 3.0, 5.0, 10.0]:
                moment = np.sum(p**a)
                critical = abs(a * (1 - beta) - 1) < 1e-10
                tau = min(a - 1, a * beta)
                yield dict(
                    d=d,
                    nu=nu,
                    beta=beta,
                    k=k,
                    width=w,
                    edge=p[0],
                    largest=p.max(),
                    alpha=a,
                    moment=moment,
                    tau=tau,
                    critical=critical,
                    scaled=moment / w**tau / (np.log(1 / w) if critical else 1),
                )


def chain():
    x, g = leggauss(32)
    for o, K, rt in product([1.0, 2.0], [1.0, 4.0], [0.2, 0.5, 1.0, 2.0]):
        T = rt * o
        top = np.sqrt(o**2 + 4 * K)
        occ = lambda e: 1 / np.expm1(e / T)

        def mass(span, high):
            q = (1 + x) * span / 2
            E = np.sqrt(o**2 + 4 * K * (np.cos(q / 2) if high else np.sin(q / 2)) ** 2)
            return span * (g @ occ(E)) / (2 * np.pi)

        def edge(d, e, high):
            return 2 * np.arcsin(np.sqrt(d * (2 * e + (-d if high else d)) / (4 * K)))

        for k, phase in product(range(4, 15), [0.0, 0.25, 0.5, 0.75]):
            w = 2.0 ** (-k)
            # Same accepted fraction at the two endpoints. Also test the actual common-origin grid below.
            wt = w * (1 - phase)
            wt2 = w * ((top - o) / w + phase) % w
            if wt2 < 1e-12:
                wt2 = w

            def branch(e, width, high):
                return mass(edge(width, e, high), high)

            def lead(e, width):
                return np.sqrt(2 * e * width / K) * occ(e) / np.pi

            a, b = branch(o, wt, False), branch(top, wt, True)

            def winner(e, cut, high):
                F = branch(e, cut, high)
                return max(F, branch(e, cut + w, high) - F)

            yield dict(
                omega=o,
                K=K,
                rt=rt,
                T=T,
                k=k,
                width=w,
                phase=phase,
                low=a,
                high=b,
                pred_low=lead(o, wt),
                pred_high=lead(top, wt),
                ratio=b / a,
                pred_ratio=lead(top, wt) / lead(o, wt),
                grid_ratio=winner(top, wt2, True) / winner(o, wt, False),
                upper_span=wt2,
            )


def helium_cold():
    for t in [10, 20, 30, 40]:
        for w in [1, 4, 16, 64]:
            z = state(250, t, w)
            a, b = [state(250, max(10, t + i), w) for i in [-1, 1]]
            yield dict(
                t=t,
                width=w,
                ratio=z.mb_ratio,
                tv=z.mb_tv,
                N=z.N,
                rho=z.rho,
                L=np.log(b.rho / a.rho) / np.log(b.T / a.T),
                L_N=np.log(b.N / a.N) / np.log(b.T / a.T),
            )


def synthetic(public_only=False):
    for name, fn in [
        ("edge_fixture", fixture),
        ("phonon", cold),
        ("exponents", edges),
        ("chain", chain),
    ]:
        write(RES / (name + ".csv"), list(fn()))
    if not public_only:
        write(RES / "cold_helium.csv", list(helium_cold()))


if __name__ == "__main__":
    import sys

    synthetic("--public" in sys.argv)
