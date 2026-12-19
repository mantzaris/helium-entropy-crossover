"""Value-space projection, continuation and shape constraints."""

import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import linprog, minimize_scalar
from .physics import state
from .forward import features
from .sources import archive

SHIFT = 1e-5


class Library:
    def __init__(self, kind, top, projection):
        self.kind = kind
        self.top = top
        self.L = np.log1p(top / SHIFT)
        self.projection = projection
        if kind == "bspline":
            self.bs = BSpline(
                np.r_[np.zeros(4), np.linspace(0, 1, 8)[1:-1], np.ones(4)],
                np.eye(10),
                3,
            )
        self.zero = self.raw([0], 0)
        self.chord = self.raw([1], 0) - self.zero

    @classmethod
    def legacy(cls, kind):
        z = np.load(
            archive(kind) / "source" / "frozen_libraries" / kind / "library.npz"
        )
        lib = cls(kind, z["nodes"][-2], z["projection"])
        lib.scale = z["scale"]
        lib.seed = z["seed"]
        np.testing.assert_allclose(lib.phi(z["nodes"]), z["phi"], atol=2e-10)
        return lib

    def basis(self, t, order):
        if self.kind == "bspline":
            return self.bs(t, nu=order)
        if self.kind == "chebyshev":
            coef = np.polynomial.chebyshev.chebder(np.eye(9), m=order, axis=0)
            return 2**order * np.polynomial.chebyshev.chebval(2 * t - 1, coef).T
        x = t[:, None] - np.linspace(0, 1, 6)
        b = np.exp(-x * x / 0.18)
        if order == 1:
            b *= -x / 0.09
        if order == 2:
            b *= (x * x / 0.09 - 1) / 0.09
        return np.column_stack(
            [
                np.full(len(t), order == 0),
                t if not order else np.full(len(t), order == 1),
                b,
            ]
        )

    def raw(self, u, order):
        u = np.atleast_1d(u)
        x = np.minimum(u, self.top)
        t = np.log1p(x / SHIFT) / self.L
        a = (x + SHIFT)[:, None]
        d = (u - x)[:, None]
        if order == 0:
            v = self.basis(t, 0) @ self.projection
            if not d.any():
                return v
        g = (self.basis(t, 1) @ self.projection) / (self.L * a)
        if order == 1 and not d.any():
            return g
        h = (self.basis(t, 2) @ self.projection) / (self.L * a) ** 2 - g / a
        if order == 2:
            return h
        if order == 1:
            return g + d * h
        return v + d * (g + d * h / 2)

    def phi(self, u, order=0):
        u = np.atleast_1d(u)
        v = self.raw(u, order)
        if order == 0:
            return v - self.zero - u[:, None] * self.chord
        return v - self.chord if order == 1 else v

    def metric(self, cap=1.0):
        grid = np.unique(np.r_[0, np.geomspace(1e-12, min(self.top, cap), 256), cap])
        x, w = np.polynomial.legendre.leggauss(12)
        d = np.diff(grid) / 2
        u = (grid[:-1, None] + d[:, None] * (1 + x)).ravel()
        weights = (d[:, None] * w).ravel()
        return u, weights, self.phi(u)

    def sample(self, n):
        return SHIFT * np.expm1(np.linspace(0, self.L, n))

    def minimum(self, b):
        u = self.check
        v = self.K @ b
        ids = np.where((v[1:-1] < v[:-2]) & (v[1:-1] <= v[2:]))[0] + 1
        candidates = [(v[0], 0.0), (v[-1], self.top)]
        for i in ids:
            r = minimize_scalar(
                lambda x: -(self.phi([x], 2) @ b).item(),
                bounds=(u[i - 1], u[i + 1]),
                method="bounded",
                options={"xatol": 1e-16},
            )
            candidates.append((r.fun, r.x))
        return min(candidates)

    def center(self):
        self.check = self.sample(4097)
        self.K = -self.phi(self.check, 2)
        K = self.K[::2]
        n = len(self.scale)
        for _ in range(16):
            k = K * 1e-4
            r = np.maximum(np.linalg.norm(k, axis=1), 1e-30)
            opt = linprog(
                np.r_[np.zeros(n), -1.0],
                A_ub=np.c_[-k, np.ones(len(k))] / r[:, None],
                b_ub=np.zeros(len(k)),
                A_eq=np.r_[self.scale * 1e-4, 0][None],
                b_eq=[1],
                bounds=[(None, None)] * n + [(0.001, None)],
                method="highs",
                options={
                    "primal_feasibility_tolerance": 1e-10,
                    "dual_feasibility_tolerance": 1e-10,
                },
            )
            if not opt.success:
                raise ArithmeticError(opt.message)
            self.seed = opt.x[:-1] * 1e-4
            v, x = self.minimum(self.seed)
            if v >= 0.000999:
                return self
            K = np.vstack([K, -self.phi([x], 2)])
        raise ArithmeticError("center curvature")


def learn(w, change="base", name="F7", kind="rbf", delete=None, cut=False, phase=0.0):
    # The truncated dispersion never reaches 15 K. Its tail column is identically zero.
    if change.startswith("low") and name in ("F7", "log") and delete is None:
        delete = 6
    data = []
    for t in range(10, 211, 10):
        z = state(250, t, w, change=change, phase=phase)
        ix = z.p >= 1e-13 if cut else z.D > 0
        f = features(z.E[ix], z.D[ix] / z.D.sum(), name)
        if delete is not None:
            f = np.delete(f, delete, axis=1)
        data.append((z.p[ix] / z.p[ix].sum(), f, np.full(sum(ix), 1 / (21 * sum(ix)))))
    p, F, W = map(np.concatenate, zip(*data))
    W = np.sqrt(W[:, None])
    lib = Library(kind, max(p), np.eye({"rbf": 8, "chebyshev": 9, "bspline": 10}[kind]))
    B = lib.basis(np.log1p(p / SHIFT) / lib.L, 0)
    coef = np.linalg.lstsq(B * W, F * W, rcond=1e-9)[0]
    lib = Library(kind, max(p), coef)
    v = p - p.mean()
    lib.scale = -v @ lib.phi(p, 1) / (v @ v)
    return lib.center()
