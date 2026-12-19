"""Forward solution and constrained generator fits on independent targets."""

import numpy as np
import ctypes as ct
from pathlib import Path
from functools import lru_cache
from scipy.optimize import minimize, LinearConstraint
from scipy.linalg import null_space
from .physics import window
from .forward import encode, span, shannon, quality
from .library import SHIFT
import time


@lru_cache(None)
def kernel():
    fn = ct.CDLL(str(Path("local/solver.so").resolve())).solve
    fn.argtypes = (
        [ct.c_int] * 3
        + [np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")] * 8
        + [ct.c_int, ct.c_double]
    )
    fn.restype = ct.c_int
    return fn


class Shape:
    def __init__(self, lib, n=2049):
        self.lib = lib
        self.x = np.r_[lib.sample(n), 1.0]
        self.H = lib.phi([0], 1) - lib.phi(self.x, 1)
        self.H[0] = 0
        self.K = -lib.phi(self.x, 2)
        self.b0 = lib.seed
        U = null_space(lib.scale[None])
        _, s, V = np.linalg.svd(self.H[:-1] @ U, full_matrices=False)
        self.A = U @ V.T * (np.sqrt(n - 1) * lib.top * 0.08 / s)
        self.Z = np.linalg.pinv(self.A)
        # Scale is eliminated. Curvature is tested on a denser grid after fitting.
        self.ineq = self.K[:-1:8] @ self.A
        self.rhs = 0.001 - self.K[:-1:8] @ self.b0
        scale = np.maximum(np.linalg.norm(self.ineq, axis=1), 1e-15)
        self.constraint = LinearConstraint(
            self.ineq / scale[:, None], self.rhs / scale, np.inf
        )
        self.tab = self.H @ self.A

    def make(self, v):
        return self.b0 + self.A @ v

    def coords(self, b):
        return self.Z @ (b - self.b0)


class Decoder:
    def __init__(self, f, m):
        self.f = f
        self.m = m
        A = np.c_[np.ones(len(f)), span(f, m)]
        Q, T = np.linalg.qr(A)
        self.Q = np.ascontiguousarray(Q)
        self.d = Q.shape[1]
        self.mom = np.linalg.solve(T.T, np.eye(self.d)[0])
        r = shannon(f, m)[0]
        self.start = r
        self.theta = None

    def solve(self, shape, b, cold=True):
        x = shape.x
        hp = shape.H @ b
        curv = shape.K @ b
        if curv.min() < 0 or np.diff(hp).min() <= 0:
            return None
        r = np.empty(len(self.Q))
        w = np.empty_like(r)
        for attempt in [1, 2] if cold else [0, 1, 2]:
            if attempt == 0 and not cold and self.theta is not None:
                theta = self.theta.copy()
            elif attempt != 2:
                theta = self.Q.T @ np.interp(self.start, x, hp)
            else:
                theta = self.Q.T @ np.full(len(r), np.interp(1 / len(r), x, hp))
            it = kernel()(
                len(r),
                self.d,
                len(x),
                x,
                hp,
                curv,
                self.Q,
                self.mom,
                theta,
                r,
                w,
                75,
                3e-14,
            )
            if it >= 0 or (
                abs(r.sum() - 1) < 8e-11 and max(abs(r @ self.f - self.m)) < 2e-9
            ):
                self.theta = theta
                return r, w, theta
            if it == -3:
                return None
        return None


class Fit:
    def __init__(
        self,
        z,
        shape,
        name="F7",
        win=1 / 16,
        delete=None,
        overlap=0.5,
        support="physical",
    ):
        ix, f, m, _ = encode(z, name, support, delete=delete)
        self.z = z
        self.ix = ix
        self.p = z.p[ix] / z.p[ix].sum()
        self.e = z.E[ix]
        self.shape = shape
        self.W = window(z.edges, win, overlap)[:, ix]
        self.soft = (1 - overlap) if win else 1
        self.d = Decoder(f, m)
        self.evals = 0

    def evaluate(self, b, cold=True, check=True):
        self.evals += 1
        a = self.d.solve(self.shape, b, cold)
        if a is None:
            return None
        r, w, theta = a
        lib = self.shape.lib
        q = quality(self.p, r, self.e, self.W)
        row = dict(b=b, r=r, w=w, theta=theta, q=q)
        if check:
            residual = np.max(abs(r @ self.d.f - self.d.m))
            v = self.d.Q @ theta
            hp = (lib.phi([0], 1) - lib.phi(r, 1)) @ b
            defect = np.max(abs(hp - np.clip(v, 0, (self.shape.H[-1] @ b))))
            if (
                residual > 1e-8
                or abs(r.sum() - 1) > 1e-10
                or defect > 1e-7
                or abs(lib.scale @ b - 1) > 1e-7
            ):
                return None
            row.update(
                resid=residual,
                kkt=defect,
                score=float(lib.phi(r).sum(0) @ b),
                target=float(lib.phi(self.p).sum(0) @ b),
            )
        return row

    def deriv(self, out):
        q = self.d.Q
        w = out["w"]
        r = out["r"]
        # Exact derivative of the stationarity equations, restricted to the active face.
        h = self.shape.lib.phi([0], 1) - self.shape.lib.phi(r, 1)
        J = h @ self.shape.A
        K = q.T @ (w[:, None] * q)
        return w[:, None] * (
            q @ np.linalg.lstsq(K, q.T @ (w[:, None] * J), rcond=1e-13)[0] - J
        )

    def optimize(self, seed=None, limit=24):
        shape = self.shape
        init = shape.b0 if seed is None else seed
        v = shape.coords(init)
        best = []
        hist = []

        def objective(v):
            b = shape.make(v)
            out = self.evaluate(b, False, False)
            if out is None:
                return 10.0, np.zeros_like(v)
            best.append((out["q"][1], out["q"][0], b))
            err = self.W @ (out["r"] - self.p)
            a = np.hypot(err, eps * self.soft)
            dl = self.W.T @ (err / a)
            return float(0.5 * np.sum(a - eps * self.soft)), 0.5 * (
                dl @ self.deriv(out)
            )

        for eps in [1e-5, 1e-7]:
            opt = minimize(
                objective,
                v,
                jac=True,
                method="SLSQP",
                constraints=[shape.constraint],
                options={"maxiter": limit, "ftol": 1e-10},
            )
            hist.append(opt.status)
            if best:
                v = shape.coords(min(best, key=lambda x: x[:2])[2])
        for _, __, b in sorted(best, key=lambda a: a[:2]):
            if (shape.K @ b).min() < 0.000999:
                continue
            if shape.lib.minimum(b)[0] < 0.000999:
                continue
            result = self.evaluate(b)
            if result is not None:
                result.update(log=hist)
                return result
        return None
