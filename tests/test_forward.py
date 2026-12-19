from helium_entropy.forward import shannon, encode, window, baseline
from helium_entropy.physics import integrate
from helium_entropy.library import Library
import numpy as np
from scipy.optimize import minimize


def test_decoder():
    f = np.array([[0.0, 0], [1, 1], [2, 2], [4, 4]])
    p = np.array([0.19, 0.36, 0.28, 0.17])
    m = p @ f

    def valid(fn):
        a = fn(f, m)
        p[:] = p[::-1]
        b = fn(f, m)
        return np.array_equal(a, b)

    assert valid(lambda f, m: shannon(f, m)[0])
    assert not valid(lambda f, m: p.copy())
    r, info = shannon(f, m)
    assert info["rank"] == 1
    opt = minimize(
        lambda p: p @ np.log(p),
        np.ones(4) / 4,
        method="SLSQP",
        constraints={"type": "eq", "fun": lambda p: [p.sum() - 1, p @ f[:, 0] - m[0]]},
        bounds=[(1e-10, 1)] * 4,
        tol=1e-13,
    )
    np.testing.assert_allclose(r, opt.x, atol=1e-7)
    d = np.arange(1.0, 5)
    f = np.c_[f[:, 0], np.log(d)]
    np.testing.assert_allclose(
        shannon(f, p @ f)[0], shannon(f, p @ f, d)[0], atol=1e-10
    )


def test_phi():
    lib = Library("rbf", 0.15, np.eye(8))
    u = np.array([0.001, 0.02, 0.25])
    np.testing.assert_allclose(lib.phi([0.0, 1.0]), 0, atol=1e-13)
    np.testing.assert_allclose(
        (lib.phi(u + 1e-7) - lib.phi(u - 1e-7)) / 2e-7,
        lib.phi(u, 1),
        rtol=1e-6,
        atol=1e-6,
    )
