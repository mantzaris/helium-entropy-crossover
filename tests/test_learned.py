from pathlib import Path
import pytest
import numpy as np
from helium_entropy.learned import Shape, Fit, Decoder
from helium_entropy.library import Library, learn
from helium_entropy.physics import state
from helium_entropy.sources import VIEW, archive

pytestmark = pytest.mark.skipif(
    not VIEW.exists() or not Path("local/solver.so").exists(),
    reason="compiled integration",
)


def test_forward_replay():
    lib = Library.legacy("rbf")
    s = np.load(archive("rbf") / "paths/w00625_zero_rbf.npz")
    a = Fit(state(250, 70), Shape(lib), support="legacy")
    x = a.evaluate(s["beta"][60])
    assert x and x["kkt"] < 1e-7 and x["resid"] < 1e-8
    np.testing.assert_allclose(x["r"], s["forward"][60, a.ix], atol=1e-7)


def test_sensitivity():
    lib = learn(4)
    z = state(250, 70)
    s = Shape(lib)
    a = Fit(z, s)
    x = a.evaluate(lib.seed)
    J = a.deriv(x)
    u = np.eye(6)[-1] * 1e-5
    diff = (a.evaluate(s.make(u))["r"] - a.evaluate(s.make(-u))["r"]) / 2
    np.testing.assert_allclose(diff, J @ u, atol=2e-9)
    d = Decoder(a.d.f, a.d.m)
    z.p[:] = 0
    np.testing.assert_allclose(d.solve(s, lib.seed)[0], x["r"], atol=1e-12)
