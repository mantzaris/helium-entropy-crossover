import numpy as np
import pytest
from scipy.special import zeta
from helium_entropy.physics import integrate, C, R, KB, window, state, response
from helium_entropy.sources import VIEW


def test_linear():
    q = np.linspace(0, 3, 61)
    b = 20.0
    T = 0.5
    z = integrate(q, b * q, T, 1.0)
    np.testing.assert_allclose(
        [z.N, z.rho, z.s],
        [
            2 * C * zeta(3) * (T / b) ** 3,
            R * C / T * (T / b) ** 5 * 24 * zeta(4),
            8 * C * KB * zeta(4) * (T / b) ** 3,
        ],
        rtol=1e-8,
    )
    assert abs(z.mb_ratio - 1 / zeta(3)) < 1e-11
    with pytest.raises(ValueError):
        integrate(q, b * q, T, 0, 0.0)


def test_repeated_and_flat():
    q = np.arange(5.0) / 2
    y = np.array([0, 1, 2, 1, 1])
    z = integrate(q, y, 0.7, 1)
    assert z.hi[64] > 0 and z.lo[64] > 0
    np.testing.assert_allclose(z.D.sum(), C * 8 / 3)
    np.testing.assert_allclose(z.A.sum(), C * 32 / 5)
    for phase in (0, 0.25, 0.5, 0.75):
        a = integrate(q, y, 0.7, 1, phase=phase)
        W = window(a.edges)
        np.testing.assert_allclose(W.sum(0), 1, atol=1e-12)
        assert (
            abs(W @ (a.p - z.p[: len(a.p)])).sum()
            <= abs(a.p - z.p[: len(a.p)]).sum() + 1e-12
            if len(a.p) == len(z.p)
            else True
        )


@pytest.mark.skipif(not VIEW.exists(), reason="private integration")
def test_anchor():
    z = state(250, 70, details=True)
    np.testing.assert_allclose(
        [z.N, z.fr, z.rr], [5.446747e24, 0.0406502, 0.9255785], rtol=1e-5
    )
    np.testing.assert_allclose(
        z.p.reshape(-1, 4).sum(1), state(250, 70, 16).p, atol=1e-12
    )
    assert abs(z.rho - response(z, z.p).sum() - z.var.sum() - z.cov.sum()) < 1e-12
    np.testing.assert_allclose(z.rho, state(250, 70, direct=True).rho, rtol=1e-10)
