import numpy as np
from helium_entropy.inverse import order, exact, moment_bound
from helium_entropy.rankings import hinge_game, hinge_matrix


def test_order():
    f = np.arange(4.0)[:, None]
    assert order(np.ones(4) / 4, f)[0] == 0
    assert order(np.array([0.4, 0.3, 0.2, 0.1]), f)[0] == 0
    assert order(np.array([0.3, 0.3, 0.25, 0.15]), f)[0] == 2
    p = np.array([0.15, 0.4, 0.25, 0.2])
    assert order(p, f)[0] == 2
    v = exact(f, p, np.array([[1, 0], [1, 2]]))
    assert float(v[0]) == 0.5
    assert moment_bound(p, f, 1, 2) >= 0.075 - 1e-10


def test_hinges():
    p = np.array([[0.5, 0.5, 0], [0.7, 0.16, 0.14]])
    knots, H = hinge_matrix(p)
    for j in (0, 1):
        lo, hi, _, _ = hinge_game(H, j, np.arange(len(knots)))
        np.testing.assert_allclose(lo, hi, atol=1e-8)
        assert lo > 0
