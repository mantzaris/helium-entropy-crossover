"""An order test on all four-cell strict permutations plus tied levels."""

from itertools import permutations
import numpy as np
from helium_entropy.inverse import order, moment_bound


def test_all_scalar_energy_orders():
    x = np.arange(4.0)[:, None]
    for levels in permutations([0.1, 0.2, 0.3, 0.4]):
        p = np.array(levels)
        status, _ = order(p, x)
        assert (status == 0) == bool((np.diff(p) > 0).all() or (np.diff(p) < 0).all())
    assert order(np.ones(4) / 4, x)[0] == 0
    assert order(np.array([0.125, 0.125, 0.25, 0.5]), x)[0] == 2
    assert (
        order(
            np.array([0.125, 0.125, 0.25, 0.5]), np.array([0.0, 0.0, 1.0, 2.0])[:, None]
        )[0]
        == 0
    )


def test_moment_relaxation_is_a_lower_bound():
    x = np.arange(4.0)[:, None]
    p = np.array([0.15, 0.4, 0.25, 0.20])
    uniform = np.ones(4) / 4
    assert np.isclose((uniform - p) @ x, 0)
    for a, b in permutations(range(4), 2):
        if p[a] > p[b]:
            e = moment_bound(p, x, a, b)
            assert (p[a] - p[b]) / 2 - 1e-11 <= e <= abs(p - uniform).sum() / 2 + 1e-11
