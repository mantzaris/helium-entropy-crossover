import numpy as np
from itertools import product
import pytest
from helium_entropy.sources import curve, TEST
from helium_entropy.paths import shortest, force, segments
from helium_entropy.decisions import classify, verdict, maximum, switch


def test_split():
    for p in TEST:
        with pytest.raises(PermissionError):
            curve(p, 70)
        with pytest.raises(PermissionError):
            curve(p, 70, "prediction")


def test_graph():
    layers = [np.array([[i], [i + 1.0]]) for i in range(3)]
    scores = [np.array([1.0, 3.0]), np.array([2.0, 4.0]), np.array([2.0, 1.0])]
    costs = [
        (
            100 * sum(np.diff([l[j, 0] for l, j in zip(layers, x)]) ** 2),
            [s[j] for s, j in zip(scores, x)],
        )
        for x in product(range(2), repeat=3)
    ]
    assert shortest(layers)[0] == min(costs)[0]
    for i in range(3):
        assert force(layers, scores, i) == min(c for c, s in costs if s[i] == max(s))
    assert list(map(list, segments([1, 0, 1, 1]))) == [[0, 1], [2, 4]]


def test_rules():
    for sign in [-1, 1]:
        for a, d, out in [
            (0.04, 0.05, (True, False)),
            (0, 0.05, (False, True)),
            (0.025, 0.05, (False, False)),
            (0.01, 0.01, (False, False)),
            (0.01, 0.03, (False, True)),
        ]:
            assert classify(a * sign, d * sign)[1:] == out
    assert verdict([0.04] * 4 + [np.nan], [0.05] * 5)[0] == "tracking"
    assert not maximum(range(4), [1, 2, np.nan, 0])["resolved"]
    assert not maximum(range(4), [1, 2, 0, 2])["resolved"]
    assert maximum(range(4), [1, 2, 2, 0])["peak"] == 1.5
    assert switch(range(4), [-1, 0, 0, 1])["root"] == 1.5


def test_jensen():
    p = np.array([0.15, 0.40, 0.25, 0.20])
    u = np.ones(4) / 4
    assert np.isclose(p @ np.arange(4), 1.5) and p @ p > u @ u
