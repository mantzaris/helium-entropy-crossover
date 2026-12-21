import sys
from pathlib import Path

sys.path[:0] = [
    str(Path(__file__).resolve().parents[1] / "src"),
    str(Path(__file__).resolve().parents[2]),
]
from inverse_baseline import *
from solver import *
import pytest


def test_signs():
    for u in (-1, 1):
        for ext in (False, True):
            p, q = pair()
            g = example(u, ext)
            assert sum(primitive(v, g) for v in p) - sum(
                primitive(v, g) for v in q
            ) == F(u, 512 if ext else 2048)
            assert all(deriv(v, g) == F(1, 2) - v for v in p + q)


def test_joint():
    p, q = np.array(pair(), float)
    x, c = counts([p, q])
    d = 0.5 - x
    l, u = box(x, d)
    for t in [1, -1]:
        b = t * (c[0] - c[1])
        z, v = greedy(b, l, u)
        assert z == 1 / 512 and abs(lp(b, l, u)[0] - z) < 1e-10
        pos, D = interpolate(x, d, v, 0.5, 1.5)
        assert np.all(D >= 0) and np.all(pos + D <= np.diff(x) + 1e-15)
    for bad in [v + 0.01, -v]:
        with pytest.raises(ValueError):
            interpolate(x, d, bad, 0.5, 1.5)
    with pytest.raises(AssertionError):
        counts([p * 1.1, q])
    with pytest.raises(AssertionError):
        box(x, 2 * d)


def test_cone():
    f = np.vander(np.arange(4.0), 3, increasing=True)
    for c in [[1, -1], [-1, 1]]:
        r = conic(np.array(pair(), float), [f, f], c)
        print(r["lower"], r["upper"], r["violation"])
        assert (
            r["lower"] >= 1 / 512 - 1e-9
            and r["violation"] < 1e-8
            and abs(r["gap"]) < 1e-7
        )


def test_face_ties():
    i = np.arange(4)
    f = np.c_[np.ones(4), i, i]
    assert mineps([np.array([1.0, 0, 0, 0])], [f]) < 1e-10
    assert mineps([np.array([0.4, 0.1, 0.4, 0.1])], [f]) > 0.05
    assert mineps([np.array([0.2, 0.3, 0.3, 0.2])], [f]) > 0.01
    assert mineps([np.ones(4) / 4], [f]) == 0
    p, q = np.array(pair(), float)
    x, c = counts([p, q])
    l, u = box(x, 0.5 - x, 1, 1)
    assert np.all(l == u)
    with pytest.raises(ValueError):
        box(x, 0.5 - x + np.r_[0.0, 0.2, np.zeros(len(x) - 2)])


def test_permute():
    p, q = np.array(pair(), float)
    for s in itertools.permutations(range(4)):
        a, b = counts([p[list(s)], q])
        c, d = counts([p, q])
        assert np.array_equal(b, d)


def test_exact_dual_path():
    from certificates import latent, protected

    for j in range(65):
        e = F(j, 2048)
        b = max(F(0), (4 - 256 * e) / 10)
        assert latent(e)[1] == (8 - 10 * b * b) / 1024
    assert latent(F(0))[1] == F(1, 160)
    assert latent(F(1, 64))[1] == F(1, 128)
    assert protected()[1:] == ("-83/13824", "1/512")


def test_forward_oracle():
    from synthetic import sample, forward, dtrue

    z = np.linspace(-1, 1, 8)
    f = np.c_[z, z * z]
    for d in (0, 0.25, 0.45):
        p, m = sample(f, np.array([0.027, 0.012]), d)
        X = np.c_[np.ones(8), f]
        assert (
            np.allclose(X @ m, dtrue(p, d), atol=1e-13, rtol=0)
            and abs(sum(p) - 1) < 1e-12
        )
        obj, eq = forward(p, X, d)
        assert obj < 1e-11 and eq < 1e-11


def test_noise_mesh():
    from derivative_noise import extremal

    for j in range(3, 22):
        delta = F(1, 2**j)
        _, z = extremal(j)
        assert 0 < z < 2 * delta
    assert z / (delta / 2) > F(39999, 10000)
