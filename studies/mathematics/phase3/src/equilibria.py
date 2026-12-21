"""Ancillary comparison of information supplied as additional physical equilibria."""

from ranking import *
from solver import conic


def added():
    P = np.array([[13, 11, 7, 1], [15, 9, 5, 3]]) / 32
    F = np.vander(np.arange(4), 3, increasing=True)
    # Tuning field in a four-level equally spaced ladder with quadratic reference entropy.
    rows = []
    for m in range(7):
        controls = [np.full(4, 0.25)] + [
            0.25 + v * np.array([3, 1, -1, -3]) / 32
            for v in [1, 2, 1.5, 0.5, 2.5][: max(0, m - 1)]
        ]
        X = list(P) + controls[:m]
        A = [F, F] + [F[:, :2]] * m
        c = np.r_[1.0, -1.0, np.zeros(m)]
        sol = [conic(X, A, d * c, whiten=True, tol=1e-10) for d in [1, -1]]
        assert max(a["violation"] for a in sol) < 1e-8
        rows.append(
            dict(
                extra=m,
                inner=sum(a["lower"] for a in sol),
                outer=sum(a["upper"] for a in sol),
                possible=1 + int(min(a["lower"] for a in sol) > 1e-9),
            )
        )
    csv(OUT / "additional_equilibria.csv", rows)


if __name__ == "__main__":
    added()
