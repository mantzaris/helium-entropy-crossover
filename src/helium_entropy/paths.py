"""Min-cost paths on a finite graph, including forced peak tests."""

import numpy as np
from scipy.spatial.distance import cdist


def shortest(layers, cost=None, allowed=None):
    if cost is None:
        cost = [np.zeros(len(x)) for x in layers]
    if allowed is None:
        allowed = [np.ones(len(x), bool) for x in layers]
    back = []
    d = np.where(allowed[0], cost[0], np.inf)
    for i in range(1, len(layers)):
        u = d[:, None] + cdist(layers[i - 1], layers[i], "sqeuclidean") / 0.01
        back.append(u.argmin(0))
        d = np.where(allowed[i], u.min(0) + cost[i], np.inf)
    path = [d.argmin()]
    for b in back[::-1]:
        path.append(b[path[-1]])
    return d.min(), np.array(path[::-1])


def force(layers, scores, j, tol=1e-10):
    best = np.inf
    for i, s in enumerate(scores[j]):
        mask = [x <= s + tol for x in scores]
        mask[j] = np.arange(len(scores[j])) == i
        best = min(best, shortest(layers, allowed=mask)[0])
    return best


def segments(ok):
    return np.where(np.diff(np.r_[False, ok, False]))[0].reshape(-1, 2)
