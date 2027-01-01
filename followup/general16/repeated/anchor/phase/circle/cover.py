"""Explore pairing the smallest root distances to integers with the largest."""

import numpy as np
from colors import R, P, mark
from search8 import idx, dual


def cover(s):
    if minpair(s, 81) >= 0:
        return True
    D = np.where(P, s, -1)
    best = np.partition(D, 66, axis=1)[:, 66:]
    best.sort(axis=1)
    return np.max(np.min(best[:, :27] + best[:, :26:-1], axis=1)) >= 0.499999999


def minpair(s, k):
    b = np.sort(s)[-k:]
    return np.min(b + b[::-1]) - 0.499999999


if __name__ == "__main__":
    rng = np.random.default_rng(16)
    for K in [1, 0.3, 0.05]:
        H = rng.dirichlet(np.ones(9) * K, size=500)[:, 1:] @ mark
        S = H @ R.T / 2
        S = np.minimum(S % 1, 1 - S % 1)
        for e in [0, 0.02, 0.05]:
            Y = np.array([cover(np.maximum(0, s - e)) for s in S])
            n = np.linalg.norm(H[~Y], axis=1)
            print(K, e, Y.mean(), len(n), n.max() if len(n) else None)
            if e == 0 and len(n):
                print(H[~Y][n.argmax()])
    W = idx(dual)
    print(W)
    print(P[W].sum(axis=1))


def chamber_inputs():
    """Input for exploratory C++ tester."""
    for r in R:
        print(*r)
    for v in np.r_[np.zeros((1, 8)), mark]:
        print(*v)
    W = [int(y) for y in idx(dual)[[0, -1, -2, 1, -3, 2, 3, 4]]]
    W.extend(i for i in range(1, 256) if i not in W)
    print(256)
    print(120, *range(120))
    for w in W:
        print(P[w].sum(), *np.flatnonzero(P[w]))
