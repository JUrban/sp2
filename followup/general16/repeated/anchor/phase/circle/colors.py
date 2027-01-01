"""Basic odd-direction run tests."""

from frames import axes, B, co, dual
import numpy as np
from density import test
from scipy.optimize import linprog

R = axes()
P = B @ R.T // 4 % 2
mark = dual / (2 * co[:, None])


def evalval(h, debug=False):
    t = np.abs(h @ R.T / 2)
    s = np.minimum(t, 1 - t)
    with np.errstate(divide="ignore"):
        d = 1 / (1 + np.floor(1 / (2 * s) + 1e-8))
    # assume s=.5 exactly gives cost 1 away from endpoints
    d[s > 0.5 - 1e-12] = 1
    deg = 2 / 3 * np.sum(d)
    m = np.linspace(0.00001, 0.5, 301)
    force = 1.0 * (s[:, None] > m / 2) + (s[:, None] > (1 - m) / 2)
    pt = force.sum(axis=0) / 3
    oc = P @ d
    mat = P @ force / 2
    z = np.argmax(oc)
    n = 2 * (oc[z])
    if debug:
        print(
            "color",
            z,
            "bad",
            np.sum(P[z] * (s <= 0.25 + 1e-8)),
            "good",
            np.sum(P[z] * (s > 0.25 + 1e-8)),
            "worst",
            np.min(mat[z]),
        )
    return [
        np.linalg.norm(h),
        deg,
        np.max(oc),
        np.min(pt),
        np.max(np.min(mat, axis=1)),
        np.min(np.max(mat, axis=0)),
    ]


if __name__ == "__main__":
    for h in test():
        print(*(round(z, 3) for z in evalval(h)))
    rng = np.random.default_rng(16)
    H = rng.dirichlet(np.ones(9), size=2000)[:, 1:] @ mark
    X = np.array([evalval(h) for h in H])
    for n in range(4, 10):
        Y = X[(X[:, 0] >= n / 10) & (X[:, 0] < n / 10 + 0.1)]
        if len(Y):
            print(n, len(Y), np.round(Y.min(axis=0), 2), np.round(Y.mean(axis=0), 2))
