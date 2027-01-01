"""Optional discovery script. One cube with no symmetry. Try an l1-efficient flow."""

import numpy as np
from scipy.optimize import linprog
from scipy import sparse
import windows


def literal_label(end, phase):
    return phase


def literal_pair(end, p, q, a, b, X, Y):
    return (p, q, X, Y)


def test(end):
    blocks, ob = windows.columns(end, windows.boxes(end))
    c, A, b, bounds = windows.matrix(end, blocks, ob)
    eq = np.array([v[0] is None for v in bounds])
    M = A[:, eq].T
    B = c[eq]
    L = A[:, ~eq].T
    res = linprog(-b, A_ub=L, b_ub=c[~eq], A_eq=M, b_eq=B, bounds=(None, None))
    print("first bound", windows.height_base(end, end) - res.fun / 2)
    trial = sparse.vstack([M, b])
    w = np.ones(len(b))
    for _ in range(3):
        sol = linprog(
            np.r_[w, w],
            A_ub=sparse.hstack([L, -L]),
            b_ub=c[~eq],
            A_eq=sparse.hstack([trial, -trial]),
            b_eq=np.r_[B, -res.fun],
            bounds=(0, None),
        )
        assert sol.success
        u, v = np.split(sol.x, 2)
        w = (u + v == 0) * 10.0 + 1.0
    k = 0
    for a, b, t, K, R, E in blocks:
        rows = [(-1, 0, 0)] + K
        vals = (u - v)[k : k + len(rows)]
        k += len(rows)
        print("phase", t)
        for coef, (_, delta, m) in zip(vals, rows):
            if abs(coef) > 1.0e-6:
                print(round(float(coef), 6), *[i for i in range(16) if m >> i & 1])


if __name__ == "__main__":
    windows.label = literal_label
    windows.pair = literal_pair
    for end in (3, 1):
        test(end)
