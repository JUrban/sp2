"""Sampled contact-edge moment test, using both incident neighborhoods."""

from itertools import combinations_with_replacement, permutations
import numpy as np
from scipy import sparse
import cvxpy as cp
import time


def zonal(x, l, n=15):
    z = [np.ones_like(x), x]
    for j in range(1, l):
        z.append(((2 * j + n - 2) * x * z[-1] - j * z[-2]) / (j + n - 2))
    return np.stack(z[: l + 1])


def cases(j):
    u = np.array(
        [-0.928, -0.722, -0.625, -0.41, -0.375, -0.25, -0.203125, -0.0625, 0.11, 0.197, 0.25, 0.5]
    )
    if j == 0:
        return u
    if j == 1:
        return np.array([-0.963, -0.625, -0.4, -0.203, -0.0625, 0.125, 0.203125, 0.5])
    if j == 2:
        return np.array(
            [
                -0.97,
                -0.72,
                -0.625,
                -0.42,
                -0.33,
                -0.25,
                -0.203125,
                -0.0625,
                0.11,
                0.20,
                0.27,
                0.39,
                0.5,
            ]
        )
    if j == 3:
        return np.array(
            [
                -0.99,
                -0.92,
                -0.72,
                -0.625,
                -0.5,
                -0.4,
                -0.375,
                -0.25,
                -0.203,
                -0.125,
                -0.0625,
                0.0,
                0.10,
                0.197,
                0.22,
                0.33,
                0.5,
            ]
        )
    return np.linspace(-1, 0.5, j + 1)[1:]


def triples(t):
    x = np.array(list(combinations_with_replacement(range(len(t)), 3)))
    u, v, w = t[x.T]
    ok = 1 - u * u - v * v - w * w + 2 * u * v * w >= -1.0e-10
    R = []
    for a, h in enumerate(x[ok]):
        for i, j, k in set(permutations(h)):
            R.append((a, i, j, k))
    return np.asarray(R, dtype=int).T


def assemble(t, l, joint=1, depth=12):
    start = time.time()
    n = len(t)
    a, i, j, k = triples(t)
    u, v, w = t[i], t[j], t[k]
    z = (w - u * v) / np.sqrt((1 - u * u) * (1 - v * v))
    Z = zonal(z, l)
    # per edge exclusive left or common x 7000
    S = 7000.0
    R = cp.Variable(a.max() + 1, nonneg=True)
    p = cp.Variable(n, nonneg=True)

    def H(q):
        mat = sparse.csr_matrix((Z[q], (i * n + j, a)), shape=(n * n, R.shape[0]))
        return cp.reshape(mat @ R, (n, n), order="C") + cp.diag(p) / S

    c = [zonal(t, 25, 16)[1:] @ p >= -1 / S]
    c += [p[-1] <= 576 / S]
    if joint:
        # Cross angle cutoff is active for t+u positive.
        r = n - 1
        e = np.arange(depth + 1)
        ix, jx = np.triu_indices(r)
        u, v = t[ix], t[jx]
        top = np.minimum(1, np.sqrt((1 - u) * (1 - v) / ((1 + u) * (1 + v))))
        grid = -1 + 0.5 * (top[:, None] + 1) * (1 + np.cos(np.pi * e[None, :] / depth))
        A = zonal(grid, l)
        R2 = cp.Variable(grid.size, nonneg=True)
        vv = np.arange(grid.size)
        rr = np.repeat(ix, len(e))
        cc = np.repeat(jx, len(e))

        def X(q):
            ix = np.r_[rr * r + cc, (cc * r + rr)[rr != cc]]
            data = A[q].reshape(-1)
            mat = sparse.csr_matrix(
                (np.r_[data, data[rr != cc]], (ix, np.r_[vv, vv[rr != cc]])),
                shape=(r * r, grid.size),
            )
            return cp.reshape(mat @ R2, (r, r), order="C")

    for q in range(l + 1):
        h = H(q)
        if joint:
            g = X(q)
            c.append(5000 * (h[:-1, :-1] - g) >> 0)
            h = cp.bmat([[0.5 * (h[:-1, :-1] + g), h[:-1, -1:]], [h[-1:, :-1], h[-1:, -1:]]])
        if q == 0:
            b = cp.reshape(p, (n, 1), order="C")
            c.append(300 * cp.bmat([[h, b], [b.T, np.ones((1, 1))]]) >> 0)
        else:
            c.append(5000 * h >> 0)
    print("assembled", joint, len(t), l, len(a), time.time() - start, flush=True)
    return c, p, R


def run(j, l, joint, depth=12):
    t = cases(j)
    c, p, R = assemble(t, l, joint, depth)
    start = time.time()
    prob = cp.Problem(cp.Maximize(cp.sum(p)), c)
    try:
        prob.solve(
            solver="CLARABEL",
            max_iter=120,
            tol_gap_abs=1.0e-8,
            tol_gap_rel=1.0e-8,
            tol_feas=1.0e-8,
            max_threads=1,
        )
    except Exception as e:
        print(e)
        return
    print("fit", j, l, joint, depth, prob.status, time.time() - start, flush=True)
    if p.value is not None:
        print(
            "score",
            1 + prob.value * 7000,
            "p",
            np.round(p.value * 7000, 2),
            "resid",
            max(float(np.max(k.violation())) for k in c),
            flush=True,
        )


if __name__ == "__main__":
    for j in [1, 0, 2, 3]:
        for side in [0, 1]:
            run(j, 11, side, 28)
