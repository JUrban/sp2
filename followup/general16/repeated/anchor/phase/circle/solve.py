"""Find upper bounds for short E8 shifts. Separate integer verifier follows.

Index interval endpoints are integers in thousandths. Costs are normalized
relative to 1/16. Coordinate order for the weights is A,B,C,D,F,J.
"""

from math import comb
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from itertools import product


def bern(x, y, d, p):
    return np.stack(
        [
            sum(
                comb(p, l) * comb(d - p, k - l) * x ** (p - l) * y**l
                for l in range(max(0, k - d + p), min(p, k) + 1)
            )
            / comb(d, k)
            for k in range(d + 1)
        ],
        axis=-1,
    )


def lines(n, top, r=1):
    """Between consecutive breaks in t, u is checked on these lines."""
    f = 2 * n * r
    T = np.arange(int(np.ceil(top * f))) / f
    X = []
    for i in range(-n, 2 * n + 1):
        for d in (-1, 0, 1):
            t = np.c_[T, np.minimum(T + 1 / f, top)]
            u = i / n + d * t
            mask = (np.min(u, axis=1) > -1e-10) & (np.max(u, axis=1) < 0.5 + 1e-10)
            if np.any(mask):
                X.append(np.c_[t[mask], u[mask]])
    x = np.concatenate(X)
    return x[:, :2], x[:, 2:]


def interp(y, n, odd=False):
    s = (y - 0.5) % 2
    z = np.minimum(s, 2 - s) * n
    v = np.maximum(0, 1 - abs(z[..., None] - np.arange(n + 1)))
    if odd:
        v *= np.sign(1 - s)[..., None]
    return v


def support(a, b, n=12, r=1, bb=4):
    # upper radius b/1000
    top = min(1.0, (1415 * b // 1000 + 1) / 1000)
    t, u = lines(n, top, r)
    ratio = a**2 / b**2
    w = 1000 * t / b
    W = [bern(w[:, 0], w[:, 1], 6, j) for j in (0, 2, 4, 6)]
    p = len(t)
    m = n // 2 + 1
    d = 6 * (n + 1)
    N = d + 11 * m
    # linear operators
    C = np.eye(d).reshape(6, n + 1, d)
    A, B, J, D, F, H = C
    cost = np.zeros(N)
    weight = A + F + 120 / 256 * D
    cost[:d] = (weight.sum(0) - (weight[0] + weight[-1]) / 2) / n
    constraints = []
    rhs = []

    def add(M, c=0):
        k = csr_matrix(M.reshape(-1, M.shape[-1]))
        if k.shape[1] < N:
            k.resize(k.shape[0], N)
        constraints.append(k)
        rhs.append(np.broadcast_to(c, (k.shape[0],)))

    for s, k in product([1.0, -1.0], repeat=2):
        add(A + s * B + k * J)
    add(F + H)
    add(F - H)
    add(D)
    # information for all root sums, y^2, y^4 and y^6
    v = u * n
    X = np.maximum(0, 1 - abs(v[:, :, None] - np.arange(m)))

    def poly(a, w):
        k = np.arange(8) / 7
        return (
            np.pad(a[:, 0, None, :] * w[:, :, None], ((0, 0), (0, 1), (0, 0))) * (1 - k[:, None])
            + np.pad(a[:, 1, None, :] * w[:, :, None], ((0, 0), (1, 0), (0, 0))) * k[:, None]
        )

    R = [poly(X, Z) for Z in W]
    for q in (0, 1):
        s = u + q
        edge = interp(s + t, n) + interp(s - t, n)
        bias = interp(s + t, n, True) - interp(s - t, n, True)
        x = poly(edge, W[0])
        y = poly(bias, W[0])
        j = 4 * poly(edge, W[1])
        h = 4 * poly(bias, W[1])
        for o in range(q + 1):
            # blocks by column
            from scipy.sparse import hstack

            def sparse(m):
                return csr_matrix(m.reshape(8 * p, -1))

            empty = lambda k: csr_matrix((8 * p, k * m))
            extra = [empty(4)] if q else []
            extra.extend([-sparse(z) for z in R])
            if q and o:
                extra.extend([-sparse(z) for z in R[:3]])
            else:
                extra.append(empty(3 if q else 7))
            M = hstack(
                [
                    sparse(x),
                    sparse(y),
                    sparse(((-1) ** q / 3) * y),
                    sparse(2 * o * x),
                    sparse(j),
                    sparse(h),
                    *extra,
                ],
                format="csr",
            )
            constraints.append(M)
            rhs.append(np.zeros(len(M.indptr) - 1))
    # For q=1 the odd moment contribution uses x=(v.h)^2/a
    cm = [bern(ratio, 1.0, 3, j) for j in range(4)]
    for q in (0, 1):
        self0 = interp(np.arange(m) / n + q, n) @ (A + q * D)
        self1 = interp(np.arange(m) / n + q, n) @ F
        for i in range(4):
            mat = np.zeros((m, N))
            mat[:, :d] = 16 * (self0 + cm[1][i] * self1)
            M = [120.0, 30.0, 18.0, 15.0]
            for k in range(4):
                j = d + 4 * m * q + k * m
                mat[:, j : j + m] = np.eye(m) * M[k] * cm[k][i]
            if q:
                for a0 in range(bb):
                    tt = (2 * a0 / bb, 2 * (a0 + 1) / bb)
                    for e in range(3):
                        h1 = bern(*tt, 2, 1)[e]
                        h2 = bern(*tt, 2, 2)[e]
                        Z = [56.0, 12 + 8 * h1, 6 + 12 * h1 - 4 * h2]
                        row = mat.copy()
                        for k in range(3):
                            j = d + (8 + k) * m
                            row[:, j : j + m] = np.eye(m) * Z[k] * cm[k][i]
                        add(row, 256)
            else:
                add(mat, 256)
    from scipy.sparse import vstack

    LP = vstack(constraints, format="csr")
    LP.data[np.abs(LP.data) < 1e-12] = 0
    LP.eliminate_zeros()
    fix = np.r_[[j * (n + 1) + v for j in [1, 2, 5] for v in [0, n]]]
    return cost, LP, np.concatenate(rhs), fix


def solve(a, b, n=12, r=1, bb=4, verbose=False):
    c, L, y, fix = support(a, b, n, r, bb)
    bounds = np.tile([-np.inf, np.inf], (len(c), 1))
    bounds[fix] = 0
    res = linprog(
        c, -L, -y, bounds=bounds, method="highs-ipm", options=dict(ipm_optimality_tolerance=1e-9)
    )
    if verbose:
        print(a, b, n, r, L.shape, L.nnz, res.fun, res.message, flush=True)
    if not res.success:
        raise RuntimeError(res.message)
    return res.x, res.fun


if __name__ == "__main__":
    solve(*map(int, sys.argv[1:]), verbose=True)
