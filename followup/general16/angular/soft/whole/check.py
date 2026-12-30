"""Sign proof of the annular matrix bound with integer rounding."""

import numpy as np
from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat
from math import comb
from pathlib import Path
from itertools import combinations_with_replacement


def read(where="blocks.txt"):
    rows = Path(where).read_text().splitlines()
    assert len(rows) == 14 and int(rows[0]) == 10**9
    A = []
    for row in rows[1:]:
        data = list(map(int, row.split()))
        assert len(data) == 10
        M = [[0] * 4 for _ in range(4)]
        for (i, j), a in zip(combinations_with_replacement(range(4), 2), data):
            M[i][j] = M[j][i] = Q(a, 10**9)
        for k in range(1, 5):
            assert fmpq_mat([r[:k] for r in M[:k]]).det() > 0
        A.append(M)
    return A


ctx = fmpq_mpoly_ctx.get(("x", "y", "u"))
x, y, u = ctx.gens()
one = 1 + 0 * x


def v(t):
    return [comb(3, j) * t**j * (1 - t) ** (3 - j) for j in range(4)]


def kernel(A, a, b, z):
    V, W = v(a), v(b)
    Q0 = (1 + a / 2) * (1 + b / 2)
    T = [one, z]
    for k in range(1, 13):
        T.append(((14 + 2 * k) * z * T[-1] - k * Q0 * T[-2]) / (14 + k))
    return one + sum(
        t * sum(M[i][j] * p * q for i, p in enumerate(V) for j, q in enumerate(W))
        for t, M in zip(T[1:], A)
    )


def data(A):
    z = (1 - u) * (2 + x + y) / 4 - u * (4 + x + y) / 4
    D = kernel(A, x, x, 1 + x / 2)
    H = (1 - x) * (1 - x / 2) * (1 - x * x / 3)
    J = (1 + x / 2) ** 5 * (1 + x / 20 + 17 * x * x / 50)
    return H * D - (8319 - 150 * x) * J, kernel(A, x, y, z)


def control(P, scale=26):
    A = np.zeros(tuple(int(i) + 1 for i in P.degrees()), dtype=object)
    for k, v in P.to_dict().items():
        A[k] = v
    for i, nn in enumerate(A.shape):
        n = nn - 1
        M = np.array(
            [[Q(comb(k, j), comb(n, j)) for j in range(nn)] for k in range(nn)], dtype=object
        )
        B = np.moveaxis(A, i, 0)
        A = np.moveaxis((M @ B.reshape(nn, -1)).reshape(B.shape), 0, i)
    A = [int((z * (1 << scale)).ceil()) for z in A.flat]
    assert max(map(abs, A)) < 1 << 60
    return np.array(A, dtype=np.int64).reshape(tuple(int(i) + 1 for i in P.degrees())).squeeze()


def split(A, i):
    b = np.moveaxis(A, i, 0)
    n = len(b)
    L = np.empty_like(b)
    R = np.empty_like(b)
    for j in range(n):
        L[j] = b[0]
        R[n - 1 - j] = b[-1]
        if j + 1 < n:
            b = (b[1:] + b[:-1] + 1) >> 1
    return np.moveaxis(L, 0, i), np.moveaxis(R, 0, i)


def cover(A, box=None, h=0):
    if A.max() < 0:
        return 1, h
    if box is None:
        box = [(0.0, 1.0)] * A.ndim
    corners = A[tuple(slice(None, None, n - 1) for n in A.shape)]
    assert h < 80 and corners.max() < 0, (h, corners.max(), box)
    scores = []
    for k, n in enumerate(A.shape):
        m = np.moveaxis(A, k, 0)
        r = (m[1:] >= 0) | (m[:-1] >= 0)
        scores.append(n * int(abs((m[1:] - m[:-1])[r]).max()))
    k = scores.index(max(scores))
    a, b = box[k]
    L, R = split(A, k)
    p, q = cover(L, box[:k] + [(a, (a + b) / 2)] + box[k + 1 :], h + 1)
    r, s = cover(R, box[:k] + [((a + b) / 2, b)] + box[k + 1 :], h + 1)
    return p + r, max(q, s)


if __name__ == "__main__":
    assert __debug__
    for name, p in zip(["diagonal", "distinct"], data(read())):
        A = control(p)
        print(name, "dimensions", A.shape, "max", A.max(), "min", A.min(), flush=True)
        print("leaves, depth", cover(A), flush=True)
