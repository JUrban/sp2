"""Independent integer interpolation and subdivision, with NumPy for arrays."""

from math import comb, lcm, prod, factorial
from itertools import permutations
from pathlib import Path
from functools import lru_cache
import numpy as np


def load():
    text = Path("blocks.txt").read_text().splitlines()
    assert len(text) == 14 and int(text[0]) == 10**9
    B = []
    for row in text[1:]:
        a, b, c, d, e, f, g, h, i, j = map(int, row.split())
        M = [[a, b, c, d], [b, e, f, g], [c, f, h, i], [d, g, i, j]]
        for k in range(1, 5):
            assert (
                sum(
                    prod(M[i][p[i]] for i in range(k))
                    * (-1) ** sum(p[j] < p[i] for j in range(k) for i in range(j))
                    for p in permutations(range(k))
                )
                > 0
            )
        B.append(M)
    return B


@lru_cache(None)
def transform(n):
    rows = [[0] * (n + 1) for i in range(n + 1)]
    unit = lcm(*(comb(n, j) for j in range(n + 1)))
    for k in range(n + 1):
        # elementary interpolation after t=s/(1+s)
        p = [(-1) ** (n - k) * comb(n, k)]
        for j in range(n + 1):
            if k != j:
                p = [(n - j) * x - j * y for x, y in zip([0] + p, p + [0])]
        for j, v in enumerate(p):
            rows[j][k] = v * (unit // comb(n, j))
    return np.array(rows, dtype=object), unit * factorial(n)


def controls(A, D):
    for _ in range(A.ndim):
        M, d = transform(A.shape[0] - 1)
        D *= d
        A = np.tensordot(A, M, axes=([0], [1]))
    degree = max(A.shape) - 1
    scale = 1 << (24 if A.ndim > 1 else 18)
    B = [-((-v * scale) // D) for v in A.flat]
    assert max(map(abs, B)) * (1 << degree) < (1 << 62)
    return np.array(B, dtype=np.int64).reshape(A.shape)


def rows(x, n):
    t = n - x
    return [t * t * t, 3 * x * t * t, 3 * t * x * x, x * x * x]


def row(A, x, y, n):
    a = rows(x, n)
    b = rows(y, n)
    return [sum(ai * bj * M[i][j] for i, ai in enumerate(a) for j, bj in enumerate(b)) for M in A]


def diagonal(A):
    n = 23
    data = []
    for i in range(n + 1):
        Q = 2 * n + i
        D = n**6 * 10**9 * (2 * n) ** 13
        F = D + sum(v * Q**k * (2 * n) ** (13 - k) for k, v in enumerate(row(A, i, i, n), 1))
        # H=(n-i)(2n-i)(3n^2-i^2)/(6 n^4), J=Q^5(100n^2+5in+34i^2)/(3200 n^7)
        H = (n - i) * (2 * n - i) * (3 * n**2 - i**2)
        J = Q**5 * (100 * n * n + 5 * i * n + 34 * i * i)
        data.append(H * F * 3200 * n**4 - (8319 * n - 150 * i) * J * 6 * D)
    return controls(np.array(data, dtype=object), D * 6 * 3200 * n**8)


def pairs(A):
    n, m = 16, 13
    Z = 4 * n * m
    B = np.empty((n + 1, n + 1, m + 1), dtype=object)
    h = lcm(*(comb(k + 13, k) for k in range(1, 14)))
    d = Z**13 * h * n**6 * 10**9
    for i in range(n + 1):
        for j in range(n + 1):
            V = (2 * n + i) * (2 * n + j) * 4 * m * m
            t = [0] * 14
            for k, v in enumerate(row(A, i, j, n), 1):
                scale = Z ** (13 - k) * (h // comb(k + 13, k))
                for r in range(k // 2 + 1):
                    t[k - 2 * r] += v * scale * (-V) ** r * comb(k + 6 - r, 6) * comb(k - r, r)
            for s in range(m + 1):
                z = (m - s) * (2 * n + i + j) - s * (4 * n + i + j)
                B[i, j, s] = d + sum(v * (2 * z) ** k for k, v in enumerate(t))
    return controls(B, d)


@lru_cache(None)
def half(d):
    return np.array(
        [[comb(i, j) << (d - i) for j in range(d + 1)] for i in range(d + 1)], dtype=np.int64
    )


def cover(A, h=0):
    if A.max() < 0:
        return 1, h
    assert h < 85
    # Prioritize the second differences near upper ordinates.
    ranks = []
    for i in range(A.ndim):
        W = np.moveaxis(A, i, 0)
        use = (W[:-2] >= 0) | (W[1:-1] >= 0) | (W[2:] >= 0)
        ranks.append(len(W) ** 2 * int(np.max(np.abs(np.diff(W, n=2, axis=0)[use]))))
    if not max(ranks):
        i = h % A.ndim
    else:
        i = ranks.index(max(ranks))
    d = A.shape[i] - 1
    M = half(d)
    p = []
    for b in (M, M[::-1, ::-1]):
        C = np.tensordot(b, A, axes=([1], [i]))
        p.append(cover(-((-C) >> d), h + 1))
    return sum(k for k, r in p), max(r for k, r in p)


if __name__ == "__main__":
    assert __debug__
    A = load()
    for f in [diagonal, pairs]:
        C = f(A)
        print(f.__name__, C.shape, "maximum upper ordinate", C.max(), flush=True)
        print("leaves and depth", cover(C), flush=True)
