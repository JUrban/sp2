"""Independent check for the shared-neighbor inequalities, using integer interpolation."""

from math import comb, lcm, prod, factorial
from fractions import Fraction as Q
from pathlib import Path
from itertools import permutations
import numpy as np
from functools import lru_cache
import runpy

transform = runpy.run_path(str(Path(__file__).resolve().parents[1] / "whole/other.py"))["transform"]
den = 76 * 10**8


def blocks(path, r, m):
    rows = Path(path + ".txt").read_text().splitlines()
    assert len(rows) == m + 1 and int(rows[0]) == den
    A = []
    for j, line in enumerate(rows[1:]):
        row = list(map(int, line.split()))
        assert len(row) == comb(r + 2, 2)

        def e(i, j):
            a, b = min(i, j), max(i, j)
            return row[comb(r + 2, 2) - comb(r + 2 - a, 2) + b - a]

        h = int(j >= 5)
        if h:
            assert not any(row[: r + 1])
        for k in range(h, r + 1):
            ix = range(h, k + 1)
            assert (
                sum(
                    prod(e(i, p[i - h]) for i in ix)
                    * (-1) ** sum(v > x for u, v in enumerate(p) for x in p[u + 1 :])
                    for p in permutations(ix)
                )
                > 0
            )
        A.append([[e(i, j) for i in range(r + 1)] for j in range(r + 1)])
    assert [Q(M[0][0], den) for M in A[:5]] == [
        Q(236, 19),
        Q(3927, 76),
        Q(553, 4),
        Q(14161, 76),
        Q(14161, 76),
    ]
    return A


def bilinear(A, i, j, n):
    r = len(A[0]) - 1

    def V(i):
        return [comb(r, k) * i**k * (n - i) ** (r - k) for k in range(r + 1)]

    a, b = V(i), V(j)
    return [sum(c * v * z for row, v in zip(M, a) for c, z in zip(row, b)) for M in A]


def interpolate(values, d):
    for _ in values.shape:
        M, h = transform(len(values) - 1)
        values = np.tensordot(values, M, axes=([0], [1]))
        d *= h
    scale = 1 << 34
    out = [-((-s * scale) // d) for s in values.flat]
    assert max(map(abs, out)) < 1 << 59
    return np.array(out, dtype=np.int64).reshape(values.shape)


def angular(k, r):
    return Q(
        (-1) ** r * prod(13 + 2 * i for i in range(k - r)),
        2**r * comb(k + 12, k) * factorial(r) * factorial(k - 2 * r),
    )


def pairs(A, a, b, p):
    m = len(A)
    r = len(A[0]) - 1
    n = r + 2 * m
    E = n * b
    Z = 24 * m * E**2
    P = np.empty((n + 1, n + 1, m + 1), dtype=object)
    B = [[angular(k, s) for s in range(k // 2 + 1)] for k in range(1, m + 1)]
    h = lcm(*(v.denominator for T in B for v in T))
    d = Z**m * h * n ** (2 * r) * den
    for i in range(n + 1):
        for j in range(n + 1):
            q = (3 * E + a * i) * (3 * E + a * j) * (Z // (3 * E)) ** 2
            t = [0] * (m + 1)
            for k, v in enumerate(bilinear(A, i, j, n), 1):
                for L, c in enumerate(B[k - 1]):
                    t[k - 2 * L] += v * Z ** (m - k) * q**L * int(c * h)
            s = a * (i + j)
            for u in range(m + 1):
                z = (m - u) * (8 * E * E + 4 * E * s + s * s) - u * (24 * E * E + 4 * E * s)
                P[i, j, u] = d + sum(v * z**k for k, v in enumerate(t))
    return interpolate(P, d)


def diag(A, a, b, p):
    m = len(A)
    r = len(A[0]) - 1
    n = 2 * r + m + p
    M = 3 * n * b
    d = n ** (2 * r) * den * M**m
    out = []
    for i in range(n + 1):
        F = d + sum(
            c * (M + a * i) ** k * M ** (m - k) for k, c in enumerate(bilinear(A, i, i, n), 1)
        )
        out.append((n - i) ** p * F - 576 * d * n**p)
    assert out[0] == 0
    return interpolate(np.array(out, dtype=object), d * n**p)


@lru_cache(None)
def move(d):
    return np.array(
        [[comb(i, j) << (d - i) for j in range(d + 1)] for i in range(d + 1)], dtype=np.int64
    )


def visit(A, face=True, h=0):
    if A.max() < 0:
        return 1, h
    B = A >= 0
    if face:
        if B.ndim == 1:
            B[0] = False
        else:
            B[0, 0, :] = False
    if not B.any():
        return 1, h
    assert h < 80
    scores = []
    for i, d in enumerate(A.shape):
        M = np.moveaxis(A, i, 0)
        K = np.moveaxis(B, i, 0)
        W = K[2:] | K[1:-1] | K[:-2]
        scores.append(d * d * int(abs(np.diff(M, n=2, axis=0)[W]).max()))
    i = int(np.argmax(scores)) if max(scores) else h % A.ndim
    d = A.shape[i] - 1
    M = move(d)
    R = []
    for K, side in [(M, face), (M[::-1, ::-1], face and i == 2)]:
        large = int(np.abs(A).max()) * 2**d >= 1 << 62
        T = np.tensordot(K, A.astype(object) if large else A, axes=([1], [i]))
        H = -((-T) >> d)
        R.append(visit(np.moveaxis(H.astype(np.int64), 0, i), side, h + 1))
    return sum(k for k, r in R), max(r for k, r in R)


if __name__ == "__main__":
    assert __debug__
    for f, r, m, a, b, p in [("linear", 2, 7, 7, 20, 1), ("square", 4, 9, 3, 5, 2)]:
        A = blocks(f, r, m)
        for t in (diag, pairs):
            W = t(A, a, b, p)
            print(f, t.__name__, W.shape, visit(W), flush=True)
