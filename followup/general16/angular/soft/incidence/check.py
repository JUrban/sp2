"""An exact three-point identity on projective lines in dimension 16."""

from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path
import numpy as np
import sys
import json

assert __debug__
ctx = fmpq_mpoly_ctx.get(("r", "u", "v"))
r, u, v = ctx.gens()
one = r * 0 + 1
n = 2160
cost = Q(45, 100000)


def zonal(t, d, n, b=1):
    f = [t * 0 + 1, t]
    for k in range(1, d):
        f.append(((2 * k + n - 2) * t * f[-1] - k * b * f[-2]) / (k + n - 2))
    return f[: d + 1]


def col(k, w):
    x, C, H = w
    A = 1 - C
    if k == 0:
        return [C - Q(280, 2159), A * x * x - Q(1024, 2159), H * x * x]
    if k == 2:
        return [A, A * x * x, C, H * x * x]
    if k == 4:
        return [1, x * x / 4, H * x * x]
    if k == 1 or k == 3:
        return [A * x, C * x, H * x, H * x * (1 - 2 * x * x)]
    raise ValueError


sizes = [3, 4, 4, 4, 3]


def good(i):
    return i * one, int(abs(i) == 2), 0


def flag(x):
    return x, 0, 1


def vector(a, b, c):
    x, y, z = a[0], b[0], c[0]
    Y = zonal(x / 4, 6, 16)
    L = [p * (Y[k] + Q(1, 2159)) for k, p in [(2, 3), (4, 8), (6, 16)]]
    G = zonal((4 * x - y * z) / 16, 4, 15, (1 - y * y / 16) * (1 - z * z / 16))
    for k in range(5):
        e = col(k, b)
        f = col(k, c)
        W = [G[k] * b + Q(1, 2158) * (1 - y * y / 16) ** k * a for a, b in zip(e, f, strict=True)]
        for i, j in combinations_with_replacement(range(len(e)), 2):
            A = e[i] * W[j]
            if i != j:
                A += e[j] * W[i]
            L.append((1 + 3 * k * k) * A)
    return L


def cyclic(a, b, c):
    return [sum(t) / 3 for t in zip(vector(a, b, c), vector(b, c, a), vector(c, a, b), strict=True)]


def labels():
    for a, b, c in combinations_with_replacement([0, 1, 2], 3):
        for s in [-1, 1] if a else [1]:
            yield tuple(map(good, [s * a, b, c]))


def signcases():
    for digits in [(), (0,), (1,), (2,), (0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]:
        for s in [-1, 1] if 0 not in digits else [1]:
            j = 3 - len(digits)
            x = [r, r * u, r * v][:j]
            x[-1] *= s
            w = [*map(good, digits), *map(flag, x)]
            yield digits, s, w


def read(path):
    z = list(map(Q, json.loads(Path(path).read_text())))
    assert min(z[:3]) > 0
    j = 3
    for m in sizes:
        A = [[None] * m for _ in range(m)]
        for i, k in combinations_with_replacement(range(m), 2):
            A[i][k] = A[k][i] = z[j]
            j += 1
        for t in range(1, m + 1):
            assert fmpq_mat([row[:t] for row in A[:t]]).det() > 0
    assert j == len(z)
    return z


def evaluate(z, w):
    return sum(a * b for a, b in zip(z, cyclic(*w), strict=True)) + cost * sum(
        x**2 for x, _, H in w if H
    )


def control(P):
    deg = tuple(map(int, P.degrees()))
    A = np.zeros(tuple(m + 1 for m in deg), dtype=object)
    for k, val in P.to_dict().items():
        A[k] = val
    for i, m in enumerate(deg):
        C = np.array(
            [[Q(comb(k, j), comb(m, j)) for j in range(m + 1)] for k in range(m + 1)], dtype=object
        )
        A = np.moveaxis(np.tensordot(C, A, axes=([1], [i])), 0, i)
    return A


def cover(A, d=0):
    if max(A.flat) < 0:
        return (1, d)
    assert d < 48 and A[0, 0, 0] < 0, (max(A.flat), d, A[0, 0, 0])
    axis = d % sum(k > 1 for k in A.shape)
    B = np.moveaxis(A, axis, 0)
    L = []
    R = []
    while len(B):
        L.append(B[0])
        R.append(B[-1])
        B = (B[1:] + B[:-1]) * Q(1, 2)
    a, c = cover(np.moveaxis(np.array(L), 0, axis), d + 1)
    b, e = cover(np.moveaxis(np.array(R[::-1]), 0, axis), d + 1)
    return a + b, max(c, e)


def check(path):
    z = read(path)
    assert all(evaluate(z, w) == 0 for w in labels())
    print("PD, pair signs and all fourteen closed triples verified")
    for digits, s, w in signcases():
        P = evaluate(z, w)
        if digits == (2, 2):
            P -= cost * Q(2158, 4) * (1 if s == 1 else -Q(2, 5)) * r
            T = P / r
            assert T * r == P
        else:
            T = P / (r * r)
            assert T * r * r == P
        B = control(T)
        print(digits, s, B.shape, cover(B))


if __name__ == "__main__":
    check(sys.argv[1])
