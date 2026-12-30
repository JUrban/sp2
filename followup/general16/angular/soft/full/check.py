"""Rational check of the weighted annulus count. Use python-flint and NumPy."""

from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat
from math import comb, lcm
from pathlib import Path
import numpy as np
from itertools import combinations_with_replacement

ctx = fmpq_mpoly_ctx.get(("x", "y", "u"))
x, y, u = ctx.gens()
one = 1 + 0 * x
b = [
    Q(1, 4320),
    Q(17, 5940),
    Q(17, 1056),
    Q(151, 2376),
    Q(17, 108),
    Q(5287, 17160),
    Q(323, 990),
    Q(323, 2574),
]


def read(file):
    rows = file.read_text().splitlines()
    den = int(rows[0])
    assert len(rows) == 9
    blocks = []
    for k, line in enumerate(rows[1:]):
        t = list(map(int, line.split()))
        assert len(t) == 10 and t[0] == den
        M = [[0] * 4 for _ in range(4)]
        for w, (i, j) in zip(t, combinations_with_replacement(range(4), 2)):
            M[i][j] = M[j][i] = b[k] * Q(w, den)
        assert all(fmpq_mat([a[:n] for a in M[:n]]).det() > 0 for n in range(1, 5))
        blocks.append(M)
    return blocks


def v(a):
    return [comb(4, i) * a**i * (1 - a) ** (3 - i) for i in range(4)]


def g(a):
    return (1 + a / 2) ** 4


def price(d):
    t = 4 - d / 2
    return (t + 4) ** 2 * t * (t * t - 1) * (t * t - 4) / 46080


def F(A, X, Y, d):
    a = 1 + (X + Y) / 4 - d / 8
    q = (1 + X / 2) * (1 + Y / 2)
    T = [one, a]
    for k in range(1, 7):
        T.append(((14 + 2 * k) * a * T[-1] - k * q * T[-2]) / (14 + k))
    V, W = v(X), v(Y)
    return sum(
        t * sum(p * M[i][j] * r for i, p in enumerate(V) for j, r in enumerate(W))
        for t, M in zip(T, A)
    )


def integral(A):
    d = lcm(*(int(y.denominator) for y in A.flat))
    return np.array(
        [int(y.numerator) * (d // int(y.denominator)) for y in A.flat], dtype=object
    ).reshape(A.shape)


def matrix(n, a, b):
    # monomials at a+(b-a)*t in the normalized Bernstein basis
    Z = np.zeros((n + 1, n + 1), dtype=object)
    for k in range(n + 1):
        for i in range(n + 1):
            Z[i, k] = sum(
                Q(comb(k, j) * comb(i, j), comb(n, j)) * a ** (k - j) * (b - a) ** j
                for j in range(min(i, k) + 1)
            )
    return integral(Z)


def apply(A, M, i):
    B = np.moveaxis(A, i, 0)
    return np.moveaxis((M @ B.reshape(len(B), -1)).reshape(B.shape), 0, i)


def controls(f, box):
    A = np.zeros(tuple(int(i) + 1 for i in f.degrees()), dtype=object)
    for ix, c in f.to_dict().items():
        A[ix] = c
    A = integral(A)
    for i, (l, h) in enumerate(box):
        A = apply(A, matrix(A.shape[i] - 1, Q(l), Q(h)), i)
    return A


def cover(A, depth=0):
    if (A >= 0).all():
        return 1
    assert (
        depth < 58 and (A[tuple(slice(None, None, max(1, n - 1)) for n in A.shape)] >= 0).all()
    ), depth
    # Prefer the direction with the largest variation among low rows.
    mask = A < 0
    var = []
    for i, n in enumerate(A.shape):
        if n == 1:
            var.append(-1)
            continue
        L = np.moveaxis(A, i, 0)
        K = np.moveaxis(mask, i, 0)
        var.append(n * max(abs((L[1:] - L[:-1])[K[1:] | K[:-1]])))
    i = var.index(max(var))
    n = A.shape[i] - 1
    M = np.array(
        [[comb(k, j) << (n - k) for j in range(n + 1)] for k in range(n + 1)], dtype=object
    )
    return cover(apply(A, M, i), depth + 1) + cover(apply(A, M[::-1, ::-1], i), depth + 1)


def show(f, name):
    assert f
    box = [(0, 1)] * 3
    print(name, f.degrees(), cover(controls(f, box)), flush=True)


if __name__ == "__main__":
    assert __debug__
    A = read(Path(__file__).with_name("table.txt"))
    zero = 0 * x
    assert F(A, zero, zero, u) == price(u)
    print("Eight positive matrices. Contact identity.")
    c = sum(a * q for a, q in zip(v(x), A[0][0])) / b[0]
    D = 2 * g(x) * c - (1 - x) * F(A, x, x, zero) - (1 - x / 2) * (1 + x / 2) ** 3
    show(D - Q(1, 80) * x * g(x) ** 2, "diagonal with bonus")

    def cy(i, j, k):
        return (
            (1 - i)
            * (1 - j)
            * g(k)
            * (F(A, i, j, 4 + 2 * k) + Q(1, 2000000) * (i + j + k * (1 - k)))
        )

    show(-cy(x, y, u) - cy(y, u, x) - cy(u, x, y), "triangle")
    for low, high in [(6, 8), (8, 10), (10, 12), (12, 16 + 4 * x + 4 * y)]:
        d = low + (high - low) * u
        target = g(x) * g(y) * price(d) if low in [6, 10] else zero
        show(
            target - F(A, x, y, d) - Q(1, 2000000) * (x + y) * g(x) * g(y),
            f"opposite chord from {low}",
        )
