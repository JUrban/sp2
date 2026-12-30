"""Rational check of the mixed cap bound. Use python-flint and NumPy."""

from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat
from math import comb, lcm
from pathlib import Path
import numpy as np
from itertools import combinations_with_replacement

ctx = fmpq_mpoly_ctx.get(("x", "y", "u"))
x, y, u = ctx.gens()
one = 1 + 0 * x
b = [
    z / 39168
    for z in (
        Q(136, 15),
        Q(272, 55),
        Q(6936, 11),
        Q(480, 11),
        Q(18496, 3),
        Q(52224, 715),
        Q(702848, 55),
        Q(826880, 143),
        Q(39168),
    )
]
gamma = Q(13680, 39168)


def read(file):
    rows = file.read_text().splitlines()
    den = int(rows[0])
    assert len(rows) == 10
    blocks = []
    for k, line in enumerate(rows[1:]):
        t = list(map(int, line.split()))
        assert len(t) == 15 and t[0] == (den if k < 8 else 0)
        M = [[0] * 5 for _ in range(5)]
        for w, (i, j) in zip(t, combinations_with_replacement(range(5), 2)):
            M[i][j] = M[j][i] = b[k] * Q(w, den)
        j = int(k == 8)
        if j:
            assert not any(M[0])
        assert all(fmpq_mat([a[j:n] for a in M[j:n]]).det() > 0 for n in range(j + 1, 6))
        blocks.append(M)
    return blocks


def v(a):
    return [comb(5, i) * a**i * (1 - a) ** (4 - i) for i in range(5)]


def g(a):
    return (1 + a / 2) ** 7


def price(d):
    t = 4 - d / 2
    return (t - 1) * (t + Q(39, 5)) * t * (t * t - 1) * (t * t - 4) / 39168


def F(A, X, Y, d):
    a = 1 + (X + Y) / 4 - d / 8
    q = (1 + X / 2) * (1 + Y / 2)
    T = [one, a]
    for k in range(1, 8):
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
    # Tests on the full cubes
    assert price(zero) + price(16 * one) == 1 and price(16 * one) == gamma
    print(
        "Eight positive matrices and one positive on the last four coordinates. Contact identity."
    )
    c = sum(a * q for a, q in zip(v(x), A[0][0])) / b[0]
    D = (
        2 * g(x) * c
        - (1 - x) * F(A, x, x, zero)
        - (1 - x / 2) * (1 + x / 2) ** 9
        - gamma * (1 - x) * (1 + x / 2) ** 4
    )
    show(D - Q(1, 300) * x * g(x) ** 2, "diagonal with bonus")
    eps = Q(1, 10000000)

    def cy(i, j, k):
        return (1 - i) * (1 - j) * g(k) * (F(A, i, j, 4 + 2 * k) + eps * (i + j + k * (1 - k)))

    show(-cy(x, y, u) - cy(y, u, x) - cy(u, x, y), "triangle")
    for low in [6, 10]:
        show(-F(A, x, y, low + 2 * u) - eps * (x + y) * g(x) * g(y), f"chord from {low}")

    def rem(x):
        return x * x * (1 - x) * (1 - x / 2) * (1 + x / 2) ** 2

    def residual(d):
        return (rem(x) * g(y) + rem(y) * g(x)) / 29 - (1 - x) * (1 - y) * (
            F(A, x, y, d) + eps * (x + y) * g(x) * g(y)
        )

    d = 14 + (2 + 4 * x + 4 * y) * u
    p = (1 + x / 2) * (1 + y / 2)
    B = d / 2 - 4 - x - y
    show(
        p * p * residual(d) + gamma * (1 - x) * (1 - y) * (B * B - 4 * p * p) ** 2 / 144,
        "long chord, active square",
    )

    # d below the switch. 4x+4y+xy >=2.
    t = residual(14 + (4 * x + 4 * y + x * y - 2) * u)
    show(t.compose(x, (one + y) / 2, u), "below the switch, y >= 1/2")
    n = int(t.degrees()[0])
    # substitute y -> y/2 and x -> (2-2y+(2+5y/2)x)/(4+y/2)
    P = 2 - 2 * y + (2 + 5 * y / 2) * x
    Q0 = 4 + y / 2
    T = sum(c * P**i * Q0 ** (n - i) * (y / 2) ** j * u**k for (i, j, k), c in t.to_dict().items())
    show(T, "below the switch, y <= 1/2")
