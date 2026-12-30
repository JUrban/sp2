"""Exact coefficient test. Use Python 3, python-flint and NumPy object arrays."""

from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat
from math import comb, lcm
import sys
from pathlib import Path
import numpy as np
from integrals import ceilings

ctx = fmpq_mpoly_ctx.get(("r", "t", "u"))
r, t, u = ctx.gens()
zero = 0 * r
one = 1 + zero
second = "second" in sys.argv
g = Q(16, 3) if second else Q(21, 4)
bonus = Q(201, 200) if second else Q(27, 25)


def multiplier(x):
    return 8 * (x + 1) * (x + 12) / 13 if second else (x + 4) ** 2


def load():
    lines = (
        Path(__file__).with_name("second.txt" if second else "matrix.txt").read_text().splitlines()
    )
    den = int(lines[0])
    rows = [[Q(int(i), den) for i in line.split()] for line in lines[1:]]
    cs, ds = rows[:8], rows[8:]
    assert len(ds) == 15 and all(len(v) == 3 for v in cs)
    As = [[[a, b, c], [b, d, e], [c, e, f]] for a, b, c, d, e, f in ds]
    return cs, As


def sphere(x, d, n):
    # Return d^n * Z_i(x/d) for 0 <= i <= n
    p = [one, x]
    for i in range(1, n):
        p.append(((2 * i + 14) * x * p[-1] - i * d * d * p[-2]) / (14 + i))
    return [v * d ** (n - i) for i, v in enumerate(p)]


def angular():
    z = sphere(u, one, 7)
    a = 4 * u
    f = multiplier(a) * a * (a * a - 1) * (a * a - 4) / 46080
    b = []
    for p in reversed(z):
        h = f.leading_coefficient() / p.leading_coefficient()
        assert h > 0
        b.append(h)
        f -= h * p
    assert not f and b[-1] == Q(1, 4320)
    return b[::-1]


def positive(cs, As):
    B = angular()
    for k, H in enumerate(As):
        if k < 8:
            w = [x / 2 for x in cs[k]]
            H = [[B[k]] + w] + [[x] + y for x, y in zip(w, H)]
        assert all(fmpq_mat([x[:j] for x in H[:j]]).det() > 0 for j in range(1, len(H) + 1))
    print("Gegenbauer", *B)
    print("15 positive definite matrices")


def coords(s):
    v = (2 * s - g - 6) / (6 - g)
    return [one, v, v * v]


def cross(cs, x):
    return [sum(a * b for a, b in zip(coords(x), w)) for w in cs]


def gram(As, x, y):
    return [
        sum(a * M[i][j] * b for i, a in enumerate(coords(x)) for j, b in enumerate(coords(y)))
        for M in As
    ]


def dot(a, b):
    assert len(a) == len(b)
    return sum(x * y for x, y in zip(a, b))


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
    if (A > 0).all():
        return 1
    assert depth < 40 and (A[tuple(slice(None, None, max(1, n - 1)) for n in A.shape)] > 0).all(), (
        depth
    )
    # Prefer the direction with the largest variation among low rows.
    mask = A <= 0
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


def check(cs, As):
    l, h = Q(2291287, 1000000), Q(244949, 100000)
    if second:
        l = Q(2309401, 10**6)
    assert l * l < g and h * h > 6
    unit = (0, 1)
    box = [(l, h), (l, h), unit]
    s = r * r
    d = 4 * r
    c = cross(cs, s)
    first = -d + (s + 4 - g + d) * u
    charged = s + 4 - g + (g - 4) * u
    X = 4 - s / 2
    P = multiplier(X) * X * (X + 1) * (4 - X * X) * (6 - g) / 92160
    f = -dot(c, sphere(first, d, 7))
    print("contact to annulus, no charge", cover(controls(f, box)))
    f = P * d**7 - dot(c, sphere(charged, d, 7))
    print("contact to annulus, charge", cover(controls(f, box)))
    c = cross(cs, r)
    diag = 4320 * c[0] - (6 - r) / (6 - g) * sum(gram(As, r, r))
    y = (6 - r) * Q(3927, 2500)
    assert Q(3927, 2500) == Q(31416, 20000)
    sinc = 1 - y * y / 6 + y**4 / 120
    cap = (6 - g) * Q(3927, 2500) * sinc
    tot = 0
    for i in range(12):
        a, b = Q(84 + i, 16), Q(85 + i, 16)
        if b <= g:
            continue
        J = (ceilings[i] + 16 * (r - a) * (ceilings[i + 1] - ceilings[i])) / 10000
        margin = diag - bonus * cap * J
        tot += cover(controls(margin, [(max(g, a), b), unit, unit]))
    print("diagonal over", bonus, "of required G", tot)
    d = 2 * r * t
    z = -d + ((r + t) ** 2 - 4) * u
    f = -dot(gram(As, r * r, t * t), sphere(z, d, 14))
    print("annulus pairs, degrees", f.degrees(), flush=True)
    print("annulus pairs, boxes", cover(controls(f, box)))


if __name__ == "__main__":
    assert __debug__
    cs, As = load()
    positive(cs, As)
    check(cs, As)
