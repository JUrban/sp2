"""Direct interpolation check of all 8 matrices and 6 sign conditions. Standard library only."""

from fractions import Fraction as Q
from math import comb, lcm, prod
from itertools import product, permutations
from functools import lru_cache
from pathlib import Path


import sys

assert sys.argv[1:] in ([], ["other"], ["motion"])
motion = sys.argv[1:] == ["motion"]
other = sys.argv[1:] == ["other"]


def read():
    f = Path(__file__).with_name(
        "motion.txt" if motion else ("other.txt" if other else "blocks.txt")
    )
    lines = f.read_text().splitlines()
    assert len(lines) == 9
    blocks = []
    for row in lines[1:]:
        a, b, c, d, e, f, g, h, i, j, k, l, m, n, o = map(int, row.split())
        assert a == 10**11 == int(lines[0])
        M = [[a, b, c, d, e], [b, f, g, h, i], [c, g, j, k, l], [d, h, k, m, n], [e, i, l, n, o]]
        for k in range(1, 6):
            assert (
                sum(
                    prod(M[i][p[i]] for i in range(k))
                    * (-1) ** sum(p[i] > p[j] for i in range(k) for j in range(i + 1, k))
                    for p in permutations(range(k))
                )
                > 0
            )
        blocks.append(M)
    return blocks


def P(d):
    x = 4 - Q(d, 2)
    if other:
        return x * (x - 1) * (x + 1) * (x + 2) ** 2 * (x + 4) ** 2 / 1105920
    return x**2 * (x - 1) * (x + 1) * (x + 2) * (x + 4) ** 2 / 576000


def T(s, t, d):
    # Homogeneous lift from the angular variable, s and t are squared lengths.
    u = (s + t - d) / 8
    v = s * t / 16
    A = [Q(1), u]
    for k in range(1, 7):
        A.append(((14 + 2 * k) * u * A[k] - k * v * A[k - 1]) / (k + 14))
    return A


def constant_terms():
    # Solve for the coefficients of the angular identity at 8 equally spaced chords.
    R = [T(Q(4), Q(4), Q(2 * i)) + [P(2 * i)] for i in range(8)]
    for i in range(8):
        R[i] = [x / R[i][i] for x in R[i]]
        for j in range(8):
            if j != i:
                R[j] = [a - b * R[j][i] for a, b in zip(R[j], R[i])]
    v = [s[-1] for s in R]
    assert min(v) > 0 and v[0] == Q(1, 4320) and sum(v) == 1 - 280 * P(4)
    assert P(4) == (Q(1, 320) if other else Q(3, 1000))
    return v


M = read()
coeff = constant_terms()


@lru_cache(None)
def basis(x):
    return [
        (1 - x) ** 4,
        5 * x * (1 - x) ** 3,
        10 * x * x * (1 - x) ** 2,
        10 * x**3 * (1 - x),
        5 * x**4,
    ]


@lru_cache(None)
def mixed(x, y):
    V, W = basis(x), basis(y)
    return [
        b * sum(V[i] * M0[i][j] * W[j] for i in range(5) for j in range(5)) / 10**11
        for b, M0 in zip(coeff, M)
    ]


def F(x, y, d):
    return sum(c * z for c, z in zip(mixed(x, y), T(4 + 2 * x, 4 + 2 * y, d)))


def g(x):
    return (1 + x / 2) ** 4


def a(x):
    return (1 - x) / g(x)


def diagonal(x):
    u = 2 * mixed(x, Q(0))[0] / coeff[0]
    return (
        u
        - a(x) * F(x, x, Q(0))
        - (1 - x / 2) / (1 + x / 2)
        - (
            x * (Q(1, 10000) if motion else Q(1, 50) if other else Q(3, 100))
            + 280 * P(4) * (1 - x) ** 3
        )
        * g(x)
    ) * g(x)


def triple(x, y, z):
    # Sum the three actual kernel values, then clear the shared denominator.
    e = Q(1, 100000000 if motion else 10000000)

    def term(x, y, z):
        def q(u):
            if motion:
                return (1 - u) * (1 - u + Q(11, 50) * u**2 + Q(3, 50) * u * (1 - u) * (6 * u - 1))
            return ((1 - u) + (1 - u) ** 3) / 2

        neg = P(Q(4)) * q(x) * q(y) * (1 - z) ** 4
        return a(x) * a(y) * (F(x, y, 4 + 2 * z) + e * (x + y + z - z * z)) - neg

    return -g(x) * g(y) * g(z) * (term(x, y, z) + term(z, x, y) + term(y, z, x))


def chord(x, y, z, i):
    lo = 6 + 2 * i
    hi = lo + 2 if i < 3 else 2 * ((4 + 2 * x) + (4 + 2 * y))
    d = lo + (hi - lo) * z
    cost = P(d) * ((1 - x) * (1 - y)) ** (2 if i == 1 and other else 5)
    return g(x) * g(y) * (cost - Q(x + y, 100000000 if motion else 10000000)) - F(x, y, d)


def interpolation(m):
    # Lagrange polynomials in y=x/(1-x), all multiplied by m!*(1+y)^m.
    columns = []
    for j in range(m + 1):
        p = [(-1) ** (m - j) * comb(m, j)]
        for i in range(m + 1):
            if i == j:
                continue
            p = [(m - i) * a - i * b for a, b in zip([0] + p, p + [0])]
        columns.append(p)
    scale = lcm(*(comb(m, i) for i in range(m + 1)))
    return [[v * (scale // comb(m, i)) for v in z] for i, z in enumerate(zip(*columns))]


def make(dim, func):
    data = [func(*v) for v in product(*(range(d + 1) for d in dim))]
    return tuple(d + 1 for d in dim), data


def transform(A, axis, M):
    dims, X = A
    length = dims[axis]
    stride = prod(dims[axis + 1 :])
    Y = [0] * len(X)
    for i in range(0, len(X), length * stride):
        for j in range(i, i + stride):
            v = X[j : j + length * stride : stride]
            Y[j : j + length * stride : stride] = [sum(map(int.__mul__, row, v)) for row in M]
    return dims, Y


def control(A):
    for i, n in enumerate(A[0]):
        A = transform(A, i, interpolation(n - 1))
    return A


def interval(A, depth=0):
    dims, X = A
    if min(X) >= 0:
        return 1
    assert depth < 110
    # Bisect along the coordinate with the largest edge through the worst control.
    k = X.index(min(X))
    errors = []
    for i, n in enumerate(dims):
        stride = prod(dims[i + 1 :])
        t = (k // stride) % n
        err = max(X[q] for q in range(k - t * stride, k + (n - t) * stride, stride))
        errors.append(err - X[k])
    i = depth % len(dims) if depth > 16 else max(range(len(errors)), key=errors.__getitem__)
    n = dims[i]
    left = [[comb(j, k) << (n - 1 - j) for k in range(n)] for j in range(n)]
    right = [v[::-1] for v in left[::-1]]
    return interval(transform(A, i, left), depth + 1) + interval(transform(A, i, right), depth + 1)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def show(deg, fun, title):
    shape, X = make(deg, lambda *js: fun(*(Q(j, n) for j, n in zip(js, deg))))
    l = lcm(*(x.denominator for x in X))
    Y = [x.numerator * (l // x.denominator) for x in X]
    print(title, "nodes", len(Y), "boxes", interval(control((shape, Y))), flush=True)


if __name__ == "__main__":
    assert __debug__
    print("Coefficients", *coeff)
    show((16,), diagonal, "diagonal")
    show((16, 16, 16), triple, "cyclic")
    for i in range(4):
        show(
            (16, 16, 7) if i == 3 else (11, 11, 7),
            lambda a, b, c: chord(a, b, c, i),
            f"chord {6 + 2 * i}",
        )
