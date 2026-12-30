"""Direct interpolation check of nine matrices and seven sign conditions. Standard library only."""

from fractions import Fraction as Q
from math import comb, lcm, prod
from itertools import product, permutations
from functools import lru_cache
from pathlib import Path


def read():
    f = Path(__file__).with_name("table.txt")
    lines = f.read_text().splitlines()
    assert len(lines) == 10 and int(lines[0]) == 10**11
    blocks = []
    for i, row in enumerate(lines[1:]):
        a, b, c, d, e, f, g, h, j, k, l, m, n, o, p = map(int, row.split())
        M = [[a, b, c, d, e], [b, f, g, h, j], [c, g, k, l, m], [d, h, l, n, o], [e, j, m, o, p]]
        assert a == (10**11 if i < 8 else 0)
        if i == 8:
            assert M[0] == [0] * 5
        for start in range(int(i == 8), 5):
            inds = range(start, 5)
            assert (
                sum(
                    prod(M[t][v] for t, v in zip(inds, perm))
                    * (-1) ** sum(v > z for i, v in enumerate(perm) for z in perm[i + 1 :])
                    for perm in permutations(inds)
                )
                > 0
            )
        blocks.append(M)
    return blocks


def P(d):
    x = 4 - Q(d, 2)
    return x * (x - 1) * (x + 1) * (x - 2) * (x + 2) * (x - 1) * (x + Q(39, 5)) / 39168


def T(s, t, d):
    # Homogeneous lift from the angular variable, s and t are squared lengths.
    u = (s + t - d) / 8
    v = s * t / 16
    A = [Q(1), u]
    for k in range(1, 9):
        A.append(((14 + 2 * k) * u * A[k] - k * v * A[k - 1]) / (k + 14))
    return A


def constant_terms():
    # Solve for the coefficients of the angular identity at 8 equally spaced chords.
    R = [T(Q(4), Q(4), Q(2 * i))[:8] + [P(2 * i)] for i in range(8)]
    for i in range(8):
        R[i] = [x / R[i][i] for x in R[i]]
        for j in range(8):
            if j != i:
                R[j] = [a - b * R[j][i] for a, b in zip(R[j], R[i])]
    v = [s[-1] for s in R]
    assert min(v) > 0 and v[0] == Q(1, 4320) and sum(v) + P(16) == 1
    return v


M = read()
coeff = constant_terms() + [1]


@lru_cache(None)
def basis(x):
    return [
        (1 - x) ** 4,
        5 * x * (1 - x) ** 3,
        10 * x**2 * (1 - x) ** 2,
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
    return (1 + x / 2) ** 7


def a(x):
    return (1 - x) / g(x)


def base(x):
    return (1 - x) / (1 + x / 2) ** 5


def weight(x):
    return (1 - x / 2) * base(x)


def diagonal(x):
    # Cancel the common (1-x) before evaluating at 1
    r = 1 + x / 2
    return (
        2 * g(x) * mixed(x, Q(0))[0] / coeff[0]
        - (1 - x) * F(x, x, Q(0))
        - (1 - x / 2) * r**9
        - P(16) * (1 - x) * r**4
        - x * g(x) ** 2 / 300
    )


def triple(x, y, z):
    # Sum the three actual kernel values, then clear the shared denominator.
    e = Q(1, 10000000)

    def term(x, y, z):
        return a(x) * a(y) * (F(x, y, 4 + 2 * z) + e * (x + y + z - z * z))

    return -g(x) * g(y) * g(z) * (term(x, y, z) + term(z, x, y) + term(y, z, x))


def chord(x, y, z, lo):
    return -F(x, y, lo + 2 * z) - g(x) * g(y) * (x + y) / 10000000


def ramp(x, y, d):
    total = a(x) * a(y) * F(x, y, d) + (x + y) * (1 - x) * (1 - y) / 10000000
    return (x * x * weight(x) + y * y * weight(y)) / 29 - total


def outer(x, y, z):
    s = 4 + 2 * x
    t = 4 + 2 * y
    d = 14 + z * (2 * (s + t) - 14)
    b = 8 * (d - s - t) / (s * t)
    return (ramp(x, y, d) + P(16) * base(x) * base(y) * ((b * b - 4) / 12) ** 2) * (s * t / 16) ** 9


def inner(a, b, z, restricted):
    x = a / 2 if restricted else 1 - a / 2
    den = 4 + x if restricted else 1
    y = 1 - b * (2 + 5 * x) / den if restricted else b
    hi = 4 * x + 4 * y + x * y + 12
    d = 14 + z * (hi - 14)
    return ramp(x, y, d) * g(x) * g(y) * den**13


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
    show((17,), diagonal, "diagonal")
    show((15, 15, 15), triple, "cyclic")
    for d in (6, 10):
        show((12, 12, 8), lambda a, b, c: chord(a, b, c, d), f"chord {d}")
    show((15, 15, 8), outer, "full square")
    show((13, 13, 8), lambda a, b, c: inner(a, b, c, False), "below switch, large x")
    show((26, 13, 8), lambda a, b, c: inner(a, b, c, True), "below switch, small x")
