"""Independent proof by scalar evaluation and rational interpolation. Standard library."""

from fractions import Fraction as R
from functools import lru_cache as memo
from itertools import product, combinations_with_replacement
from math import comb, lcm
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

raw = list(map(R, json.loads(Path(sys.argv[1]).read_text())))
scale = lcm(*(x.denominator for x in raw))
integers = iter(int(scale * x) for x in raw)
coefficients = [next(integers) for _ in range(7)]
assert min(coefficients) > 0
assert sys.argv[2:] in ([], ["interval"], ["cost"])
extended = bool(sys.argv[2:])
cost = sys.argv[2:] == ["cost"]


def read(n):
    rows = [[next(integers) for _ in range(n - i)] for i in range(n)]
    A = [[rows[min(i, j)][abs(i - j)] for j in range(n)] for i in range(n)]
    B = [[R(x) for x in r] for r in A]
    while B:
        assert B[0][0] > 0
        B = [[v - row[0] * w / B[0][0] for v, w in zip(row[1:], B[0][1:])] for row in B[1:]]
    return A


assert len(raw) == (742 if extended else 637)
M = [read(14) for j in range(7 if extended else 6)]
assert not list(integers)
print("Schur tests passed")
degree = 18 if extended else 16
B = degree
L = 16 * B**2
unit = 4319 * 30 * B**3
zunit = 224 * L**5 * (18 * L if extended else 1)
kernel = scale * unit**2 * zunit
K = (-4, -2, -1, 0, 1, 2)


@memo(None)
def columns(X):
    x = R(X, B)
    g = [R(0)] * 6
    tail = [0] * 8
    if x == 2:
        g[-1] = 1
    else:
        for i in range(4):
            if K[i] <= x <= K[i + 1]:
                t = (x - K[i]) / (K[i + 1] - K[i])
                g[i], g[i + 1] = 1 - t, t
                tail[2 * i] = 4 * (t - t * t)
                tail[2 * i + 1] = -8 * t**3 + 12 * t**2 - 4 * t
                break
        else:
            raise ValueError(x)
    zero = [g[i] - R(c, 4319) for i, c in zip((0, 1, 2, 4, 5), (1, 280, 1024, 1024, 280))] + [
        R(1, 30)
    ]
    result = []
    for row in [zero] + (len(M) - 1) * [g]:
        t = [v * unit for v in row + tail]
        assert all(w == int(w) for w in t)
        result.append(list(map(int, t)))
    return result


def dot(a, b):
    assert len(a) == len(b)
    return sum(i * j for i, j in zip(a, b))


@memo(None)
def left(X):
    u = columns(X)
    return [[dot(row, u[j]) for row in mat] for j, mat in enumerate(M)]


@memo(30000)
def factors(A, C):
    return [(1 + 3 * j * j) * dot(row, v) for j, (row, v) in enumerate(zip(left(A), columns(C)))]


def projected(X, Y, Z):
    # The four-scaled input X is opposite the pole.
    a = 4 * B * X - Y * Z
    b = (L - Y * Y) * (L - Z * Z)
    c = a * a
    t = [
        224 * L**5,
        224 * L**4 * a,
        16 * L**3 * (15 * c - b),
        16 * L**2 * a * (17 * c - 3 * b),
        L * (19 * 17 * c * c - 6 * 17 * b * c + 3 * b * b),
        a * (21 * 19 * c * c - 10 * 19 * b * c + 15 * b * b),
    ]
    if extended:
        t = [s * 18 * L for s in t] + [
            23 * 21 * 19 * c**3 - 15 * 21 * 19 * b * c * c + 45 * 19 * b * b * c - 15 * b**3
        ]
    return dot(t, factors(min(Y, Z), max(Y, Z)))


@memo(None)
def single(X, lower=False):
    t = R(X, 4 * B)
    P = [
        t,
        (16 * t * t - 1) / 15,
        (18 * t**3 - 3 * t) / 15,
        (20 * 18 * t**4 - 6 * 18 * t * t + 3) / (15 * 17),
        (22 * 20 * t**5 - 10 * 20 * t**3 + 15 * t) / (15 * 17),
        (24 * 22 * 20 * t**6 - 15 * 22 * 20 * t**4 + 45 * 20 * t * t - 15) / (15 * 17 * 19),
        (26 * 24 * 22 * t**7 - 21 * 24 * 22 * t**5 + 105 * 22 * t**3 - 105 * t) / (15 * 17 * 19),
    ]
    if lower:
        return R(3, 4) + sum(
            (p + R(1, 4319)) * R(c, 1000)
            for c, p in zip([5159, 22505, 57882, 84466, 99832, 55029], P[:6], strict=True)
        )
    ordinary = dot(coefficients, [v + R(1, 4320) for v in P])
    return ordinary * R(kernel, scale) + R(projected(4 * B, X, X), 4319)


den = lcm(*(single(x).denominator for x in range(-4 * B, B + 1)), single(2 * B).denominator)


@memo(None)
def leg(x):
    v = den * single(x)
    assert v.denominator == 1
    return v.numerator


def sample(X, Y, Z):
    return (
        leg(X)
        + leg(Y)
        + leg(Z)
        + den * (projected(X, Y, Z) + projected(Y, Z, X) + projected(Z, X, Y))
    )


def determinant(X, Y, Z):
    return 32 * B**3 - 2 * B * (X * X + Y * Y + Z * Z) + X * Y * Z


@memo(None)
def inverse(n):
    # The Bernstein collocation matrix is scaled uniformly by n**n.
    A = [
        [R(comb(n, j) * i**j * (n - i) ** (n - j)) for j in range(n + 1)]
        + [R(i == j) for j in range(n + 1)]
        for i in range(n + 1)
    ]
    for j in range(n + 1):
        m = A[j][j]
        A[j] = [w / m for w in A[j]]
        for k in range(n + 1):
            if k != j:
                w = A[k][j]
                A[k] = [u - w * v for u, v in zip(A[k], A[j])]
    den = lcm(*(x.denominator for row in A for x in row[n + 1 :]))
    return [[int(den * x) for x in row[n + 1 :]] for row in A]


def points(label, n):
    axes = []
    for a, b in label:
        if a == b:
            axes.append([a * B])
        else:
            axes.append([B * a + B * (b - a) * t // n for t in range(n + 1)])
    yield from product(*axes)


def table(label, n, func):
    data = [func(*v) for v in points(label, n)]
    for _ in range(sum(a != b for a, b in label)):
        lines = [data[i : i + n + 1] for i in range(0, len(data), n + 1)]
        data = [dot(w, line) for w in inverse(n) for line in lines]
    # Positive scaling has no effect on a sign test. Round upward to keep integers small.
    shift = max(0, max(abs(x).bit_length() for x in data) - 120)
    return [-((-x) >> shift) for x in data]


def divide(data, n):
    # Halve the last variable then move it to the front.
    lo = [[] for _ in range(n + 1)]
    hi = [[] for _ in range(n + 1)]
    for i in range(0, len(data), n + 1):
        row = data[i : i + n + 1]
        for j in range(n + 1):
            lo[j].append(row[0])
            hi[n - j].append(row[-1])
            row = [(x + y + 1) // 2 for x, y in zip(row, row[1:])]
    return sum(lo, []), sum(hi, [])


def trial(p, q):
    # Minimize -p/q over the positive values of q.
    assert len(p) == len(q)
    if any(w >= 0 and v >= 0 for w, v in zip(p, q)):
        return False
    s, t = 1, 0
    for w, v in zip(p, q):
        if v > 0 and -w * t < s * v:
            s, t = -w, v
    # We may reduce the resulting multiplier a little to get strict signs.
    return t == 0 or all(w * t + s * v < 0 for w, v in zip(p, q) if v <= 0)


def visit(p, q, depth):
    if max(p) < 0 or max(q) < 0:
        return 1, depth
    if extended and trial(p, q):
        return 1, depth
    assert depth < 90 and len(p) > 1
    a, b = divide(p, degree)
    c, d = divide(q, degree if extended else 4)
    n, i = visit(a, c, depth + 1)
    m, j = visit(b, d, depth + 1)
    return m + n, max(i, j)


def charts():
    vals = [(1, 0), (0, -1), (-1, -2), (-2, -4)]
    fixed = (2, 2)
    for i in (0, 1):
        for c in combinations_with_replacement(vals, 3 - i):
            yield (fixed,) * i + c
    for v in [fixed, (-2, -2), (0, 1)] if extended else [fixed, (-2, -2), (1, 1), (0, 0)]:
        yield (fixed, fixed, v)


def costs():
    for label in charts():
        yield label, 0
    if cost:
        for i in [1, 2, 3]:
            for a in [-2, -1]:
                yield ((2, 2), (2, 2), (a, a + 1)), i


@memo(None)
def gapweight(x):
    for a, b in [(-4, -2), (-2, -1), (-1, 0), (0, 1)]:
        if a * B <= x <= b * B:
            return R((x - a * B) * (b * B - x), (b - a) * B**2) ** 2
    assert x == 2 * B
    return R(0)


def adjusted(X, Y, Z):
    margin = R(1, 40000000) + R(3, 20000000) * (gapweight(X) + gapweight(Y) + gapweight(Z))
    if mode:
        a = R(-Z, B)
        margin -= [R(9, 20) * a, 4 * a - 2 * a * a, R(2, 3)][mode - 1]
    elif X == Y == 2 * B and 0 <= Z <= B:
        t = R(Z, B)
        margin += R(1, 1000) * t * (1 - t) ** 2
    return sample(X, Y, Z) * normal + int(add(margin))


def add(margin):
    x = margin * kernel * 3 * den * normal
    assert x.denominator == 1
    return x


def verify_diagonal():
    def loss(X):
        return single(X, True) - R(projected(4 * B, X, X), kernel)

    def branch(a, d):
        if max(a) < 0:
            return 1
        assert d < 60 and len(a) > 1
        b, c = divide(a, degree)
        return branch(b, d + 1) + branch(c, d + 1)

    vals = [loss(x) for x in range(-4 * B, B + 1)] + [loss(2 * B)]
    l = lcm(*(x.denominator for x in vals))
    for iv in [(2, 2), (0, 1), (-1, 0), (-2, -1), (-4, -2)]:
        p = table([iv], degree, lambda x: (loss(x) * l).numerator)
        print("Diagonal", iv, branch(p, 0))
    n = 4321
    for v in [R(n * (n - 1) * (n - 2), 120000000), R(n * (n - 1), 4 * 4319)]:
        assert v * (R(4320, n)) ** 2 > 670


if cost:
    normal = 120000000 * 4 * B**4
    verify_diagonal()

height = total = seen = 0
for label, mode in costs():
    p = table(label, degree, adjusted if cost else sample)
    q = table(label, degree if extended else 4, determinant)
    n, h = visit(p, q, 0)
    print(label, n, h, flush=True)
    total += n
    height = max(height, h)
    seen += 1
assert seen == (39 if cost else 33 if extended else 34)
print("PASS", seen, "charts", total, "leaves", height, "max depth")
