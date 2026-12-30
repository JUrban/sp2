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
b2, b4, b6 = [next(integers) for _ in range(3)]
assert min(b2, b4, b6) > 0


def read(n):
    rows = [[next(integers) for _ in range(n - i)] for i in range(n)]
    A = [[rows[min(i, j)][abs(i - j)] for j in range(n)] for i in range(n)]
    B = [[R(x) for x in r] for r in A]
    while B:
        assert B[0][0] > 0
        B = [[v - row[0] * w / B[0][0] for v, w in zip(row[1:], B[0][1:])] for row in B[1:]]
    return A


positive = sys.argv[2:] == ["positive"]
M = [read(n) for n in ((15, 15, 15, 15, 14, 14) if positive else (12, 12, 12, 12, 11, 11))]
assert not list(integers)
print("Schur tests passed")

# Inner products are scaled by four. Use a second integer scale B for grid evaluations.
switch = sys.argv[2:] == ["switch"] or positive
degree = 18 if positive else 16
B = (36 if positive else 16) ** 3
L = 16 * B**2
unit = 4319 * 16 * B ** (4 if positive else 3)
zunit = 224 * L**5
kernel = scale * unit**2 * zunit
pair = scale * 15 * 17 * 19 * L**3
base = lcm(kernel, pair)
cost = 3 * 4318 * 4319 * base
assert cost % kernel == cost % pair == 0
# The final claim is also multiplied by 1500000 to include the price.


@memo(None)
def columns(X):
    x = R(X, B)
    # Entries indexed by -4,-2,-1,0,1,2. Values at either join are unambiguous.
    if switch and -3 <= x <= -2:
        g = [0, 1, 0, 0, 0, 0]
        a = -2 - x
        extra = [a, 2 * a * a - a, 8 * a**3 - 8 * a * a + a, 0, 0, 0, 0]
    elif -4 <= x <= -3:
        g = [1, 0, 0, 0, 0, 0]
        a = x + 4
        extra = [a, 2 * a * a - a, 8 * a**3 - 8 * a * a + a, 0, 0, 0, 0]
    elif x == -2 or x == 2:
        g = [0, int(x < 0), 0, 0, 0, int(x > 0)]
        extra = [0] * 7
    elif -1 <= x <= 0:
        g = [0, 0, -x, 1 + x, 0, 0]
        extra = [0, 0, 0, x + x * x, x * x + x**3, 0, 0]
    else:
        assert 0 < x <= 1
        g = [0, 0, 0, 1 - x, x, 0]
        extra = [0, 0, 0, 0, 0, x - x * x, 3 * x * x - x - 2 * x**3]
    if positive:
        u = extra[0]
        extra = (
            extra[:3]
            + [32 * u**4 - 48 * u**3 + 18 * u**2 - u]
            + extra[3:5]
            + [extra[3] * (2 * x * x - 1)]
            + extra[5:]
            + [extra[5] * (8 * x * x - 8 * x + 1)]
        )
    zero = [g[i] - R(c, 4319) for i, c in zip((0, 1, 2, 4, 5), (1, 280, 1024, 1024, 280))]
    moment = [sum(v * R(j, 2) ** i for v, j in zip(g, [-4, -2, -1, 0, 1, 2])) for i in range(5)]
    U = [zero, g[1:], g[1:], g[1:], moment[:4], moment[:3] + [moment[4]]]
    result = []
    for row in U:
        t = [v * unit for v in row + extra]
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
    return dot(t, factors(min(Y, Z), max(Y, Z)))


@memo(None)
def single(X):
    u = X * X
    v = 16 * u - L
    w = 20 * 18 * u * u - 6 * 18 * L * u + 3 * L * L
    z = 24 * 22 * 20 * u**3 - 15 * 22 * 20 * L * u * u + 45 * 20 * L * L * u - 15 * L**3
    d = b2 * 17 * 19 * L**2 * v + b4 * 19 * L * w + b6 * z
    Bx = d * 4319 + (b2 + b4 + b6) * 15 * 17 * 19 * L**3
    return Bx * 4318 * (base // pair) + projected(4 * B, X, X) * 4319 * (base // kernel)


@memo(None)
def score(X, incidence):
    u = abs(X)
    if switch and -3 * B <= X <= -2 * B:
        return 3 * (-X - 2 * B) * B**2
    if -4 * B <= X <= -3 * B:
        return (X + 4 * B) * B**2
    if u > B:
        return 0
    weight = (3 if switch else 1) * u * u * (B - u)
    if not incidence:
        return weight
    if positive:
        return weight - 25000 * max(0, X) * (B - u) * B
    if X >= 0:
        return weight - (42000 if switch else 12000) * u * (B - u) * B
    return weight - (1750 if switch else 500) * u * (3 * u - 2 * B) * (3 * B + 5 * u)


def sample(X, Y, Z):
    total = projected(X, Y, Z) + projected(Y, Z, X) + projected(Z, X, Y)
    poly = 4318 * 4319 * (base // kernel) * total + single(X) + single(Y) + single(Z)
    extra = score(X, Y == Z == 2 * B) + score(Y, Z == X == 2 * B) + score(Z, X == Y == 2 * B)
    if positive:
        return 30_000_000 * B**3 * poly + cost * extra
    return (300000 if switch else 1500000) * B**3 * poly + cost * extra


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
    if label == "antipode":
        for i in range(n + 1):
            t = B * i // n
            yield (-4 * B, -t, t)
        return
    # Read inner magnitudes in decreasing order, with all sign words.
    for grid in product(range(n + 1), repeat=sum(abs(a) != 2 for a in label)):
        it = iter(grid)
        x = []
        last = B
        for a in label:
            if abs(a) == 2:
                x.append(B * a)
            elif a == 0:
                t = B * next(it) // n
                x.append(-2 * B - t if switch else -4 * B + t)
            else:
                z = last * next(it)
                assert z % n == 0
                last = z // n
                x.append(a * last)
        yield tuple(x)


def table(label, n, func):
    data = [func(*v) for v in points(label, n)]
    for _ in range(1 if label == "antipode" else sum(abs(a) != 2 for a in label)):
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


def visit(p, q, depth):
    if max(p) <= 0 or max(q) < 0:
        return 1, depth
    assert depth < 64 and len(p) > 1
    a, b = divide(p, degree)
    c, d = divide(q, 4)
    n, i = visit(a, c, depth + 1)
    m, j = visit(b, d, depth + 1)
    return m + n, max(i, j)


seen = total = height = 0
for k in range(3, -1, -1):
    for constant in combinations_with_replacement([-2, 0, 2], 3 - k):
        for signs in product([-1, 1], repeat=k):
            label = constant + signs
            if switch and label in [(-2, -2, 0), (-2, 0, 0), (0, 0, 0), (0, 2, 2)]:
                # The only feasible value of these arguments is the common endpoint.
                continue
            p = table(label, degree, sample)
            q = table(label, 4, determinant)
            n, h = visit(p, q, 0)
            print(label, n, h, flush=True)
            total += n
            height = max(height, h)
            seen += 1
if switch:
    assert sample(-4 * B, -2 * B, 2 * B) == 0
    n, h = visit(table("antipode", degree, sample), table("antipode", 4, determinant), 0)
    total += n + 1
    seen += 2
    height = max(height, h)
assert seen == (40 if switch else 42)
print("PASS", seen, "charts", total, "leaves", height, "max depth")


# Diagonal price. Here x is four times the cosine.
def lower(X):
    t = R(X, 4 * B)
    P = [
        t,
        (16 * t * t - 1) / 15,
        (18 * t**3 - 3 * t) / 15,
        (20 * 18 * t**4 - 6 * 18 * t * t + 3) / (15 * 17),
        (22 * 20 * t**5 - 10 * 20 * t**3 + 15 * t) / (15 * 17),
        (24 * 22 * 20 * t**6 - 15 * 22 * 20 * t**4 + 45 * 20 * t * t - 15) / (15 * 17 * 19),
    ]
    c = [106181, 691713, 1024821, 2034854, 2612923, 934754]
    if switch:
        c = [1899611, 9383494, 18430716, 18483104, 40308538, 0]
    if positive:
        d = [7829, 44839, 95555, 230487, 232838, 334970]
        return R(138, 100000) + sum(v * (p + R(1, 4319)) for v, p in zip(d, P)) / 10**6
    return (R(468, 1000) if switch else R(273, 10000)) + sum(
        v * (p + R(1, 4319)) for v, p in zip(c, P)
    ) / 10**6


def residual(X):
    return R(projected(4 * B, X, X), kernel) - lower(X)


assert residual(-2 * B) > 0 and residual(2 * B) > 0
assert residual(-4 * B) > 0
for start in (-3, -1, 0) if switch else (-4, -1, 0):
    a = [residual(start * B + i * (B // degree)) for i in range(degree + 1)]
    assert all(v > 0 for v in a)
    den = lcm(*(x.denominator for x in a))
    vals = [int(v * den) for v in a]
    # Negation reverses the upper rounding of divide, giving a lower enclosure.
    c = [dot(w, vals) for w in inverse(degree)]

    def prove_negative(V, depth):
        if max(V) < 0:
            return 1
        assert depth < 20
        low, high = divide(V, degree)
        return prove_negative(low, depth + 1) + prove_negative(high, depth + 1)

    print("Diagonal from", start, "leaves", prove_negative([-x for x in c], 0))
intercept = R(b2 + b4 + b6, scale)
if positive:
    assert R(4319 * 138, 4318 * 100000) + intercept * R(4318, 4319) > R(2380, 400 * 4320)
    print("Price 2380 verified")
elif switch:
    assert R(4319 * 468, 4318 * 1000) + intercept * R(4318, 4319) > R(21 * 4800, 50 * 4320)
    print("Price 4800 verified")
else:
    assert R(4319 * 273, 4318 * 10000) + intercept * R(4318, 4319) > R(3 * 5120, 125 * 4320)
    print("Price 5120 verified")
