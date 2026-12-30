"""Rational interpolation of the ordered line tests, using only the standard library."""

from fractions import Fraction as R
from functools import lru_cache as memo
from itertools import product, combinations_with_replacement
from math import comb
from pathlib import Path
import sys, json

if not __debug__:
    raise ValueError("assertions required")
stream = iter(R(x) for x in json.loads(Path(sys.argv[1]).read_text()))
b = [k * next(stream) for k in (3, 8, 16)]
assert min(b) > 0


def read(n):
    rows = [[next(stream) for j in range(i, n)] for i in range(n)]
    M = [[rows[min(i, j)][abs(i - j)] for j in range(n)] for i in range(n)]
    T = M
    while T:
        assert T[0][0] > 0
        T = [[v - row[0] * w / T[0][0] for v, w in zip(row[1:], T[0][1:])] for row in T[1:]]
    return M


M = list(map(read, [3, 4, 4, 4, 3]))
assert not list(stream)
print("Schur tests passed")


@memo(None)
def component(t):
    # The second value in the input pair is the indicator of a variable product.
    x, H = t
    y = x * x
    if y == 4:
        return [
            [R(1879, 2159), -R(1024, 2159), 0],
            [0, x, 0, 0],
            [0, 0, 1, 0],
            [0, x, 0, 0],
            [1, 1, 0],
        ]
    a = [x, 0, H * x, H * (x - 2 * x**3)]
    return [[-R(280, 2159), y - R(1024, 2159), H * y], a, [1, y, 0, H * y], a, [1, y / 4, H * y]]


@memo(None)
def C(k, t, u):
    a = component(t)[k]
    v = component(u)[k]
    return (3 * k * k + 1) * sum(y * sum(q * p for q, p in zip(row, v)) for y, row in zip(a, M[k]))


@memo(None)
def pole(t, u, v):
    x = t[0] / 4
    y = u[0] / 4
    z = v[0] / 4
    h = x - y * z
    B = (1 - y * y) * (1 - z * z)
    # Transverse polynomials in dimension fifteen.
    g = (
        1,
        h,
        (15 * h * h - B) / 14,
        (17 * h**3 - 3 * h * B) / 14,
        (19 * 17 * h**4 - 6 * 17 * h * h * B + 3 * B**2) / (14 * 16),
    )
    return sum(c * C(k, u, v) for k, c in enumerate(g))


@memo(None)
def single(t):
    v = t[0]
    x = (v / 4) ** 2
    P = [
        (16 * x - 1) / 15,
        (20 * 18 * x * x - 6 * 18 * x + 3) / (15 * 17),
        (24 * 22 * 20 * x**3 - 15 * 22 * 20 * x * x + 45 * 20 * x - 15) / (15 * 17 * 19),
    ]
    d = sum(C(k, t, t) * (1 - x) ** k for k in range(5))
    return d / 2158 + sum(c * (p + R(1, 2159)) for c, p in zip(b, P))


def run(t, u, v):
    value = sum(single(i) + pole(i, j, k) for i, j, k in [(t, u, v), (u, v, t), (v, t, u)])
    return value / 3 + R(9, 20000) * sum(x * x for x, flag in (t, u, v) if flag)


def interpolate(n):
    X = [R(j, n) for j in range(n + 1)]
    Z = [
        [comb(n, j) * x**j * (1 - x) ** (n - j) for j in range(n + 1)]
        + [int(i == j) for j in range(n + 1)]
        for i, x in enumerate(X)
    ]
    for i in range(n + 1):
        p = Z[i][i]
        Z[i] = [x / p for x in Z[i]]
        for j in range(n + 1):
            if j != i:
                Z[j] = [y - Z[j][i] * x for x, y in zip(Z[i], Z[j])]
    return X, [row[n + 1 :] for row in Z]


X, A = interpolate(12)


def half(d, axis):
    a, b = {}, {}
    for node in d:
        if node[axis]:
            continue
        row = [d[node[:axis] + (i,) + node[axis + 1 :]] for i in range(13)]
        for j in range(13):
            a[node[:axis] + (j,) + node[axis + 1 :]] = row[0]
            b[node[:axis] + (12 - j,) + node[axis + 1 :]] = row[-1]
            row = [(x + y) / 2 for x, y in zip(row, row[1:])]
    return a, b


def cover(d, zero, depth=0):
    if all((e == 0 if p[0] < zero else e < 0) for p, e in d.items()):
        return 1, depth
    assert depth < 24
    k = depth % len(next(iter(d)))
    p, q = half(d, k)
    i, a = cover(p, zero, depth + 1)
    j, b = cover(q, 0 if k == 0 else zero, depth + 1)
    return i + j, max(a, b)


def check(markers, sign):
    fixed = [(R(j), False) for j in markers]
    cost = mark_cost = markers == (2, 2)
    if len(markers) == 3:
        fixed[0] = (sign * fixed[0][0], False)
        assert run(*fixed) == 0
        return
    n = 3 - len(markers)
    values = {}
    for p in product(range(13), repeat=n):
        a = X[p[0]]
        v = [a] + [a * X[j] for j in p[1:]]
        v[-1] *= sign
        z = run(*fixed, *[(x, True) for x in v])
        if mark_cost:
            z -= R(9 * 2158, 20000 * 4) * a * (1 if sign == 1 else -R(2, 5))
        values[p] = z
    for axis in range(n):
        tmp = {}
        for p in values:
            if p[axis]:
                continue
            f = lambda j: p[:axis] + (j,) + p[axis + 1 :]
            L = [values[f(j)] for j in range(13)]
            for j, row in enumerate(A):
                tmp[f(j)] = sum(x * y for x, y in zip(row, L))
        values = tmp
    print(markers, sign, len(values), cover(values, 1 if cost else 2), flush=True)


for m in reversed(range(4)):
    for good in combinations_with_replacement([0, 1, 2], m):
        for sign in [1, -1] if 0 not in good else [1]:
            check(good, sign)
print("Second proof passed")
