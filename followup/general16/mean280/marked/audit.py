"""Independent integer expansion and verification of the upper-line trees. No dependencies."""

import json, sys
from fractions import Fraction as Q
from functools import lru_cache as memo
from itertools import product
from math import comb, lcm, factorial, prod
from pathlib import Path


def plus(X, Y):
    v = [0] * max(len(X), len(Y))
    for j, x in enumerate(X):
        v[j] += x
    for j, x in enumerate(Y):
        v[j] += x
    return v


def times(X, Y):
    Z = [0] * (len(X) + len(Y) - 1)
    for i, x in enumerate(X):
        for j, y in enumerate(Y):
            Z[i + j] += x * y
    return Z


def cheb(d):
    # Coefficients of T_j((4x+1)/3), scaled by 3^j.
    f = [[1], [1, 4]]
    for j in range(1, d):
        f.append(plus(times([2, 8], f[-1]), [-9 * x for x in f[-2]]))
    return f


def against(rows, flag, d):
    T = cheb(d)
    R = []
    for row in rows:
        L = [flag * row[0] * 6 * 3**d]
        for j, w in enumerate(row[1:]):
            L = plus(L, [a * w * 3 ** (d - j) for a in T[j]])
        R.append(L)
    return R


@memo(None)
def gegen(n, j):
    # coefficient of x^(j-2i) in the normalized Gegenbauer polynomial
    return [
        (-1) ** i
        * Q(
            factorial(j) * prod(n - 2 + 2 * k for k in range(j - i)),
            2**i * factorial(i) * factorial(j - 2 * i) * prod(n - 2 + k for k in range(j)),
        )
        for i in range(1 + j // 2)
    ]


@memo(None)
def elevate(l, h, d):
    # polar form of x^j, setting i of d arguments to h and all others to l
    T = [
        [
            sum(comb(i, r) * comb(d - i, j - r) * h**r * l ** (j - r) for r in range(j + 1))
            / comb(d, j)
            for j in range(d + 1)
        ]
        for i in range(d + 1)
    ]
    den = lcm(*(x.denominator for row in T for x in row))
    return [[int(den * x) for x in row] for row in T], den


def act(z, K):
    return [sum(x * y for x, y in zip(row, z)) for row in K]


def raw(data):
    h = data["side"]
    assert h == data["leg"]
    N, K = {0: (6999, 512997), 2: (7031, 516997), 10: (7161, 525195)}[h]
    assert N == data["N"]
    q = data["units"]
    assert type(q) is int and q > 0
    d = 13
    assert len(data["G"]) == d + 1 and len(data["B"]) <= 2 * d
    assert min(data["B"] + data["knots"] + [data["marked"], data["eta"]]) >= 0
    b = sum(Q(x * x, q * q) for x in data["G"][0][0]) + Q(sum(data["B"]) + (N - 1) * data["eta"], q)
    assert b < Q(K, 1000)
    print("width", h, "objective", b, "<", Q(K, 1000), flush=True)
    # Work with integer numerators throughout the tensor expansion.
    den = lcm(
        *(
            a.denominator
            for n, J in [(15, d), (16, 2 * d)]
            for j in range(J + 1)
            for a in gegen(n, j)
        )
    )
    unit = den * q * q * 9**d
    u0 = (d + 1) ** 3
    T = [[0] * u0 for i in range(4)]
    pairs = [[0] * (2 * d + 1) for i in range(2)]
    for mark, D in enumerate(pairs):
        D[0] = unit * mark - data["eta"] * (unit // q)
        for j, x in enumerate(data["B"], 1):
            for i, L in enumerate(gegen(16, j)):
                D[j - 2 * i] += int(den * L) * x * q * 9**d
    for k, H in enumerate(data["G"]):
        assert len(H) == d + 2 - k + (k == 0)
        assert all(len(row) == len(H) and all(type(x) is int for x in row) for row in H)
        col = list(zip(*H))
        A = [[p[int(k == 0) :] for p in col] for _ in range(2)]
        A = [against(rows, m, d) for m, rows in enumerate(A)]
        for D, Y in zip(pairs, A):
            for j, L in enumerate(Y):
                if not k:
                    for i, z in enumerate(L):
                        D[i] -= 2 * H[0][j] * z * den * 3**d
                Z = times(L, L)
                for i, z in enumerate(Z):
                    for r in range(k + 1):
                        D[i + 2 * r] += int(z) * den * comb(k, r) * (-1) ** r
        for r, v in enumerate(gegen(15, k)):
            m = k - 2 * r
            B = [0] * (2 * r + 1)
            for i in range(r + 1):
                B[2 * i] = comb(r, i) * (-1) ** i
            Y = [[times(B, p) for p in ps] for ps in A]
            # Form the two-variable products, then insert (x-yz)^m.
            for flag1, flag2 in product([0, 1], repeat=2):
                U = list(zip(*Y[flag1]))
                V = list(zip(*Y[flag2]))
                for i, ui in enumerate(U):
                    for j, vj in enumerate(V):
                        scalar = (
                            sum(a * b for a, b in zip(ui, vj, strict=True)) * int(den * v) * (N - 2)
                        )
                        for s in range(m + 1):
                            a = m - s
                            b = i + s
                            c = j + s
                            ix = (a * (d + 1) + b) * (d + 1) + c
                            T[2 * flag1 + flag2][ix] += scalar * comb(m, s) * (-1) ** s
    return T, pairs, unit


def ceil(a, b=1):
    return -((-a) // b)


def cube(T, unit, d, flags, limits):
    M = d + 1
    u = list(range(3))
    out = [0] * M**3
    for i in u:
        j = (i + 1) % 3
        k = (i + 2) % 3
        H = T[2 * flags[j] + flags[k]]
        for x, y, z in product(range(M), repeat=3):
            idx = [x, y, z]
            out[(x * M + y) * M + z] += H[(idx[i] * M + idx[j]) * M + idx[k]]
    for axis, stride in enumerate((M * M, M, 1)):
        V, L = elevate(*limits[flags[axis]], d)
        unit *= L
        for i in range(0, M**3, M * stride):
            for j in range(stride):
                sl = slice(i + j, i + j + M * stride, stride)
                out[sl] = act(out[sl], V)
    return [ceil(x * (1 << 44), unit) for x in out]


# Univariate cap, degree-three upper lines and diagonal inequalities.
def pieces(a, c, data, marked):
    knots = [2 * a * a / (c + (1 - c) / i) - 1 for i in range(1, 16)]
    r = (c - a) ** 2 / (2 - 2 * c)
    Y = 2 * a * a / (c + r) - 1
    assert (c + r) ** 2 < (1 - r) ** 2 * (2 * a * a / (1 + c))
    knots.append(Y)
    assert all(l < h for l, h in zip(knots, knots[1:]))
    v = [b for i, b in enumerate(knots, 1) if i <= 6 or i >= 11]
    v.extend([Q(j, 1000) for j in [-40, 135, 180, 196, 240, 310, 390, 450]])
    v.append(a)
    for i in range(18):
        v.append(((17 - i) * knots[0] + Q(i, 4)) / 17)
    grid = sorted(set(v))
    q = data["units"]
    price = [Q(x, q) for x in data["knots"]]
    assert len(price) == len(grid)
    X = [c + r - 2 * a * a, c + r]
    Z = [1 - r - 2 * a * a, 1 - r]
    phi = lambda t: (X[0] + X[1] * t) / (Z[0] + Z[1] * t)
    assert Z[0] + Z[1] * Y > 0 and phi(Y) == 0
    assert Q(1, 5) <= phi(Q(1, 3)) <= Q(11, 50) and phi(c) <= Q(27, 100)
    mul = lambda x, A: [x * y for y in A]
    diff = plus(Z, mul(-1, X))
    u3 = mul(14, times(diff, plus(mul(2, Z), mul(15, X))))
    v3 = plus(times(Z, Z), mul(-14, times(X, X)))
    u4 = mul(28, times(diff, plus(Z, mul(16, X))))
    v4 = plus(times(Z, plus(Z, mul(2, X))), mul(-16, times(X, X)))
    if marked:
        yield a, c, u4, v4, [Q(data["marked"], q)]
        return
    points = sorted(set([-Q(1), *grid, *knots, Q(1, 3)]))
    for l, h in zip(points, points[1:]):
        if h <= knots[0]:
            yield l, h, [0], [1], [0]
            continue
        i = sum(t <= l for t in grid) - 1
        slope = (price[i + 1] - price[i]) / (grid[i + 1] - grid[i])
        R = [price[i] - grid[i] * slope, slope]
        if h <= Y:
            j = sum(t <= l for t in knots)
            assert 0 < j <= 15
            yield l, h, [j], [1], R
        elif h <= Q(1, 3):
            yield l, h, u3, v3, R
        else:
            yield l, h, u4, v4, R


def clean(X):
    e = lcm(*(x.denominator for x in X))
    return [int(x * e) for x in X], e


def positive(v, depth=0):
    if min(v) > 0:
        return
    assert min(v[0], v[-1]) > 0 and depth < 50
    left = []
    right = []
    for i in reversed(range(len(v))):
        left.append(v[0] << i)
        right.append(v[-1] << i)
        v = [x + y for x, y in zip(v, v[1:])]
    positive(left, depth + 1)
    positive(right[::-1], depth + 1)


def diagonal(pieces, V, unit):
    for l, h, P, R, H in pieces:
        D = plus(times([-x for x in V], R), times(P, [-x * unit for x in H]))
        for F in (D, R):
            K, _ = elevate(l, h, len(F) - 1)
            positive(act(clean(F)[0], K))


def endpoint(F, x):
    val = der = 0
    for s in reversed(F):
        der = der * x + val
        val = val * x + s
    return val, der


def tree(reader, l, h, items, depth=0):
    split, L, H = map(int, reader.readline().split())
    assert depth <= 27 and split in (0, 1)
    if l < h:
        slope = Q(H - L, 1 << 44) / (h - l)
        intercept = Q(L, 1 << 44) - slope * l
    else:
        slope = 0
        intercept = Q(min(H, L), 1 << 44)
    for p, q, U, V in items:
        # U is the numerator of the price, V its positive denominator.
        F = plus(times(V, [intercept, slope]), [-x for x in U])
        a = max(l, p)
        b = min(h, q)
        assert a <= b and len(F) <= 4
        x, y = endpoint(F, a)
        z, w = endpoint(F, b)
        assert min(x, z, 3 * x + (b - a) * y, 3 * z - (b - a) * w) >= 0
    if not split:
        return 1
    j = (l + h) / 2
    return (
        1
        + tree(reader, l, j, [w for w in items if w[0] <= j], depth + 1)
        + tree(reader, j, h, [w for w in items if w[1] >= j], depth + 1)
    )


def main(path, inputs):
    data = json.loads(Path(path).read_text())
    T, pairs, unit = raw(data)
    leg = data["leg"]
    a = 1 - (4 + Q(leg, 1000)) / 8
    c = 1 - 2 / (4 + Q(leg, 1000))
    limits = [(-Q(1), a), (a, c)]
    n = data["N"]
    with open(inputs) as f:
        d, x, y, u, v = map(int, f.readline().split())
        assert d == 13 and a == Q(x, y) and c == Q(u, v)
        for i in range(2):
            h = list(pieces(a, c, data, i))
            diagonal(h, pairs[i], unit)
            A, M = elevate(*limits[i], 2 * d)
            expected = [ceil(t * (1 << 44), M * unit) for t in act(pairs[i], A)]
            for j in range(2):
                assert list(map(int, f.readline().split())) == expected
                rows = int(f.readline())
                T0 = [
                    (x, y, times(plus(P, [-(n - 2) * j * k for k in R]), H), R)
                    for x, y, P, R, H in h
                ]
                assert tree(f, *limits[i], T0) == rows
                print("flag", i, "price", j, "lines", rows, flush=True)
        for i in range(4):
            flags = [0] * (3 - i) + [1] * i
            expect = cube(T, unit, d, flags, limits)
            assert list(map(int, f.readline().split())) == expect
            print("triple", i, "agrees", len(expect), flush=True)
        assert not f.read().strip()
    print("MATCH")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(*sys.argv[1:])
