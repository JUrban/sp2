"""Exact input for the four sectors, using integer polynomials and Bernstein conversion."""

import hashlib
import json
import lzma
from fractions import Fraction as Q
from math import comb, factorial, gcd, lcm, prod
import sys
from pathlib import Path
from functools import lru_cache


def require(ok):
    if not ok:
        raise ArithmeticError("invalid input")


def positive(matrix):
    while matrix:
        pivot = matrix[-1][-1]
        require(pivot > 0)
        if len(matrix) == 1:
            return
        tail = matrix[-1][:-1]
        matrix = [[pivot * x - u * v for x, v in zip(row, tail)] for row, u in zip(matrix, tail)]
        factor = gcd(*(x for row in matrix for x in row))
        require(factor > 0)
        matrix = [[x // factor for x in row] for row in matrix]


def poly(n, k):
    t = []
    for j in range(k // 2 + 1):
        a = (-1) ** j * factorial(k) * prod(n - 2 + 2 * r for r in range(k - j))
        b = factorial(j) * factorial(k - 2 * j) * 2**j * prod(range(n - 2, n - 2 + k))
        t.append(Q(a, b))
    require(sum(t) == 1)
    return t


def expand(mat, slope, side):
    # Multiply the row features by 2^36 * denominator(slope)^2.
    a, b = slope.numerator, slope.denominator
    mult = (1 << 36) * b * b
    z = [[mult * x for x in row] for row in mat[:-2]]
    while len(z) < 3:
        z.append([0] * len(mat[0]))
    if side:
        # Ordinary powers are frozen at 1/2 on the upper interval.
        z = [[sum(x >> j for j, x in enumerate(col)) for col in zip(*z)]] + [
            [0] * len(mat[0]) for _ in range(2)
        ]
        for i, k in enumerate((-2 * a * b, 4 * a * b)):
            z[i] = [x + (k << 34) * y for x, y in zip(z[i], mat[-2])]
        for i, k in enumerate((a * a, -4 * a * a, 4 * a * a)):
            z[i] = [x + (k << 34) * y for x, y in zip(z[i], mat[-1])]
    return z


def square(z):
    out = [[0] * (len(z[0]) + 2) for _ in range(len(z) + 2)]
    for i, row in enumerate(z):
        for j, v in enumerate(row):
            out[i][j] += v
            out[i + 2][j] -= v
            out[i][j + 2] -= v
            out[i + 2][j + 2] += v
    return out


def powers(data):
    require(data["bits"] == 232 and data["price_bits"] == 42)
    m = data["N"] - 1
    require(type(m) is int and 3 <= m <= 9999)
    b = data["b"]
    require(len(b) == 72 and all(type(t) is int and t >= 0 for t in b))
    require(len(data["Y"]) == 37)
    h = Q(*data["h"])
    require(0 < h <= Q(4, 15))
    sl = 8 / h
    mul = (1 << 36) * sl.denominator**2
    P = [poly(15, j) for j in range(37)]
    B = [poly(16, j) for j in range(73)]
    S = lcm(*(c.denominator for p in P + B for c in p))
    R = 1 << 232
    G = S * mul * mul
    edge = [0] * 79
    edge[0] = G * (sum(b) + m * (R >> 30))
    for k, v in enumerate(b, 1):
        for j, z in enumerate(B[k]):
            edge[k - 2 * j] += m * v * int(G * z)
    # Tables W(t;u,v), one for each pair of input feature intervals on u and v.
    W = {
        key: [[[0] * 40 for _ in range(40)] for _ in range(40)] for key in [(0, 0), (0, 1), (1, 1)]
    }
    D = [[0] * 77 for _ in range(2)]
    for k, tri in enumerate(data["Y"]):
        width = 39 - k
        require([len(row) for row in tri] == list(range(width, 0, -1)))
        mat = [[0] * width for _ in range(width)]
        for i, row in enumerate(tri):
            for j, v in enumerate(row, i):
                require(type(v) is int)
                mat[i][j] = mat[j][i] = v
        positive(mat)
        for (u, v), T in W.items():
            f = expand(list(zip(*expand(mat, sl, v))), sl, u)
            if u == v:
                base = [0] * (2 * len(f) - 1)
                for i, row in enumerate(f):
                    for j, e in enumerate(row):
                        base[i + j] += e
                for l in range(k + 1):
                    coeff = (-1) ** l * comb(k, l) * S
                    for i, e in enumerate(base):
                        D[u][i + 2 * l] += coeff * e
            # R^(2j) * (t-uv)^(k-2j)
            for j, z in enumerate(P[k]):
                if j:
                    f = square(f)
                p = k - 2 * j
                for power in range(p + 1):
                    shift = p - power
                    coeff = (-1) ** shift * comb(p, power) * int(z * S)
                    plane = T[power]
                    for i, row in enumerate(f, shift):
                        line = plane[i]
                        for r, e in enumerate(row, shift):
                            line[r] += coeff * e
    # edge includes B(1), m*B, and the strict margin. Add D*(1-beta).
    edges = [edge.copy(), edge.copy()]
    for k in range(77):
        edges[0][k] += D[0][k]
        edges[1][k] += D[1][k] * (1 + sl / 2)
        edges[1][k + 1] -= D[1][k] * sl
    a = 2 * sl.denominator
    require(all(x == 0 for x in edges[0][73:]))
    E = [[int(x * a) for x in row] for row in edges]
    return W, E, 3 * m * G * R, a


@lru_cache(None)
def convert(d, l, r):
    # Bernstein ordinates of 1,t,...,t^d on [l,r].
    v = lcm(l.denominator, r.denominator)
    a = int(l * v)
    z = int((r - l) * v)
    B = [comb(d, j) for j in range(d + 1)]
    m = lcm(*B)
    powers = [
        [comb(i, k) * a ** (i - k) * z**k * v ** (d - i) * (m // B[k]) for k in range(i + 1)]
        for i in range(d + 1)
    ]
    T = [
        [sum(c * comb(j, k) for k, c in enumerate(w[: j + 1])) for w in powers]
        for j in range(d + 1)
    ]
    require(
        all(Q(T[0][j], m * v**d) == l**j and Q(T[-1][j], m * v**d) == r**j for j in range(d + 1))
    )
    return T, m * v**d


def write(data, target, zone, polys):
    W, E, den, dm = polys
    c = 1 - 2 / (4 + Q(*data["h"]))
    unit = c.denominator
    while unit <= 2**28:
        unit *= 2
    require(unit % 2**21 == 0 and int(c * unit) % 2**20 == 0)
    d = 39 if zone else 36
    sides = [0] * (3 - zone) + [1] * zone
    iv = [(Q(-1), Q(1, 2)), (Q(1, 2), c)]

    def val(t, u, v):
        x, y, z = sides
        return W[y, z][t][u][v] + W[x, z][u][t][v] + W[x, y][v][t][u]

    w = d + 1
    s = [(data["N"] - 2) * val(i, j, k) for i in range(w) for j in range(w) for k in range(w)]
    out = []
    for stride, side in zip((w * w, w, 1), sides):
        T, m = convert(d, *iv[side])
        span = w * stride
        for start in range(0, len(s), span):
            for j in range(start, start + stride):
                a = s[j : j + span : stride]
                s[j : j + span : stride] = [sum(x * y for x, y in zip(row, a)) for row in T]
        out.append(m)
    td = den * prod(out)
    with open(target, "w") as stream:
        print(zone, unit, int(c * unit), d, file=stream)
        print(*[-((-x << 42) // td) for x in s], file=stream)
        for side in sides:
            T, m = convert(2 * d, *iv[side])
            print(
                *[
                    -((-sum(x * y for x, y in zip(row, E[side])) << 42) // (den * dm * m))
                    for row in T
                ],
                file=stream,
            )
        print(data["N"] - 2, len(data["tilt"]), file=stream)
        for row in data["tilt"]:
            require(len(row) == 5 and all(type(x) is int for x in row))
            print(*row, file=stream)
    print("sector", zone, "interval", c, "grid unit", unit, "written", flush=True)


if __name__ == "__main__":
    raw = lzma.decompress(Path(sys.argv[1]).read_bytes())
    print("uncompressed sha256", hashlib.sha256(raw).hexdigest(), flush=True)
    data = json.loads(raw)
    polys = powers(data)
    print(
        "N",
        data["N"],
        "h",
        data["h"],
        "37 matrices positive, 72 nonnegative pair coefficients",
        flush=True,
    )
    for sector in range(4):
        write(data, sys.argv[2] + str(sector), sector, polys)
