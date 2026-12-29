"""Independent exact construction of the coupled polynomial and price data.

No numerical libraries. With --compare, compare the checker inputs against
the vendored reader, entry for entry. Without it this imports no KR code.
"""

import argparse
from fractions import Fraction as Q
import hashlib
import json
import lzma
from math import comb, factorial, gcd, lcm, prod
from pathlib import Path


def require(test):
    if not test:
        raise ArithmeticError("check failed")


def positive(matrix):
    """Eliminate from the bottom. Reduce by a common divisor at each step."""
    while matrix:
        pivot = matrix[-1][-1]
        require(pivot > 0)
        if len(matrix) == 1:
            return
        tail = matrix[-1][:-1]
        matrix = [
            [pivot * x - last * y for x, y in zip(row, tail)] for last, row in zip(tail, matrix)
        ]
        factor = gcd(*(x for row in matrix for x in row))
        require(factor > 0)
        matrix = [[x // factor for x in row] for row in matrix]


def poly(n, k):
    """Explicit Gegenbauer formula, coefficient of X^(k-2i) first at i=0."""
    out = []
    for i in range(k // 2 + 1):
        a = prod(n - 2 + 2 * r for r in range(k - i))
        b = (-1) ** i * factorial(k) * a
        c = factorial(i) * factorial(k - 2 * i) * 2**i * prod(range(n - 2, n - 2 + k))
        out.append(Q(b, c))
    require(sum(out) == 1)
    return out


def times_r2(a):
    """Product with (1-u^2)(1-v^2)."""
    q = len(a)
    out = [[0] * (q + 2) for _ in range(q + 2)]
    for i, row in enumerate(a):
        for j, v in enumerate(row):
            out[i][j] += v
            out[i + 2][j] -= v
            out[i][j + 2] -= v
            out[i + 2][j + 2] += v
    return out


def powers(data):
    require(data["bits"] == 232 and data["n"] == 16 and data["local"] == [])
    d = len(data["Y"]) - 1
    m = data["N"] - 1
    require(10 <= d <= 52 and 3 <= data["N"] <= 10000 and type(m) is int)
    require(len(data["b"]) == 2 * d and all(type(t) is int and t >= 0 for t in data["b"]))
    P = [poly(15, k) for k in range(d + 1)]
    H = [poly(16, k) for k in range(2 * d + 1)]
    scale = lcm(*(x.denominator for p in P + H for x in p))
    R = 1 << data["bits"]
    W = [[[0] * (d + 1) for _ in range(d + 1)] for _ in range(d + 1)]
    E = [0] * (2 * d + 1)
    E[0] = (sum(data["b"]) + m * (R >> 30)) * scale
    for k, b in enumerate(data["b"], 1):
        for j, z in enumerate(H[k]):
            E[k - 2 * j] += m * b * int(scale * z)
    for k, top in enumerate(data["Y"]):
        width = d - k + 1
        require([len(row) for row in top] == list(range(width, 0, -1)))
        require(all(type(x) is int for row in top for x in row))
        a = [[0] * width for _ in range(width)]
        for i, row in enumerate(top):
            for j, v in enumerate(row, i):
                a[i][j] = a[j][i] = v
        positive(a)
        # Diagonal at (x,x,1) by multiplying Z_k(x,x) by (1-x^2)^k.
        for i, row in enumerate(a):
            for j, v in enumerate(row):
                for h in range(k + 1):
                    E[i + j + 2 * h] += (-1) ** h * comb(k, h) * scale * v
        # Expand (t-uv)^p explicitly after multiplying by R^(2h).
        for h, z in enumerate(P[k]):
            if h:
                a = times_r2(a)
            p = k - 2 * h
            for t in range(p + 1):
                shift = p - t
                factor = int(scale * z) * (-1) ** shift * comb(p, t)
                view = W[t]
                for i, row in enumerate(a, shift):
                    u = view[i]
                    for j, v in enumerate(row, shift):
                        u[j] += factor * v
    sym = [
        (m - 1) * (W[u][v][t] + W[v][t][u] + W[t][u][v])
        for u in range(d + 1)
        for v in range(d + 1)
        for t in range(d + 1)
    ]
    return sym, E, 3 * m * scale * R


def bernstein(d):
    """Substitute 3x/2-1 and elevate x^r to degree d."""
    den = (1 << d) * lcm(*(comb(d, r) for r in range(d + 1)))
    out = []
    for j in range(d + 1):
        row = []
        for i in range(d + 1):
            v = sum(
                (-1) ** (i - r) * comb(i, r) * 3**r * comb(j, r) * (den // (comb(d, r) << r))
                for r in range(1 + min(j, i))
            )
            row.append(v)
        out.append(row)
    return out, den


def construct(data):
    s, e, den = powers(data)
    d = len(data["Y"]) - 1
    T, c = bernstein(d)
    U, f = bernstein(2 * d)
    # Work in the three coordinates in turn. Each row has integer entries.
    for stride in [1, d + 1, (d + 1) ** 2]:
        span = (d + 1) * stride
        for start in range(0, len(s), span):
            for j in range(start, start + stride):
                a = s[j : j + span : stride]
                s[j : j + span : stride] = [sum(x * y for x, y in zip(row, a)) for row in T]
    e = [sum(x * y for x, y in zip(row, e)) for row in U]
    q = data["grid"]
    # The C++ price computation uses this fixed scale for every input.
    require(type(q) is int and q == 42)
    return ([-((-x << q) // (den * c**3)) for x in s], [-((-x << q) // (den * f)) for x in e])


def projected(e, i, limit):
    lo = Q(i - 1, 64)
    hi = Q(i + 1, 64)
    d2 = 1 / (2 * (1 - hi) * e**2)
    a2 = (1 - Q(1, e)) ** 2 / (2 * (1 + hi))
    M = Q(1, 2) - a2 + d2
    if M < 0:
        k = min(15, limit)
        while 1 - a2 + (k - 1) * M < 0:
            k -= 1
        require(1 <= k <= 15)
        return k
    L = 1 - Q(1, 2) / (1 + lo) - d2
    if L <= 0 or L * L <= 14 * M * M:
        return limit
    s = M / L
    p = (1 + s) / (1 + 14 * s)
    # Expand (x-s)(x+p)^2 by triangular elimination.
    f = [-s * p * p, p * p - 2 * s * p, 2 * p - s, Q(1)]
    f1 = sum(f)
    for k in (3, 2, 1):
        row = poly(14, k)
        w = f[k] / row[0]
        require(w >= 0)
        for j, z in enumerate(row):
            f[k - 2 * j] -= z * w
    require(f[0] > 0 and not any(f[1:]))
    return min(limit, f1 // f[0])


def slope(i):
    B = Q(129 + i, 128)
    k = max(j for j in range(17) if B * (j + 1) >= j)
    for e in range(1, 257):
        if k == 16:
            if (1 - Q(1, e)) ** 2 >= B:
                return e, k
        else:
            l = k + 1
            if (l - Q(1, e)) ** 2 > B * l * (l + 1):
                return e, k
    raise ArithmeticError("slope out of range")


def charges(data):
    prices = data["prices"]
    m = data["N"] - 2
    require(len(prices) == 436)
    require(all(type(x) is int and 0 <= x <= 2**40 and m * x <= 2**53 for x in prices))
    cap = [projected(e, i, m) for e in (16, 64, 256) for i in range(-30, 23)]
    extra = [v for i in range(-75, -3) for v in slope(i)]
    additional = prices[227:299] + extra + prices[299:] + [0]
    if "tilt" in data:
        rows = data["tilt"]
        require(type(rows) is list and 0 < len(rows) <= 1024)
        additional.append(len(rows))
        for mesh, i, a, b, p in rows:
            require(all(type(v) is int for v in (mesh, i, a, b, p)))
            require(mesh in (16, 64, 128) and -mesh <= i <= mesh // 2)
            require(1 <= abs(a) <= 96 and 1 <= abs(b) <= 96)
            require(0 < p <= 2**40 and m * p <= 2**53)
            additional.extend((mesh, i, a, b, p))
    return [m, 16] + prices[:227] + cap, additional


def compare(data, result):
    from kr.upper_bounds import __main__ as external

    w, u, bits, _ = external.coupled(16, data["N"], data)
    a, b, c = external.bisector_grid({**data, "prices": data["prices"][:227]}, bits, w, u)
    g = external.neighbors.corrections(data, None)
    if "tilt" in data:
        from tilt import extra_terms

        g = [*g, *extra_terms(data)]
    for name, i, j in zip(("tensor", "edge", "coarse", "additional"), result, (a, b, c, g)):
        require(i == list(j))
        print("All", len(i), name, "integers agree.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--compare", action="store_true")
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    raw = lzma.decompress(args.certificate.read_bytes())
    print("Uncompressed SHA-256", hashlib.sha256(raw).hexdigest())
    data = json.loads(raw)
    result = (*construct(data), *charges(data))
    require(max(abs(x) for r in result[:2] for x in r) < 2**114)
    print("Positive matrices, pair coefficients, prices and allowances checked.")
    if args.compare:
        compare(data, result)
    if args.write:
        with args.write.open("w") as stream:
            print(len(data["Y"]) - 1, file=stream)
            for block in result:
                print(*block, file=stream)
            print(0, file=stream)


if __name__ == "__main__":
    main()
