"""Second check. Padded integer prices, independent maximization and fixed mesh."""

import runpy
from pathlib import Path
from math import isqrt, gcd
from fractions import Fraction as R
from itertools import combinations_with_replacement
from functools import cache

v = runpy.run_path(str(Path(__file__).resolve().parents[2] / "half" / "verify.py"))
s = v["scale"]
stages = [0] * 5
target = R(15999, 1000)


@cache
def inner(U, g):
    if not g and len(U) == 2:
        return U[0]
    best = 0
    for p in combinations_with_replacement((1, 2, 4, 8, 16, 32), len(U) - 1):
        a, b, d = U[0], 0, s * (1 + g) // (4 * p[0])
        for x, z in zip(p, U[1:]):
            b += x * s // 2
            d += s // (2 * x)
            if x < 32:
                a = min(a, max(x * s, z + b))
        best = max(best, a + d)
        stages[0] += 1
    return best


@cache
def upper(n, aniso):
    assert n > 2 and n % 4
    first = n % 4 == 1 and not aniso
    c = s if n % 2 else 2 * s
    if n > 768:
        return divide((256 if first else 128) + 5 + 5 * c // s, n)
    # g>=7
    z = 7 * s + 5 * c
    for g in range(0 if first else 1, 7):
        for r in range(9):
            for t in range(9):
                U = v["table"](n, r, g, t)
                add = c * (2 + r) // 2
                if U[0] + s * (2 + t) // 2 + add <= z:
                    continue
                b = inner(tuple(U), int(g > 0))
                if r:
                    y = min(b + add, max(b + add - 3 * c // 8, (r + 1) * c + add))
                else:
                    b = max(b, c)
                    y = b - (-c * c // b)
                z = max(z, y)
    return divide(R(z, s), n)


def divide(x, n):
    return x * R(s, isqrt(s * s * n))


def numerical(n, h):
    t = n == h == 9
    f = lambda i: upper(n * i * i, t)
    w = n if n % 2 else n // 2
    a = target - divide(7 if n % 2 else R(15, 2), w // h)
    b = f(1)
    if a > b:
        return
    assert b < target
    stages[1] += 1
    universal = divide(6, h) / (w // h)

    def reject(z, m, x=a, y=b):
        return all((d - z) * (target - d) > m for d in (x, y))

    assert reject(0, universal)
    assert reject(divide(271, 63**2 * n), universal)
    for k in range(3, 63, 2):
        stages[2] += 1
        W = f(k)
        if reject(W, universal):
            continue
        d = h
        while gcd(d, k) > 1:
            d //= gcd(d, k)
        hp = h // d
        L = divide(6, hp) * hp / w
        Rk = R(k - 1, k)
        isp = not any(k % i == 0 for i in range(3, isqrt(k) + 1, 2))
        if isp:
            L = min(L, 2 * Rk * hp / w)
        if n == 5 and k in [3, 9]:
            L = min(L, R(16, 15))
            assert reject(W, L, R(27, 2))
            u = target - R(27, 2)
            v = a - L / u
            if k == 3:
                v -= universal / 3 / (u - divide(R(2, 3), 5))
            assert v > 8 > divide(266, 5 * 15**2)
            assert divide(R(8, 3), 5) + universal / (9 * (8 - divide(271, 5 * 27**2))) < u
            continue
        if reject(W, L):
            continue
        assert isp
        stages[3] += 1
        V = max(divide(271, n * (k * 31) ** 2), *(f(k * i) for i in range(3, 31, 2)))
        q = R(1 if n % 2 else 4, n)
        x = a
        while x < b:
            y = min(x + R(1, 500), b)
            stages[4] += 1
            floor = x - L / (target - y)
            if floor <= W:
                assert floor > V, (n, h, k, x, y, floor, V)
                delta = target - y - universal / (k * (floor - V))
                assert delta > 0
                assert (
                    delta > hp * (x - floor)
                    or delta**2 > hp**2 * q * Rk**2
                    or delta * (x - W) > hp * q * Rk**2
                ), (n, h, k, x, y)
            x = y


if __name__ == "__main__":
    # x=sin(theta), 2 sin(4theta)^2<=2
    M = 2**14
    for j in range((M + 2) // 3):
        assert 32 * (j + 1) * (M**2 - j * j) * (M**2 - 2 * j * j) ** 2 < 6 * M**7
    assert (target - R(15, 2)) ** 2 * 1101 > 271**2
    for n in range(3, 1101):
        if not n % 4:
            continue
        for h in range(1, n + 1, 2):
            if n % h:
                continue
            if any(h % (i**3) == 0 for i in range(3, isqrt(h) + 1, 2)):
                continue
            numerical(n, h)
    print("lists, rows, layers, prime cases, mesh cells", *stages)
