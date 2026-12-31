"""Separate fixed mesh verification of all nonunimodular comparisons.
This version uses rational upper bounds by integer square comparisons.
"""

from fractions import Fraction as R
from math import ceil
from functools import cache
from itertools import product

limit = R(15999, 1000)
grid = 200
unit = 10**6


def over(a, b):
    # Smallest k/unit at least sqrt(a/b).
    a *= unit**2
    i, j = 0, 1
    while j * j * b < a:
        j *= 2
    while j - i > 1:
        k = (i + j) // 2
        if k * k * b >= a:
            j = k
        else:
            i = k
    return R(j, unit)


@cache
def raw(a, k, l, m):
    ans = 0
    for t in range(9):

        def span(s, c):
            if t < s:
                return 0
            return R(256, a * 2**t) * min(R(3, 2) ** (t - s), R(2 ** (t - s), c))

        B0, B1, B2 = span(0, k), span(1, l), span(2, m)
        if t == 0 and a == 1:
            ans = max(ans, B0)
            continue
        for i, j in product((1, 2, 4, 8), repeat=2):
            if j < i:
                continue
            Rj = R(4 - (a == 1), 4 * i) + R(t, 2 * j)
            K = [B0]
            if i < 8:
                K.append(max(2 * i, B1 + i))
            if j < 8:
                K.append(max(2 * j, B2 + i + j))
            ans = max(ans, min(K) + Rj)
    return ans


@cache
def integer(n, cut=False):
    v = R(35, 4)  # powers >=64
    for a in (1, 2, 4, 8, 16, 32):
        d = n * a * a
        if d % 4 not in (0, 1) or (cut and a == 1):
            continue

        def k(j):
            return next(i for i in range(1, 17) if i * i * d * 4**j >= 256)

        v = max(v, raw(a, k(0) + (d in (8, 17, 29, 32, 33, 36, 37, 40, 65)), k(1), k(2)))
    return over(v.numerator**2, v.denominator**2 * n)


def test():
    total, cells, last = 0, 0, 0
    # Include odd composite "primes" and lower-rank cases harmlessly.
    for n in range(2, 563):
        if n % 4 == 0 or integer(n) <= R(23, 2):
            continue
        odd = n // 2 if n % 2 == 0 else n
        A = over(4, n)
        for p in range(3, 564, 2):
            tail = p == 563
            R0 = R(p - 1, p)
            for k in range(3):
                h = p**k
                if odd % h:
                    continue
                u = odd // h
                a = max(R(23, 2), limit - R(2247, 500) * over(1, u))
                b = min(R(159, 10), integer(n, h == n == 9))
                if b <= a:
                    continue
                total += 1
                c = [R(2, n), R(2 * p, n), R(2 * p * (p + 1), n * (p - 1))][k]
                r = min(c, over(36, h * u * u))
                Z = over(1043**2, 16 * p * p * n) if tail else integer(n * p * p)
                if (a - Z - A / 2) * (limit - b) > r:
                    continue
                assert not tail
                L2 = integer(n * p**4)
                for i in range(int(a * grid), ceil(b * grid)):
                    f = R(i, grid)
                    d = limit - R(i + 1, grid)
                    cells += 1
                    m = f - A / 2 - r / d
                    if m > Z:
                        continue
                    last += 1
                    # Reverse dimension inequality, searching a sufficiently small j.
                    assert m > L2 + A / (2 * p)
                    t = d - c / p / (m - L2 - A / (2 * p))
                    assert t > 0
                    found = False
                    for j in range(18):
                        if j and f - Z <= A * R0 * (1 + 2 ** (j - 1)) / 2:
                            break
                        if t > h * A * R0 / 2**j:
                            found = True
                            break
                    assert found, (n, p, h, f, m, t)
    print("parameter rows", total, "mesh cells", cells, "tested at second layer", last)


if __name__ == "__main__":
    test()
