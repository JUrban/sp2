"""All odd prime denominators. Rational checks, including the infinite tail."""

from fractions import Fraction as Q
from math import isqrt, ceil
from functools import lru_cache
from itertools import combinations_with_replacement
from collections import Counter

T = Q(15999, 1000)
lo = Q(23, 2)
hi = Q(159, 10)


@lru_cache(None)
def reciprocal_root(n):
    return Q(10**8, isqrt(n * 10**16))


@lru_cache(None)
def table(a, k, upgrade):
    best = 0
    for t in range(9):

        def B(j):
            if j > t:
                return 0
            c = ceil(Q(k, 1 << j)) + (j == 0 and upgrade)
            return Q(256, a * (1 << j)) * min(Q(3, 4) ** (t - j), Q(1, c))

        if a == 1 and t == 0:
            best = max(best, B(0))
            continue
        for u, v in combinations_with_replacement((Q(1, 2), 1, 2, 4), 2):
            R = Q(3 + (a > 1), 8) / u + Q(t, 4) / v
            A = B(0)
            if u < 4:
                A = min(A, max(4 * u, B(1) + 2 * u))
            if v < 4:
                A = min(A, max(4 * v, B(2) + 2 * (u + v)))
            best = max(best, A + R)
    return best


@lru_cache(None)
def cap(n, cut=False):
    # Scaled integer comparison at effective exponents g with a=2^g.
    assert n > 1 and n % 4
    best = Q(51, 4)
    for g in range(int(cut), 5):
        d = n * 4**g
        if d % 4 not in (0, 1):
            continue
        k = 1 + isqrt(255 // d)
        extra = d in (8, 17, 65) or 29 <= d <= 40
        best = max(best, table(1 << g, k, extra))
    return best * reciprocal_root(n)


def residual(n, p, h, u, F0, F1):
    """Keep the original incidence constant when testing a hyperplane."""
    A = 2 * reciprocal_root(n)
    R = Q(p - 1, p)
    C = Q(2, n) * ({1: 1, p: p, p * p: Q(p * (p + 1), p - 1)}[h])
    Z = cap(n * p * p)
    C0 = min(C, 6 * reciprocal_root(h) / u)
    if min((T - F) * (F - Z - A / 2) for F in (F0, F1)) > C0:
        return 0
    Z2 = cap(n * p**4)
    count = 0
    stack = [(F0, F1)]
    while stack:
        a, b = stack.pop()
        count += 1
        assert count < 1000
        D = T - b
        L = a - A / 2 - C0 / D
        if L > Z:
            continue
        if L > Z2 + A / (2 * p):
            rem = C / p / (L - Z2 - A / (2 * p))
            m = R * h * A
            j = 1
            while a - Z > A * R * (1 + (1 << (j - 1))) / 2:
                m /= 2
                j += 1
            if rem + m < D:
                continue
        mid = (a + b) / 2
        stack.extend([(a, mid), (mid, b)])
    return count


def general():
    assert (256 + Q(19, 4)) ** 2 < 563 * lo**2
    assert T - Q(4494, 1000) > lo
    assert cap(9, True) < lo
    primes = [p for p in range(3, 563, 2) if all(p % q for q in range(3, isqrt(p) + 1, 2))]
    c = Counter()
    for n in range(2, 563):
        if not n % 4 or cap(n) < lo:
            continue
        u0 = n // 2 if n % 2 == 0 else n
        # All p>=563 have h=1. Use the unreduced layer cap.
        A = 2 * reciprocal_root(n)
        Z = (256 + Q(19, 4)) * reciprocal_root(n) / 563
        C = Q(2, n)
        F1 = min(hi, cap(n))
        assert min((T - f) * (f - Z - A / 2) for f in (lo, F1)) > C
        c["tail"] += 1
        for p in primes:
            for h in (1, p, p * p):
                if u0 % h:
                    continue
                u = u0 // h
                F0 = T - Q(4494, 1000) * reciprocal_root(u)
                F1 = min(hi, cap(n, h == n == 9))
                if F1 <= F0:
                    continue
                count = residual(n, p, h, u, F0, F1)
                c["rows"] += 1
                if count:
                    print("n p h u boxes", n, p, h, u, count)
                    c["boxes"] += count
                    c["subdivided"] += 1
    print("first comparison", sorted(c.items()))


def grid():
    g = T - hi
    # Ternary directions and the E6 bound.
    assert 480 - 4 * 324 // 3 == 48 > 32 and 480 - 13 * 324 // 9 == 12
    assert Q(10, 82) < Q(1, 8)
    assert ceil(Q(32 + 480 - 270, 32)) == 8
    assert Q(32, 3) + Q(19, 12) == Q(49, 4)
    B2 = (Q(256, 3) + Q(19, 4)) / 9
    B3 = (128 + Q(19, 4)) / 27
    assert B2 < Q(10011, 1000) and B3 < Q(4917, 1000)
    # First incidence, tested at endpoints of each interval.
    assert min((f - Q(101, 10) - Q(1, 2)) * (T - f) for f in (lo, hi)) > Q(1, 2)
    for p, Z, Z2 in ((3, Q(49, 4), B2), (5, Q(56, 5), Q(1043, 100))):
        R = Q(p - 1, p)

        def L(a, b):
            return min(f - R / 2 - Q(1, 2) / (T - f) for f in (a, b))

        l = L(lo, 13)
        assert l > Q(109, 10)
        assert R + Q(1, 2 * p) / (l - Z2 - Q(1, 2 * p)) < T - 13
        assert L(13, Q(79, 5)) > Z
        l = L(Q(79, 5), hi)
        assert Q(79, 5) - Z > Q(9, 2) * R
        if p == 5:
            assert l > Q(1034, 100)
            Z2 = (192 + Q(19, 4)) / 25
            assert Z2 == Q(787, 100)
            assert R / 16 + Q(1, 10) / (Q(1034, 100) - Z2 - Q(1, 10)) < g
            continue
        assert l > Q(1051, 100) and R / 16 == Q(1, 24)
        T0 = Q(743, 100)
        assert Q(1051, 100) - Q(1, 6) - Q(1, 6) / (g - R / 16) > T0

        def rem(m):
            return Q(1, 18) / (m - Q(4917, 1000) - Q(1, 18))

        assert Q(1, 24) + Q(1, 32) + rem(T0) < g
        assert Q(79, 5) - 4 * Q(17, 9) > Q(824, 100)
        assert Q(10011, 1000) + 2 + 2 * Q(17, 9) < Q(79, 5)
        assert Q(1, 32) + R / 16 <= Q(5, 64)
        assert 2 * R / 32 + Q(1, 32) <= Q(5, 64)
        assert 3 * R / 32 + Q(1, 64) == Q(5, 64)
        assert Q(5, 64) + rem(Q(824, 100)) < g
    print("grid checks passed, exterior required above", g)


if __name__ == "__main__":
    general()
    grid()
