"""Odd denominators of squared distances under either band orientation.
Use Fraction throughout.  Computations are upper bounds for the mass convention
where the reference density has mass sixteen.
"""

from fractions import Fraction as Q
from functools import cache
from math import isqrt, ceil
from collections import Counter
from itertools import combinations_with_replacement

T = Q(15999, 1000)
lo, hi = Q(23, 2), Q(159, 10)
direct = Q(7, 5)
total = Q(1043, 4)
Y = (Q(1, 2), 1, 2, 4)


@cache
def inv(n):
    return Q(10**8, isqrt(n * 10**16))


@cache
def table(a, r, m):
    best = 0
    for t in range(9):

        def B(j):
            if t < j:
                return 0
            return Q(256, a * 2**j) * min(
                Q(3, 4) ** (t - j), Q(1, ceil(Q(r, 2**j)) + (m and j == 0))
            )

        B0, B1, B2 = map(B, range(3))
        if a == 1 and t == 0:
            best = max(best, B0)
            continue
        for x, y in combinations_with_replacement(Y, 2):
            val = B0
            if x < 4:
                val = min(val, max(4 * x, B1 + 2 * x))
            if y < 4:
                val = min(val, max(4 * y, B2 + 2 * x + 2 * y))
            best = max(best, Q(3 + (a > 1), 8) / x + Q(t, 4) / y + val)
    return best


@cache
def cap(n, cut=False):
    assert n > 1 and n % 4
    M = Q(51, 4)
    for i in range(int(cut), 5):
        d = n * 4**i
        if d % 4 not in (0, 1):
            continue
        m = d in (8, 12, 17, 65) or 29 <= d <= 40
        M = max(M, table(1 << i, 1 + isqrt(255 // d), m))
    return M * inv(n)


@cache
def upper2(n, k):
    # Proper intersections with a layer of index k have index kq, odd q >= 3.
    return max(total * inv(n) / (k * 25), *(cap(n * k * k * q * q) for q in range(3, 25, 2)))


def concave(a, b, u, v):
    # Eliminate a <= F <= b when (F-u)(T-F) <= v is necessary.
    return min((f - u) * (T - f) for f in (a, b)) > v


def layers(n, h, k, a, b):
    # Prime k, h odd, h0 the k-part of h.
    h0 = 1
    while h % (k * h0) == 0:
        h0 *= k
    assert h0 in (1, k, k * k)
    A = 2 * inv(n)
    R = Q(k - 1, k)
    W = cap(n * k * k)
    Z = upper2(n, k)
    c = min(direct * h0 * inv(h0), R * h0)
    cost = Q(2, n) * c
    factor = Q(2 * h, n * k) * inv(h)
    nodes = 0
    stack = [(a, b)]
    while stack:
        x, y = stack.pop()
        nodes += 1
        assert nodes < 10000, (n, h, k, x, y)
        d = T - y
        gap = A * R / 2 + cost / d
        f = x - gap
        if f > W:
            continue
        # The group of exterior points compatible throughout this layer
        # is controlled by maximality or the binary dimension difference.
        r = h0 * min(A * R, gap)
        j = 1
        while x - W > A * R * (1 + (1 << (j - 1))) / 2:
            r = min(r, h0 * A * R / 2**j)
            j += 1
        # Apply the nested estimate again on the layer.
        g = f - A / (2 * k)
        if g > Z:
            v = factor * max(3 / g, direct / (g - Z))
            if r + v < d:
                continue
        mid = (x + y) / 2
        stack.extend([(x, mid), (mid, y)])
    return nodes


def five(k, a, b):
    # n=h=5 and index 3 or 9. Coprimality with h removes all anisotropic
    # directions in a nonempty common section.
    A = 2 * inv(5)
    assert A < Q(895, 1000)
    r = Q(k - 1, k)
    c = r if k == 3 else Q(1)
    cost = Q(2, 5) * c
    F0 = Q(1345, 100)
    assert a < F0 < b and concave(F0, b, cap(5 * k * k) + A * r / 2, cost)
    d = T - F0
    assert lo - A * r / 2 - cost / d > Q(1094, 100)
    # First get an index-nine layer of mass above 10.3.
    if k == 3:
        # If H has index three, all other exterior points give at worst
        # a proper intersection of H, and at most AR mass can contain H.
        assert d - A * r > Q(195, 100)
        t = Q(1094, 100) - A / 6 - 3 * A / 3 / (d - A * r)
        assert t > Q(103, 10) > total * inv(5) / 15
    # For index nine all containing groups have mass at most 4*(2/3)*A.
    assert Q(2, 3) + Q(8, 9) < Q(8, 3)
    v = 3 * A / 9 / (Q(103, 10) - total * inv(5) / 27 - A / 18)
    assert Q(8, 3) * A + v < d


def det12():
    # Test the ADE root count used at determinant 12.
    assert 12 * (32 + 115) ** 2 < 255 * 32**2
    assert 128 % 12 and Q(12, 64) * 4 == Q(3, 4)

    def visit(a, r, p):
        if r >= 116:
            assert p.count(5) == 3
        for j in range(p[-1] if p else 0, 6):
            l, b = [(1, 2), (2, 6), (3, 12), (4, 20), (4, 24), (5, 40)][j]
            if l <= a:
                visit(a - l, r + b, p + [j])

    visit(16, 0, [])
    for odd in range(4):
        for doubles in range(4 - odd):
            if 0 < (odd + doubles) and (odd * 5 + 4 * doubles) % 8 == 0:
                assert (odd, doubles) == (0, 2)


def main():
    det12()
    assert (2 * direct - 1) ** 2 > 3
    assert total**2 < 563 * lo**2 and T - Q(4494, 1000) > lo
    c = Counter()
    for n in range(2, 563):
        if n % 4 == 0 or cap(n) < lo:
            continue
        w = n // 2 if n % 2 == 0 else n
        for h in range(1, w + 1, 2):
            if w % h or any(h % (i**3) == 0 for i in range(3, 9, 2)):
                continue
            u = w // h
            a = T - Q(4494, 1000) * inv(u)
            b = min(hi, cap(n, h == n == 9))
            if a >= b:
                continue
            c["intervals"] += 1
            base = Q(2 * h, n) * inv(h)
            # K empty and then arbitrary odd k >= 25.
            assert concave(a, b, inv(n), 3 * base)
            assert concave(a, b, (1 + total / 25) * inv(n), direct * base)
            for k in range(3, 25, 2):
                c["layers"] += 1
                if concave(a, b, cap(n * k * k) + inv(n) * Q(k - 1, k), direct * base):
                    continue
                c["remain"] += 1
                if n == h == 5 and k in (3, 9):
                    five(k, a, b)
                    print("index-nine argument", n, h, k)
                    continue
                assert k in (3, 5, 7)
                count = layers(n, h, k, a, b)
                c["nodes"] += count
                print("second comparison n,h,k,nodes", n, h, k, count)
    print(sorted(c.items()))


def grids():
    # 3 on one layer. At least one factor with 126 roots for the 270
    # product case. The largest proper product count is at most 336.
    p = [(0, 0), (156, 1), (114, 2), (162, 0), (168, 2)]
    for x, a in p:
        for y, b in p:
            assert x + y <= 336
            if (a + b) % 3 == 0:
                assert x + y in (0, 162, 270, 324)
                if x + y == 270:
                    assert max(240 - x, 240 - y) >= 126
    assert max(4 * i * (16 - i) + i * (i - 1) for i in range(17)) <= 336
    assert 480 - (2 * 324 + 2 * 336) // 3 > 32
    # Fifteen. Count the occupied cells by row and column.
    for mask in range(16):
        I = [(i, j) for i in range(2) for j in range(2) if mask >> (2 * i + j) & 1]
        if len(I) == 2 and all((1 - i, 1 - j) in I for i, j in I):
            # Opposite cells. No point and its negative in either by nonzero cross product.
            assert len(I) * Q(1, 2) == 1
            continue
        assert sum(Q(1, 2 ** (((1 - i, j) in I) + ((i, 1 - j) in I))) for i, j in I) <= Q(5, 4)
    assert 2 * 4 * Q(5, 4) + 2 + 4 == 16
    assert concave(lo, hi, Q(1, 2), Q(3, 2))  # K empty
    # k,Z,|E|/s. For primes >=7 use the limits R=1 and (1-1/k)/2=1/2.
    for k, Z, c in (
        (3, (256 * Q(10, 82) + Q(19, 4)) / 3, Q(2, 3)),
        (5, Q(56, 5), Q(4, 5)),
        (0, Q(101, 10), 1),
        (9, (Q(256, 3) + Q(19, 4)) / 9, 1),
        (15, Q(531, 60), Q(16, 15)),
        (21, Q(531, 84), direct),
    ):
        R = Q(k - 1, k) if k else Q(1)
        a = 13 if k in (3, 5) else lo
        assert concave(a, hi, Z + R / 2, Q(c, 2))
        if k in (3, 5):
            assert lo - R / 2 - Q(c, 2) / (T - 13) > Q(1096, 100)
            assert R + Q(3, 2 * k) / (Q(1096, 100) - Q(1043, 100) - Q(1, 2 * k)) < T - 13
        elif k != 0:
            assert Z <= Q(1043, 100)
    pivot = Q(78, 5)
    assert concave(lo, pivot, total / 25 + Q(1, 2), direct / 2)
    assert concave(pivot, hi, (192 + Q(19, 4)) / 25 + Q(1, 2), direct / 2)
    print("grid comparisons passed")


if __name__ == "__main__":
    main()
    grids()
