"""Independent check by subdivision. No convex endpoint argument is needed."""

from fractions import Fraction as Q
from math import isqrt, ceil
from functools import lru_cache
from itertools import product

T = Q(4095, 256)
minimum = Q(23, 2)
den = 10**6


def sqrtup(a):
    return Q(isqrt(a * den**2) + 1, den)


@lru_cache(None)
def score(g, counts):
    k0, k1, k2 = counts
    a = 1 << g
    best = 0
    for t in range(9):

        def span(j, k):
            if j > t:
                return 0
            return Q(256, a * 2**t) * min(Q(3, 2) ** (t - j), Q(2 ** (t - j), k))

        A, b, c = span(0, k0), span(1, k1), span(2, k2)
        if g == 0 and t == 0:
            best = max(best, A)
            continue
        for i, j in product((1, 2, 4, 8), repeat=2):
            if i > j:
                continue
            rejected = Q(4 - (g == 0), 4 * i) + Q(t, 2 * j)
            accepted = A
            if i < 8:
                accepted = min(accepted, max(b + i, 2 * i))
            if j < 8:
                accepted = min(accepted, max(c + i + j, 2 * j))
            best = max(best, accepted + rejected)
    return best


@lru_cache(None)
def cap(n):
    z = 10
    for g in range(6):
        d = n * 4**g
        if d % 4 not in (0, 1):
            continue

        def k(j):
            return next(m for m in range(1, 17) if m * m * d * 4**j >= 256)

        extra = d in (8, 17, 29, 32, 33, 36, 37, 40, 65)
        val = score(g, (k(0) + extra, k(1), k(2)))
        assert val <= 256 + Q(19, 4)
        z = max(z, val * sqrtup(n) / n)
    return z


def check(n, u, p):
    # F in [a,b], largest f in [l,h]. Use two upper bounds simultaneously.
    R = Q(p - 1, p) if p else 1
    L = sqrtup(2 * u) * R / u
    b = cap(n)
    h = min(cap(n * p * p), b) if p else 10
    stack = [(minimum, b, 0, h)]
    count = 0
    while stack:
        a, b, l, h = stack.pop()
        count += 1
        assert count < 100000
        l = max(l, a / p) if p else l
        h = min(b, h)
        if h < l or b < a:
            continue
        e = 6 / (u * a)
        if p:
            e = min(e, 6 / (u * p * l))
        d = min(L, b - l)
        if a > h:
            d = min(d, 2 * R * R / (u * (a - h)))
        if b + d + e < T:
            continue
        if b - a > h - l:
            m = (a + b) / 2
            stack.extend([(a, m, l, h), (m, b, l, h)])
        else:
            m = (l + h) / 2
            stack.extend([(a, b, l, m), (a, b, m, h)])
    return count


def main():
    # Compute independently of the list of six survivors.
    rows = 0
    costs = []
    for n in range(2, 563):
        if not n % 4 or cap(n) < minimum:
            continue
        u = n // 2 if not n % 2 else n
        for p in (0, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35):
            costs.append(check(n, u, p))
            rows += 1
    print(rows, "tests,", sum(costs), "boxes, largest tree", max(costs))
    # Three tied dimensions. d+1 is the affine function dimension,
    # h_i the dimension lost on removing column i.
    cases = 0
    for a in range(5, 17):
        for d in range(a - 4, 17):
            h = d - a + 5
            for i in range(h, d + 2):
                for j in range(i, d + 2):
                    for k in range(j, d + 2 - i - j):
                        N = d + 1 - i - j - k
                        sizes = [2 ** (N + x - 1) for x in (i, j, k)]
                        rest = 2 ** (N - 1) if N else 0
                        assert (sum(sizes) + 3 * rest) * 32 <= 3 * 2**a
                        cases += 1
    print(cases, "affine dimension triples")
    assert Q(33, 2) * 2 + Q(17, 2) < 3 * Q(149, 10)
    # Triangle examples. Test shifts on a basis without generating a cell.
    for p in (3, 5, 7, 11, 101):
        for a, b in product(range(-4, 5), repeat=2):
            for x, y in ((0, 0), (1, 0), (0, 1), (1, -1)):
                i, j = x + 4 * p * a, y + 4 * p * b
                diff = 4 * (i * i + j * j) + Q(i * j, p)
                assert (diff - 4 * (x * x + y * y) - Q(x * y, p)) % 4 == 0
                assert not diff or (diff >= 4 and (diff % 4 == 0 or diff % 4 >= 2))
    print("sample odd plane triangles passed")


if __name__ == "__main__":
    main()
