"""Tighten the determinant penalty for an integer squared distance subset."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import isqrt, prod

prices = (Q(1, 2), 1, 2, 4)
CONST = Q(79, 10)
MIN = Q(11)


def table(n, g):
    m = 1 + isqrt(255 // (4**g * n))
    special = (n in (17, 65) and g == 0) or (n == 2 and g == 1)
    best = 0
    for t in range(9):

        def B(j):
            if j > t:
                return 0
            c = (m - 1) // (2**j) + 1 + int(j == 0 and special)
            return Q(256, 2 ** (g + j)) * min(Q(3, 4) ** (t - j), Q(1, c))

        if g == 0 and t == 0:
            # r=s=0, no rejections
            if B(0) > best:
                best = B(0)
                where = (t, 0, 0)
            continue
        for u, v in combinations_with_replacement(prices, 2):
            D = Q(3 + min(g, 1), 8) / u + Q(t, 4) / v
            F = B(0)
            if u < 4:
                F = min(F, max(4 * u, B(1) + 2 * u))
            if v < 4:
                F = min(F, max(4 * v, B(2) + 2 * (u + v)))
            if F + D > best:
                best = F + D
                where = (t, u, v)
    return best, where


def candidates():
    for n in range(2, 563):
        if n % 4 == 0:
            continue
        for g in range(int(n % 4 != 1), 3 if n == 2 else 2):
            top, where = table(n, g)
            assert top**2 * 257 <= n * 256**2
            if top**2 < MIN**2 * n:
                continue
            odd = n if n % 2 else n // 2
            for z in range(1, 1 + isqrt(odd), 2):
                if odd % (z * z):
                    continue
                u = odd // (z * z)
                # F<=top/sqrt n. Test (16-F)*F*sqrt(u) with safe rounding.
                upper = top * 10**10 / isqrt(n * 10**20)
                low = (16 - upper) * upper * isqrt(u * 10**20) / 10**10
                assert low > CONST
                yield low, n, g, u, top, where


def root_audit(n, b):
    # All components with permitted occupancy at the two exceptions.
    choices = [(j, j * (j + 1), j + 1) for j in range(1, b)]
    for h in range(4, b + 1):
        choices.append((h, 2 * h * (h - 1), 4))

    def systems(choices, rank=16):
        yield ()
        for i, t in enumerate(choices):
            if t[0] <= rank:
                for rest in systems(choices[i:], rank - t[0]):
                    yield (t,) + rest

    for row in systems(choices):
        rank = sum(j for j, r, d in row)
        roots = sum(r for j, r, d in row)
        if rank > 16 or (32 + roots) ** 2 * n < 255 * 1024:
            continue
        det = prod(d for j, r, d in row)
        assert rank == 16 and det % n != 0
        print("root case", n, rank, roots, det)


if __name__ == "__main__":
    root_audit(8, 6)
    root_audit(17, 4)
    root_audit(65, 2)
    assert 563 * MIN**2 > (256 + Q(19, 4)) ** 2
    checks = sorted(candidates())
    print(len(checks), "rows with a possible F at least 11 including odd squares")
    print("first rows by product times square root, units 1/10000")
    for low, n, g, u, top, where in checks[:10]:
        print(int(low * 10000), n, g, u, top, *where)
    print("all n > 1 give at most 256/sqrt(257)")
