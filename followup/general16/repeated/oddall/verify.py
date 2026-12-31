"""Independent test of possible occupancy in lattice units and root determinants."""

from fractions import Fraction as R
from math import isqrt, ceil
from collections import defaultdict


def lower(v):
    return R(isqrt(10**14 * v), 10**7)


def tests(j):
    # The variables are now lattice mass u = 256 times occupied fraction,
    # and residual odd order h = j / D.  Use boxes of width at most 1/128
    # in u; the lower end goes into the exterior bound, upper into total.
    for h in range(1, j + 1, 2):
        if j % h:
            continue
        d = j // h
        rank = 16 - 2 * (((d & (-d)).bit_length() - 1) // 2)
        y0 = R(3 * 256, 2 ** (rank // 2)) * lower(h) + R(3 * 256, 2 ** (rank // 2) * 10**7)
        y1 = R(3 * 256 * 256, 2**rank) * lower(h) + R(3 * 256 * 256, 2**rank * 10**7)
        target = lower(j) * R(4095, 256)

        def cap(k):
            m = k
            while m * m * j < 256:
                m += k
            return R(256, m)

        max_x = cap(1)
        max_good = max(cap(k) for k in range(3, 25, 2))
        if max_x + y0 <= target:
            continue
        # Smallest k achieving cap is <=17 as m<=16; larger k cannot help.
        n = 128
        bottom = int((target - y0) * n)
        for t in range(bottom, ceil(max_x * n) + 1):
            lo, hi = R(t, n), min(max_x, R(t + 1, n))
            if lo > hi or hi + y0 <= target:
                continue
            if (lo - max_good) * (target - hi) <= y1:
                yield h, lo
                break


def possible(b):
    # Component data by minimum vacancy multiplier instead of by family.
    row = {
        2: [(1, 2, 2)],
        3: [(2, 6, 3)],
        4: [(3, 12, 4), (4, 24, 4)],
        5: [(4, 20, 5)],
        6: [(5, 30, 6), (5, 40, 4), (6, 60, 4)],
        7: [(6, 42, 7), (6, 72, 3), (7, 84, 4)],
        8: [(7, 56, 8), (8, 112, 4)],
    }
    assert b <= 8
    groups = [{(0, 1)}] + [set() for i in range(16)]
    for v in range(2, b + 1):
        for s, r, g in row[v]:
            for i in range(s, 17):
                groups[i].update((t + r, d * g) for t, d in groups[i - s])
    return groups


def main():
    survived = set()
    before = defaultdict(set)
    for j in range(1, 400):
        if j % 4 not in (0, 1):
            continue
        if j in [1, 4, 16, 64, 256]:
            survived.add(j)
            continue
        t = min(tests(j), key=lambda row: row[1], default=None)
        if not t:
            continue
        b = int(256 / t[1])
        before[b].add(j)
        for dim, pairs in enumerate(possible(b)):
            for count, det in pairs:
                if (32 + count) ** 2 * j < 255 * 1024:
                    continue
                if dim < 16 or j * isqrt(det // j) ** 2 == det:
                    survived.add(j)
    for b in sorted(before):
        print("budget", b, sorted(before[b]))
    print("asserted grid cases", sorted(survived))
    assert len(survived) == 5


if __name__ == "__main__":
    main()
