"""Small exact checks for the rank bound and its examples. Standard library only."""

from fractions import Fraction as Q
from itertools import product


def rank(a):
    rows = {}
    for x in a:
        while x:
            k = x.bit_length()
            if k not in rows:
                rows[k] = x
                break
            x ^= rows[k]
    return len(rows)


def labels(r, kind):
    # Its first 2r bits are coordinates; the top bit is q.
    h = 1 << (2 * r)
    out = []
    for a in range(h):
        if kind == 2:
            out.extend((a, a + h))
            continue
        t = a >> r
        q = (a & t).bit_count() % 2
        if kind:
            q ^= (t ^ a) & 1
        out.append(a + h * q)
    return out


def pair(i, j, r):
    m = (1 << r) - 1
    return ((i ^ j) >> (2 * r)) ^ ((((i >> r) & j & m) ^ ((j >> r) & i & m)).bit_count() & 1)


def parameters(A, r):
    h = (1 << (2 * r)) - 1
    l = [rank((x ^ y) & h for y in A if pair(x, y, r)) for x in A]
    return l


def exhaustive(r, kind):
    L = labels(r, kind)
    h = (1 << (2 * r)) - 1
    count = 0
    best = 0
    m = 1 << (2 * r)
    limit = min(2**r, (Q(3, 2) ** r + (Q(3, 4) * r if kind < 2 else r + 1)) / (1 + (kind == 2)))
    best_a = []
    for mask in range(1, 1 << len(L)):
        if mask.bit_count() <= 2 * r:
            continue
        A = [x for i, x in enumerate(L) if (mask >> i) & 1]
        if rank((x ^ A[0]) & h for x in A[1:]) != 2 * r:
            continue
        count += 1
        l = parameters(A, r)
        value = sum(m >> k for k in l)
        if value > best:
            best = value
            best_a = A
    top = Q(best, m * (1 + (kind == 2)))
    assert top <= limit
    print(
        "r",
        r,
        ["split", "nonsplit", "two bits"][kind],
        "full affine subsets",
        count,
        "max",
        top,
        "bound",
        limit,
    )
    print("witness", best_a)


def lower(r):
    # Integer vector representatives with Gram blocks [2,1/2;1/2,2].
    h = 1 << r
    L = list(range(h)) + [h << j for j in range(r)]
    a = parameters(L, r)
    assert a == [j.bit_count() for j in range(h)] + [r] * r
    assert sum(Q(1, 2**x) for x in a) == Q(3, 2) ** r + Q(r, h)
    for u in range(h):
        y = [(u >> i) & 1 for i in range(r)]
        if sum(y) % 2 == 0:
            y = [3 * x for x in y]
        for j in range(r):
            sq = 2 * sum(x * x for x in y) + 2 - y[j]
            assert sq % 2 == ((u >> j) & 1)
            assert sq % 4 != 1


def table():
    for r in range(9):
        lower(r)
        for two in [False, True]:
            if two and r == 8:
                continue
            u = min(2**r, (Q(3, 2) ** r + (r + 1 if two else Q(3, 4) * r)) / (1 + two))
            d2 = (16 * Q(u) / 2**r) ** 2
            print(
                "rank",
                2 * r,
                "bits",
                int(two) + 1,
                "factor",
                u,
                "D^2 sufficient",
                -(-d2.numerator // d2.denominator),
            )


if __name__ == "__main__":
    assert __debug__
    for r, kind in [(1, 0), (1, 1), (1, 2), (2, 0), (2, 1)]:
        exhaustive(r, kind)
    table()
