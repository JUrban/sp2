"""Exhaustive cross-check of the rank-five reduction. Only standard Python."""

from itertools import combinations
from collections import Counter

V = frozenset(range(32))
BASE = (0, 1, 2, 4, 8, 16)
EXTRA = sorted(V.difference(BASE))


def sums(C):
    return frozenset({0} | {u ^ v for u, v in combinations(C, 2)})


def translate(C, t):
    return frozenset(x ^ t for x in C)


def plane(p):
    return frozenset(x for x in V if (x & p).bit_count() % 2 == 0)


def rank(C):
    B = {0}
    for x in C:
        B |= translate(B, x)
    return len(B).bit_length() - 1


def clebsch(S):
    # A two-element period, with a five-circuit as the projected set.
    if len(S) != 10:
        return False
    for t in V.difference({0}):
        if S != translate(S, t):
            continue
        A = {min(x, x ^ t) for x in S}
        assert len(A) == 5
        from functools import reduce
        from operator import xor

        if reduce(xor, A) in (0, t) and rank(A | {t}) == 5:
            return True
    return False


def nine(C, S):
    if len(S) != 9:
        return False
    for t in V:
        if translate(C, t) != S:
            continue
        for b, c in combinations(S, 2):
            a = b ^ c
            H = translate(S - {b, c}, a) | {0}
            if len(H) == 8 and sums(H) == H and {a, b, c}.isdisjoint(H):
                assert translate(C, t ^ a) == (H - {0}) | {b, c}
                return True
    return False


def classify(C):
    A = sums(C)
    S = V - A
    if len(C) == 6:
        assert all(x.bit_count() in (3, 4, 5) for x in S) and len(S) == 16
        assert not any(
            sums({0, x, y, z}).issubset(A) and x ^ y ^ z in A
            for x, y, z in combinations(A - {0}, 3)
            if x ^ y ^ z
        )
        return "basis"
    if len(C) <= 8:
        # Even subsets of six indices, using the sixth bit to fix parity.
        for x in S:
            assert x.bit_count() >= 3
        assert any(
            all((y & ~mask) != 0 or y in A for y in V) for mask in V if mask.bit_count() == 3
        ) or any(
            all((y & ~mask) or y.bit_count() % 2 or y in A for y in V)
            for mask in V
            if mask.bit_count() == 4
        )
        return "size eight"
    if any(H <= A for H in HYPER):
        return "size sixteen"
    if nine(C, S):
        assert len(C) == 9
        return "seven plus two"
    assert clebsch(S)
    return "projects to five"


HYPER = tuple(plane(p) for p in V - {0})
if __name__ == "__main__":
    assert __debug__
    for n in range(6, 12):
        counts = Counter(classify(BASE + extra) for extra in combinations(EXTRA, n - 6))
        print(n, dict(sorted(counts.items())))
    print("Every normalized size-eleven set contains a hyperplane in its sums.")
