"""Two elementary five-bit inequalities. Exhaustive integer checks."""

from itertools import permutations, combinations
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")

ALL = (1 << 32) - 1


def bits(m):
    while m:
        u = m & -m
        yield u.bit_length() - 1
        m ^= u


ok = [sum(1 << j for j in range(32) if (i ^ j).bit_count() >= 2) for i in range(32)]
third = [sum(1 << j for j in range(32) if (i ^ j).bit_count() == 3) for i in range(32)]


def next_level(prev):
    candidates = set()
    for c in prev:
        for i in bits(prev[c]):
            candidates.add(c | (1 << i))
    out = {}
    while candidates:
        c = min(candidates)
        S = list(bits(c))
        a = ALL
        for i in S:
            a &= ok[i]
        out[c] = a
        for p in permutations(range(5)):
            q = [sum(1 << p[j] for j in bits(x)) for x in S]
            for t in range(32):
                candidates.discard(sum(1 << (x ^ t) for x in q))
    return out


def violated(prefix):
    M = [[6 - 2 * (u ^ v).bit_count() for v in prefix] for u in prefix]
    a = [1] * len(prefix)
    for k in range(3):
        z = [sum(u * v for u, v in zip(row, a)) for row in M]
        if sum(u * (v - 16 * u) for u, v in zip(a, z)) > 0:
            return k
        a = [max(0, v) for v in z]
    raise ArithmeticError(prefix)


def check():
    prev = {0: ALL}
    counts = []
    steps = Counter()
    for k in range(1, 17):
        prev = next_level(prev)
        counts.append(len(prev))
        for code, r in prev.items():
            assert code.bit_count() == k
            for u in bits(r):
                q = (r & third[u]).bit_count()
                assert not q or k + q <= 11
            if k >= 3:
                for F in combinations(bits(r), 17 - k):
                    steps[violated(F)] += 1
    assert next_level(prev) == {}
    print("Nonempty code orbits", counts, sum(counts))
    print("Excluded prefixes by step", sorted(steps.items()), sum(steps.values()))
    print("PASS. Both cube bounds.")


if __name__ == "__main__":
    check()
