"""Finite data for the projection obstruction. Pure Python 3.10+."""

from itertools import combinations, product
from math import comb

X = tuple(range(16))
perm = (0, 1, 9, 14, 13, 11, 7, 6, 15, 2, 12, 5, 10, 4, 3, 8)
assert sorted(perm) == list(X)


def rank(columns):
    rows = {}
    for c in columns:
        while c:
            key = c.bit_length()
            if key not in rows:
                rows[key] = c
                break
            c ^= rows[key]
    return len(rows)


def affine(labels):
    return {
        sum(1 << i for i in X if ((labels[i] & a).bit_count() + b) % 2) for a in X for b in (0, 1)
    }


A, B = affine(X), affine(perm)
assert len(A) == len(B) == 32 and A & B == {0, 65535}
assert min(len({perm[i] ^ perm[i ^ d] for i in X}) for d in X[1:]) == 7
print("Common affine words", sorted(A & B))
overlap = max((a & b).bit_count() for a in A if a.bit_count() == 8 for b in B if b.bit_count() == 8)
assert overlap == 6
print("Largest hyperplane intersection", overlap)


def planes(labels):
    return {
        t
        for t in combinations(X, 4)
        if labels[t[0]] ^ labels[t[1]] ^ labels[t[2]] ^ labels[t[3]] == 0
    }


U, V = planes(X), planes(perm)
assert len(U) == len(V) == 140 and len(U & V) == 5
print("Common planes", sorted(U & V))
assert all(0 in t for t in U & V)
for family in (U, V):
    assert rank(sum(1 << j for j in c) for c in family) == 11
    for s in range(1, 4):
        assert {sum(set(t) <= set(c) for c in family) for t in combinations(X, s)} == {
            (35, 7, 1)[s - 1]
        }

G = tuple(256 + 16 * i + perm[i] for i in X)
q = [min(rank(t) for t in combinations(G, j)) for j in range(17)]
print("Minimum joint ranks", q)
assert q == [0, 1, 2, 3, 3, 4, 5, 5, 6, 7, 7, 8, 8, 9, 9, 9, 9]
assert sum(comb(16, i) for i in range(17)) == 65536


def bounds(r, s, odd):
    d = []
    b = 1
    for j in range(1, 9):
        n = next(
            n
            for n in range(1, 17)
            if j <= n + min(odd - 1, r - 1 - (n - 1).bit_length(), r + s - odd - q[n])
        )
        d.append(n)
        b = (n * b + j - 1) // j
    return d, b


for r, s, odd in ((0, 5, 0), (1, 1, 0), (1, 1, 1), (1, 2, 0), (1, 2, 1), (1, 5, 0), (1, 5, 1)):
    print("r s p", r, s, odd, *bounds(r, s, odd))


def forest(r, s):
    # Check the elementary product estimate for component ranks and coranks.
    if min(r, s) == 1:
        return 1 + r * s
    return min(
        [1 + r * s] + [(1 + a * b) * forest(r - a, s - b) for a in range(1, r) for b in range(1, s)]
    )


assert all(forest(r, s) >= max(1 + r, r * s) for r in range(4, 9) for s in range(1, 9))


def binary_bound(r, s, odd):
    if r <= 1:
        return bounds(r, s, odd)[1]
    if r == 4 and s >= 5 or r == 5:
        return 1
    # Number of singleton words and total support.
    zmax = 0 if not odd else min(6, 1 << (r - 1))
    nmin = bounds(r, s, odd)[0][-1]
    low = 10**9
    for z in range(zmax + 1):
        for n in range(nmin, 17):
            if z < 8 and n == 8:
                continue
            u, v = 8 - z, n - 8
            f = max(u + 1, u * v if u >= 4 else 0)
            if (r, s, n, z) == (2, 2, 12, 0):
                f = max(f, 40)
            if (r, s, n, z) == (3, 3, 10, 4):
                f = max(f, 9)
            low = min(low, f)
    return low


for r in range(6):
    for s in range(r, 6):
        if not s:
            continue
        b = min(binary_bound(r, s, p) for p in range(1 + min(r, 1)))
        assert b * (2**r + 2**s) ** 2 >= 48**2
        print("r s b", r, s, b)
        for p in (0, 1):
            if r < p or s > 4 + p or r + s < 1 + p:
                continue
            u = 8 - (min(6, 1 << (r - 1)) if p and r <= 4 else (8 if p else 0))
            extra = 8 * u if u >= 4 else 9
            b0 = max(9, extra, bounds(r, s, p)[1])
            w16 = 16 * (2**r + 2**s) - 2 ** (r + s - p)
            assert b0 * w16**2 >= (48 * 16) ** 2
assert (
    min(
        (2 ** rank(16 + i for i in t) + 2 ** rank(16 + perm[i] for i in t))
        for t in combinations(X, 8)
    )
    == 48
)

# Contact moments with integer coordinates twice their physical value.
for l in (1, 2, 3):
    for a in range(1, l + 1):
        total = 2048 + 16 * (35, 7, 1)[a - 1] * 4**l + (2 * 16**l if a == 1 else 0)
        # Diagonal and mixed monomials of a uniform radius-four sphere in R^16.
        expected = 4320 * 16**l
        for j in range(1, l - a + 1):
            expected *= 2 * j + 1
        for j in range(l):
            total *= 16 + 2 * j
        assert total == expected
from fractions import Fraction as F

# Absolute error bounds in the rounded-star proof.
eps, d = F(1, 10**7), F(52, 10000)
assert 4320 * 12 * eps < d
assert 8 * d < 1 and (4 + 32 * d) * 32 * d < 1 and 66 * d < F(1, 2)
assert (F(1, 2)) ** 2 < 1 - 128 * d and 1 + 128 * d < F(13, 10) ** 2
assert 2 * eps < F(1, 2) and (F(13, 10) + 2 * eps) ** 2 < 2

# Independent joint rank check. Enumerate the dual code first and
# count all words vanishing on each given coordinate set by a subset sum.
count = [0] * 65536
for a in A:
    for b in B:
        count[a ^ b] = 1
assert sum(count) == 512
for i in X:
    for word in range(65536):
        if word >> i & 1:
            count[word] += count[word ^ (1 << i)]
for n in range(17):
    assert max(count[x ^ 65535] for x in range(65536) if x.bit_count() == n) == 1 << (9 - q[n])
print("PASS")
