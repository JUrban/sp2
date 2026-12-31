"""Cross-checks for slice.tex. Run with assertions enabled, no add-on packages."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product

# Twice the Gram matrix at an unpaired triple.
cases = [
    (a, b, c)
    for a, b, c in product(range(4), repeat=3)
    if 2 * (a * a + b * b + c * c) + a * b * c == 32
]
assert cases == [(2, 2, 2)]
assert max(a + b + c for a, b, c in product([0, 1], repeat=3) if (a + b + c) % 2 == 0) == 2
for a in range(4, 33):
    assert 3 * a <= 4 * (a - 1)
assert Q(3, 2) * 8 + 16 <= 32
print("Dependent triples", cases)


# Verify the rejection bounds for discrete prices. Neither dimension of a
# binary span exceeds 16, so it suffices to take exponents through 15.
def price(universal):
    count = 0
    best = 0
    for m in range(7 - universal):
        for exps in combinations_with_replacement(range(-1, 16), m):
            # All sums below scaled by 2^20.
            unit = 1 << 20
            prices = [unit << x if x >= 0 else unit // 2 for x in exps]
            D = sum((unit >> 2) * unit // p for p in prices)
            if not universal and m:
                D += (unit >> 3) * unit // prices[0]
            count += 1
            if m >= 5 and 8 * unit + sum(prices[:5]) + D < 511 * (unit >> 5):
                continue
            best = max(best, D)
    print("Universal", bool(universal), "lists", count, "maximum upper estimate", Q(best, unit))
    return Q(best, unit)


e = Q(1, 32)
S = 16 - e
D = price(0)
D0 = price(1)
assert D == Q(19, 8) and D0 == Q(33, 16)
F = S - D
F0 = S - D0
assert F == Q(435, 32)


def incident(p, F):
    # From the half-space estimate after dropping all rejected sites.
    assert 1 - p > Q(3, 2) * p
    return ((1 - p) * F - 8) / (1 - p - Q(3, 2) * p)


def margin(P):
    return P - 3 * e - D


p = Q(3, 8)
assert incident(p, F) == Q(127, 16)
assert margin(p * incident(p, F)) > 0
assert margin(F / 4) > 0
assert margin(Q(15, 32) * (F - 8)) > 0
p = Q(1, 4)
slack = incident(p, F0) * p / 2 - e - Q(3, 8) * D0
assert slack == Q(1, 192)
assert Q(7, 16) * (F0 - 8) > 3 * e + D0
for h in (0, 128, 192, 224, 240, 256):
    assert 16 * (32 - h // 8) + Q(5, 4) * h == 512 - Q(3, 4) * h >= 512 * Q(5, 8)
print("Product case, slack from the two slice inequalities", slack)

# Enumerate every set of half coordinates for a regular site in the
# checkerboard case. A representative may be chosen at 1/2 there and
# zero elsewhere up to an integer shift, interchanging the two parities.
total = 0
for size in range(0, 17, 4):
    h = 4 * size * (16 - size)
    if h in (0, 192):
        continue
    for ix in combinations(range(16), size):
        v = [int(i in ix) for i in range(16)]
        assert 4 * sum(v[i] != v[j] for i, j in combinations(range(16), 2)) == 256
        # The character of the difference from an arbitrary half-integer
        # site on each coordinate unit. The integer part is immaterial.
        assert sum((1 - b) % 2 for b in v) * 2 == 16
        total += 1
    assert min(size, 16 - size) == 8
    for s in (size, 16 - size):
        rounded = [sum(bits) % 2 for bits in product(range(2), repeat=s)]
        assert [rounded.count(k) for k in (0, 1)] == [128, 128]
assert total == 12870
assert 1 / (4 * (F - 8)) < Q(1, 22)
assert 128 * Q(4, 3) / 512 == Q(1, 3)
assert 32 * Q(20, 3) + 16 * (Q(20, 3) - 4) == 256
tails = [8 + Q(20, 3) + Q(2, 3) * Q(7, 4) + Q(1, 22), 8 + 6 + Q(4, 3) + Q(1, 22)]
assert max(tails) < S
print("Checkerboard supports", total, "upper bounds", *tails)
