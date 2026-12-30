"""Integer checks for the ten complementary partitions and exceptional shortened code."""

from itertools import combinations, product
from functools import reduce
from operator import xor
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


# Twice the 10 lines in the 5-space of a centered six-set.
O = [tuple(1 if i in s else -1 for i in range(6)) for s in combinations(range(6), 3) if 0 in s]
edges = [
    (0, 1),
    (0, 5),
    (0, 7),
    (1, 6),
    (1, 8),
    (2, 3),
    (2, 7),
    (2, 8),
    (3, 5),
    (3, 6),
    (4, 6),
    (4, 7),
    (4, 9),
    (5, 9),
    (8, 9),
]
for i, p in enumerate(O):
    js = [j for j in range(10) if tuple(sorted((i, j))) in edges]
    assert len(js) == 3
    assert all(abs(dot(p, O[j])) == 2 for j in js)
    assert all(sum(dot(p, O[j]) * O[j][k] for j in js) == 2 * p[k] for k in range(6))
print("Cubic graph on ten lines checked")

# The shortened code for six points in an affine hyperplane.
# The exceptional coordinates are 0,1. Label the other eight by 0,...,7.
words = [
    w
    for w in product(range(2), repeat=10)
    if w[0] == w[1]
    and sum(w) % 2 == 0
    and reduce(xor, (j for j in range(8) if w[2 + j]), 0) == w[0]
]
assert len(words) == 32
V = [tuple((-1) ** x for x in w) for w in words]
for i in range(10):
    assert sum(v[i] for v in V) == 0
    for j in range(i):
        assert sum(v[i] * v[j] for v in V) == 32 * int(i == 1 and j == 0)
moves = {(4, 5, 6, 7): 4, (2, 3, 8, 9): 8, (0, 1, 6, 7): 4, (0, 1, 4, 5): 4}
assert all(tuple(int(j in s) for j in range(10)) in words for s in moves)
assert all(sum(c for s, c in moves.items() if j in s) == 8 for j in range(10))
print("Exceptional sign code and four moves checked")

# Every vector below is twice the centered common neighbor.
# Numerators use denominator 32.
Z = []
for i, p in enumerate(O):
    for eps, s in product([-1, 1], repeat=2):
        Z.append(tuple(eps * h for h in p) + tuple(2 * s * int(i == j) for j in range(10)))
Z.extend((0,) * 6 + v for v in V)
assert len(set(Z)) == 72 and all(dot(z, z) == 10 for z in Z)
assert all(sum(z[j] for z in Z) == 0 for j in range(16))


def weight(i, j):
    if i < 40 <= j:
        return 1
    if j < 40:
        h, k = i // 4, j // 4
        if (h, k) not in edges:
            return 0
        return 4 * (1 - Z[i][6 + h] * Z[j][6 + k] // 4) if (h, k) == (0, 1) else 4
    return moves.get(tuple(k for k in range(10) if Z[i][6 + k] != Z[j][6 + k]), 0)


L = [[0] * 16 for z in Z]
count = 0
for i, j in combinations(range(72), 2):
    a = dot(Z[i], Z[j])
    assert a <= 2
    if a == 2:
        t = weight(i, j)
        assert t >= 0
        count += t > 0
        for k in range(16):
            c = t * (Z[i][k] - Z[j][k])
            L[i][k] += c
            L[j][k] -= c
assert all(L[i][k] == 32 * Z[i][k] for i in range(72) for k in range(16))
print("Full equilibrium, exceptional case, positive edges", count)

# q=(1-x)(1-x+11/50 x^2+3/50 x(1-x)(6x-1)).
# The old q minus this q has strictly positive quadratic factor.
assert 7**2 < 4 * 3 * 18
alpha = Q(3, 1000)
margin = 560 * Q(103, 100) - 144 * Q(11, 100) * Q(320, 9)
assert margin == Q(68, 5)
print("Motion margin", margin)
# Signed transfer without further corrections.
# Signed change of six is 64/3 times the contact stretch.
# The angular derivative of L8 summed over ordered chords at one star is -32400/17280.
slope4 = Q(-32400, 17280) - 280 * 2 * alpha * (Q(103, 100) - 1)
bonus = Q(1, 10000)
gap4 = slope4 + 2 - bonus / 2
gap6 = alpha * 144 * Q(11, 100) - 72 * Q(75, 576000) - Q(256, 6**5) - bonus / 2
print("Four and six surpluses", gap4, gap6)
C = Q(24576, 5)
factor = 1 - (gap4 + gap6 * Q(320, 9)) * 2160 / C
print("Retained volume factor", factor)

# Coefficients in the squared distance d, from the factored L8.
from math import prod

roots = (16, 16, 12, 10, 8, 8, 6)


def Lprime(d):
    return sum(prod(d - r for j, r in enumerate(roots) if i != j) for i in range(7)) / Q(
        -128 * 576000
    )


assert Lprime(6) == Q(-75, 576000)
assert alpha == prod(4 - r for r in roots) / Q(-128 * 576000)
assert slope4 == -560 * alpha * Q(103, 100) + sum(
    Q(n * d, 4) * Lprime(d) for n, d in zip([1024, 1710, 1024, 280, 1], [6, 8, 10, 12, 16])
)
assert factor > Q(22, 25)
