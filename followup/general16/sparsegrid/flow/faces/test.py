"""Counts for the parity, charge and exceptional contact conditions."""

from collections import Counter
from itertools import combinations, product
from functools import reduce
from operator import xor


def check(ok):
    if not ok:
        raise ArithmeticError("check failed")


def mask(S):
    return sum(1 << i for i in S)


def sigma(x):
    return reduce(xor, (i for i in range(16) if x >> i & 1), 0)


def affine(j, c, n=8):
    return mask(i for i in range(n) if ((i & j).bit_count() ^ c) & 1)


F = {affine(j, c) for j in range(8) for c in range(2)}
A = {affine(j, c, 16) for j in range(16) for c in range(2)}
U = [w for w in range(65536) if w.bit_count() % 2 == 0]
H = {w for w in U if sigma(w) == 0}
f = {w: mask(j for j in range(8) if ((w >> (2 * j)) & 3).bit_count() % 2) for w in U}
g = {w: mask(j for j in range(8) if w >> (2 * j) & 1) for w in U}
Z = {w for w in U if sigma(w) == 1 and f[w] in (0, 255)}
Q = {w: (f[w] & g[w]).bit_count() % 2 for w in H}
C = {w for w in H if f[w] in (0, 255)}
D = {w for w in H if (w & 65535).bit_count() in (6, 10)}
check(len(A) == 32 and A <= C and len(H) == 2048 and len(Z) == 256 and len(C) == 256)
check(len(C | D) == 1152 and not C & D)
check(D == {w for w in H if Q[w]})
check(Counter(f[w] for w in H) == {v: 128 for v in F})
check(Counter((f[w], Q[w]) for w in H - C) == {(v, b): 64 for v in F - {0, 255} for b in (0, 1)})
print("classes", len(H), "constant derivatives", len(C), "bent", len(D), "test parities", len(Z))

pairs = [mask(t) for t in combinations(range(16), 2) if reduce(xor, t) == 1]
sides = [mask(t) for t in combinations(range(16), 4) if reduce(xor, t) == 1]
check(len(pairs) == 8 and len(sides) == 112)
check(all(f[a].bit_count() == 4 for a in sides))
check(Counter(f[a] for a in sides) == {v: 8 for v in F - {0, 255}})
for b in H:
    ca = sum(b ^ h in Z for h in pairs)
    cb = sum(b ^ h in Z for h in sides)
    check((ca, cb) == ((8, 0) if b in C else (0, 16)))
    check(2 * ca + cb == 16)
print("weight sent per site", 16)

# Every complementary pair of displacements gives a transversal.
# Count the number of times a fixed pair of parity words is seen.
seen = Counter()
for z in Z:
    for s, t in combinations(sides, 2):
        if f[s] ^ f[t] != 255:
            continue
        u, v = sorted((z ^ s, z ^ t))
        seen[u, v] += 1
check(set(seen.values()) == {2})
for u, v in combinations(sorted(H - C), 2):
    if f[u] ^ f[v] != 255:
        continue
    check((u ^ v).bit_count() == 8)
    check(seen[u, v] == 2 * (Q[u] ^ Q[v]))
print("visible complementary pairs", len(seen), "multiplicity", 2)

# A local obstruction to the unconditional weight bound.
# Four disjoint signed supports in the same graph.
P = next(s for s in sides if f[s] == 15)
R = next(s for s in sides if f[s] == 240)
planes = [P, P ^ 255, R, R ^ (255 << 8)]
check(all(w in sides for w in planes))
check(all(a & b == 0 for a, b in combinations(planes, 2)))
print("four disjoint supports", *planes, "signed orthoplex size", 32)
# All-direction check for the term C of equation (5.1).
total = Counter()
for w in H:
    if w.bit_count() != 8:
        continue
    charges = 0
    directions = 0
    for s in range(1, 16):
        # Represent the quotient on a linear complement.
        highs = [i for i in range(4) if (s >> i) & 1]
        Q = [u for u in range(16) if not u & (1 << highs[0])]
        if not all(((w >> i) ^ (w >> (i ^ s))) & 1 for i in Q):
            continue
        directions += 1
        g0 = mask(k for k, u in enumerate(Q) if (w >> u) & 1)
        check(g0.bit_count() % 2 == 0)
        charges += sum((g0 & affine(j, 0)).bit_count() % 2 for j in range(8))
    check((directions, charges) == ((8, 0) if w in A else (2, 8)))
    total[directions, charges] += 1
print("transversal direction and test counts", sorted(total.items()))
