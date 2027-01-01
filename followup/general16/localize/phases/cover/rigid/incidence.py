"""Independent exact check of the disaggregated incidence counts for c=17.
Use the coordinates G=D16+A/2, storing twice each vector.
"""

from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, product
from operator import xor

if not __debug__:
    raise RuntimeError("Enable assertions")


def q(x):
    return ((x >> 4) & x).bit_count() % 2


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def line(p):
    return max(p, tuple(-u for u in p))


F = defaultdict(list)
indices = range(16)
for i, j in combinations(indices, 2):
    for r, s in product([-2, 2], repeat=2):
        a = [0] * 16
        a[i] = r
        a[j] = s
        F[i ^ j].append(tuple(a))
V = []
c = 17
for f in range(1, 16):
    for k in range(2):
        H = [i for i in indices if (f & i).bit_count() % 2 == k]
        for signs in product([-1, 1], repeat=8):
            neg = [i for i, s in zip(H, signs) if s < 0]
            t = (f << 4) ^ reduce(xor, neg, 0)
            a = [0] * 16
            for i, s in zip(H, signs):
                a[i] = s
            if len(neg) % 2 == 0:
                F[t].append(tuple(a))
            elif t ^ c < 16 and (t ^ c) not in H:
                for s in [-2, 2]:
                    a[t ^ c] = s
                    V.append(tuple(a))
assert sorted(F) == [x for x in range(1, 256) if not q(x)]
assert len(set(V)) == len(V) == 512 and all(dot(v, v) == 12 for v in V)
projections = {}
for t, P in F.items():
    assert len(set(P)) == len(P) == 32
    assert {dot(x, y) for x, y in product(P, repeat=2)} == {0, 8, -8}
    if not q(c ^ t):
        A = []
        for v in V:
            (p,) = [p for p in P if dot(v, p) == 6]
            A.append(p)
        assert set(Counter(A).values()) == {16} and len(Counter(A)) == 32
        projections[t] = A
print("roots", sum(map(len, F.values())), "outer", len(V), "frames", len(projections))
cnt = Counter()
for t, u in combinations(projections, 2):
    if t ^ u == c:
        continue
    odd = q(t ^ u)
    expected = 2 if odd else 4
    C = Counter(zip(projections[t], projections[u]))
    for p, r in product(F[t], F[u]):
        assert C[p, r] == (1 if odd else 4) * int(dot(p, r) == expected)
    D = Counter((line(p), line(r)) for p, r in zip(projections[t], projections[u]))
    assert set(D.values()) == ({2} if odd else {8})
    if not odd:
        sets = Counter(frozenset(p for p, r in D if r == s) for s in set(map(line, F[u])))
        assert len(sets) == 4 and set(sets.values()) == {4}
        assert all(len(a) == 4 for a in sets) and len(set.union(*(set(a) for a in sets))) == 16
    cnt[odd] += 1
print("frame pairs by parity", sorted(cnt.items()))
