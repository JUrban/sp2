"""Verify the binary calculation for rigidity of seven phases.
The inputs are candidate representatives. Check coverage by orbit sizes.
No geometry or arithmetic software is needed. Python 3.10+ without -O.
"""

from collections import Counter
from itertools import combinations, permutations, product
from functools import reduce
from operator import xor
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")
Q = [((x >> 4) & x).bit_count() % 2 for x in range(256)]


def beta(x, y):
    return Q[x] ^ Q[y] ^ Q[x ^ y]


def embeddings(T):
    # A translated embedding has 256 choices of origin. Successive basis
    # images must preserve q and all polar products with the prefix.
    n = 256
    S = {0}
    B = []
    for t in T:
        x = t ^ T[0]
        if x not in S:
            n *= sum(
                1
                for y in range(256)
                if y not in S and Q[y] == Q[x] and all(Q[y ^ u] == Q[x ^ u] for u in B)
            )
            S |= {u ^ x for u in S}
            B.append(x)
    return S, n


def canonical(T):
    # Sort equal-colored vertices in all ways. Include the affine
    # dependencies and count permutations giving the least record.
    n = len(T)
    rel = [
        u
        for k in range(4, n + 1, 2)
        for u in combinations(range(n), k)
        if not reduce(xor, (T[j] for j in u))
    ]
    colors = {}
    for i, x in enumerate(T):
        c = (sum(Q[x ^ y] for y in T), tuple(len(u) for u in rel if i in u))
        colors.setdefault(c, []).append(i)
    lo = None
    for blocks in product(*(permutations(colors[c]) for c in sorted(colors))):
        p = sum(blocks, ())
        E = tuple(Q[T[i] ^ T[j]] for i, j in combinations(p, 2))
        A = tuple(sorted(sum(1 << p.index(i) for i in u) for u in rel))
        key = E, A
        if lo is None or key < lo:
            lo = key
            aut = 1
        elif key == lo:
            aut += 1
    return lo, aut


def check(T, S):
    Z = {}
    for z in range(256):
        out = [t for t in T if Q[t ^ z]]
        if not out:
            return "all even to one label"
        if len(out) == 1 and z not in T:
            (h,) = out
            if all(z != h ^ x ^ y for x, y in combinations(T, 2) if h not in [x, y]):
                Z.setdefault(h, []).append(z)
    assert Z
    fixed = set()
    for t in T:
        roots = [t ^ z for h, receivers in Z.items() if Q[h ^ t] for z in receivers]
        if any(beta(a, b) for a, b in combinations(roots, 2)):
            fixed.add(t)
    if len(fixed) == len(T):
        return "two frames"
    best = 10
    for h in Z:
        C = set(T) - fixed - {h}
        if len(C) > 5 or any(Q[h ^ x] for x in C):
            continue
        d = 0
        while C:
            k, x = min((sum(1 - Q[x ^ u] for u in C if x != u), x) for x in C)
            C.remove(x)
            d = max(d, k)
        best = min(best, d)
    if best <= 2:
        return "incidence " + str(best)
    assert len(S) == 32 and sum(Q[x] for x in S) == 8
    return "two blocks"


def verify(n, path):
    seen = set()
    cnt = Counter()
    mass = Counter()
    for line in open(path):
        T = tuple(map(int, line.split()))
        assert len(set(T)) == len(T) == n and all(0 <= x < 256 for x in T)
        k, a = canonical(T)
        assert k not in seen
        seen.add(k)
        S, e = embeddings(T)
        assert e % a == 0
        reason = check(T, S)
        cnt[reason] += 1
        mass[reason] += e // a
    print("size", n, "representatives", len(seen), "total size", sum(mass.values()))
    for r in sorted(cnt):
        print(r, cnt[r], mass[r])
    assert sum(mass.values()) == comb(256, n)


if __name__ == "__main__":
    verify(7, "seven")
