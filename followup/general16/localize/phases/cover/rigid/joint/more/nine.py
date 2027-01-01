"""Verify the binary calculation for rigidity of nine phases.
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


def pd(U):
    # integer Gaussian congruence
    m = [[2 + 2 * (x == y) - Q[x ^ y] for y in U] for x in U]
    while m:
        b = m[0]
        if b[0] <= 0:
            return False
        m = [[x * b[0] - r[0] * y for x, y in zip(r[1:], b[1:])] for r in m[1:]]
    return True


def marked(T):
    Z = {}
    for z in range(256):
        out = [t for t in T if Q[t ^ z]]
        if not out:
            return None
        if len(out) == 1 and z not in T:
            h = out[0]
            if all(z != h ^ x ^ y for x, y in combinations(T, 2) if h not in [x, y]):
                Z.setdefault(h, []).append(z)
    return Z


def options(T, Z):
    ok = []
    # compute individual fixed
    V = [
        t
        for t in T
        if not any(
            beta(x, y)
            for x, y in combinations(
                [t ^ z for h, receivers in Z.items() if Q[t ^ h] for z in receivers], 2
            )
        )
    ]
    for i in range(1, 1 << len(V)):
        J = [x for j, x in enumerate(V) if i >> j & 1]
        F = set()
        for h, receivers in Z.items():
            P = [x for x in J if Q[x ^ h]]
            if P:
                F.update(x ^ z for z in receivers for x in P)
            else:
                B = [x ^ h for x in J if x != h]
                if not pd(B):
                    continue
                if len(B) < 4 or any(sum(1 - Q[x ^ u] for u in B) < 4 for x in B):
                    break
                F.update(B)
        else:
            if not any(beta(r, s) for r, s in combinations(F, 2)):
                ok.append((J, F))
    return ok


def exchange(t, b=1):
    return t ^ ((t ^ (t >> 4)) & b) * 17


def generators():
    # The stabilizer of E, then one exchange of two bit pairs.
    for i, j in permutations(range(4), 2):
        yield [t ^ (((t >> i) & 1) << j) ^ (((t >> (4 + j)) & 1) << (4 + i)) for t in range(256)]
        if i < j:
            yield [
                t ^ (((t >> (4 + i)) & 1) << j) ^ (((t >> (4 + j)) & 1) << i) for t in range(256)
            ]
    yield [exchange(t, 3) for t in range(256)]


def orbit(start, maps):
    H = {start: list(range(256))}
    queue = [start]
    for w in queue:
        for a in maps:
            z = tuple(sorted(a[t] for t in w))
            if z not in H:
                # Permutation taking z into the initial list, using involutions.
                H[z] = [H[w][a[t]] for t in range(256)]
                queue.append(z)
    return H


M = list(generators())
for a in M:
    assert all(
        a[a[t]] == t
        and Q[t] == Q[a[t]]
        and a[t] == reduce(xor, (a[1 << i] for i in range(8) if t >> i & 1), 0)
        for t in range(256)
    )
orient = orbit(tuple(range(16)), M)
reduce_s = orbit((1,), M[:-1]) | orbit((16,), M[:-1])
assert len(orient) == len(reduce_s) == 135


H = [
    {j for j in range(16) if ((j & a).bit_count() % 2 == b)} for a in range(1, 16) for b in range(2)
]


def passes(T):
    if any(not Q[d] and n >= 4 for d, n in Counter(x ^ y for x, y in combinations(T, 2)).items()):
        return False
    for w, a in orient.items():
        F = {a[x] >> 4 for x in T}
        if len(F) != len(T):
            continue
        if not any(h <= F for h in H):
            return True
    return False


def aut(T):
    ranks = {0: 1}
    rel = [0] * 9
    for i in range(1, len(T)):
        a = T[0] ^ T[i]
        if a in ranks:
            rel[i] = ranks[a]
        else:
            ranks.update({x ^ a: j ^ 1 ^ (1 << i) for x, j in ranks.items()})
    D = [sum(Q[x ^ y] for y in T) for x in T]
    lists = [[y for j, y in enumerate(T) if D[j] == D[i]] for i in range(9)]

    def rec(k, B):
        if k == 9:
            return 1
        ds = lists[k]
        if rel[k]:
            t = reduce(xor, [x for i, x in enumerate(B) if rel[k] >> i & 1])
            if t not in ds:
                return 0
            ds = [t]
        return sum(
            rec(k + 1, B + [y])
            for y in ds
            if y not in B and all(Q[y ^ x] == Q[T[k] ^ T[i]] for i, x in enumerate(B))
        )

    return rec(0, [])


def classify(T):
    Z = marked(T)
    if Z is None:
        return "even"
    if not Z:
        return "no-mark"
    if not any(pd([t for t in T if t != h and not Q[h ^ t]]) for h in Z):
        return "no-positive"
    if not options(T, Z):
        return "joint"
    if passes(T) and passes([exchange(t) for t in T]):
        return "projection"
    return "residual"


if __name__ == "__main__":
    C = Counter()
    weights = Counter()
    with open("open9", "w") as f:
        for line in open("nine"):
            T = tuple(map(int, line.split()))
            assert len(set(T)) == len(T) == 9 and all(0 <= x < 256 for x in T)
            k = classify(T)
            C[k] += 1
            if k in ("residual", "no-mark", "no-positive"):
                _, e = embeddings(T)
                a = aut(T)
                assert e % a == 0
                weights[k] += e // a
                print(k, e // a, *T, file=f)
    print("size 9 representatives", sum(C.values()))
    for k in sorted(C):
        print(k, C[k])
    for k in sorted(weights):
        print("unresolved", k, weights[k])
    m = sum(weights.values())
    print("total unresolved", m, "of", comb(256, 9))
    print("lower proportion for ten", 1 - 10 * m / comb(256, 9))
