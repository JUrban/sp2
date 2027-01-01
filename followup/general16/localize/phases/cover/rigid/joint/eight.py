"""Verify the binary calculation for rigidity of eight phases.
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


def six(V):
    assert len(V) <= 6
    if len(V) < 6:
        return True
    a = next(iter(V))
    E = [t for t in V if t == a or Q[t ^ a]]
    return not (
        len(E) == 3 and all(Q[x ^ y] == ((x in E) == (y in E)) for x, y in combinations(V, 2))
    )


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
                if not six(B):
                    continue
                if len(B) < 4 or any(sum(1 - Q[x ^ u] for u in B) < 4 for x in B):
                    break
                F.update(B)
        else:
            if not any(beta(r, s) for r, s in combinations(F, 2)):
                ok.append((J, F))
    return ok


def hit(U):
    """Choose singular frames meeting each nonempty list of forced periods."""
    R = {frozenset(F) for J, F in U}
    while R:
        assert all(R)
        n = Counter(t for f in R for t in f)
        s = max(sorted(n), key=n.get)
        R = {f for f in R if s not in f}
        assert 0 < s < 256 and Q[s] == 0
        yield s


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


def placement(T, s):
    # Seek many usable midpoint shifts. A shift with high nibble a
    # works when for every common high nibble f we have (f+a).(b+c)=0.
    best = -1
    for w, a in orient.items():
        A = [a[t] for t in T]
        constraints = [(x >> 4, x ^ y) for x, y in combinations(A, 2) if x ^ y < 16]
        score = sum(all(Q[(j ^ f) * 16 + b] == 0 for f, b in constraints) for j in range(16))
        if score > best:
            best = score
            b = reduce_s[(a[s],)]
            choice = b[a[s]], tuple(b[x] for x in A)
        if best == 16:
            break
    assert choice[0] in (1, 16) and best > 0
    return choice


def inspect(T):
    Z = marked(T)
    if Z is None:
        return "even", []
    if not Z:
        return "open", []
    assert any(six([t ^ h for t in T if t != h and not Q[t ^ h]]) for h in Z)
    U = options(T, Z)
    if not U:
        return "joint", []
    jobs = []
    for s in hit(U):
        jobs.append(placement(T, s))
        jobs.append(placement([exchange(t) for t in T], exchange(s)))
    return "midpoint", jobs


def verify():
    seen = set()
    cnt = Counter()
    weights = Counter()
    jobs = set()
    rem = []
    for line in open("eight"):
        T = tuple(map(int, line.split()))
        assert len(T) == len(set(T)) == 8 and all(0 <= x < 256 for x in T)
        k, a = canonical(T)
        assert k not in seen
        seen.add(k)
        S, e = embeddings(T)
        assert e % a == 0
        reason, L = inspect(T)
        cnt[reason] += 1
        weights[reason] += e // a
        if reason == "open":
            rem.append(T)
        for t, A in L:
            jobs.add((t, min(tuple(sorted(x ^ u for x in A)) for u in A)))
    assert sum(weights.values()) == comb(256, 8)
    print("size 8 representatives", len(seen), "total size", sum(weights.values()))
    for r in sorted(cnt):
        print(r, cnt[r], weights[r])
    with open("open8", "w") as f:
        for T in rem:
            print(*T, file=f)
    with open("jobs", "w") as f:
        for t, T in sorted(jobs):
            print(t, *T, file=f)
    print("jobs", len(jobs), sorted(Counter(t for t, T in jobs).items()))


if __name__ == "__main__":
    verify()
