"""Integer checks for the symmetric sum-of-squares constraints on Gram matrices."""

import sys
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from math import gcd

from law import Law, actions, apply, combine, edges, moment, orbits, product


def parity(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])


def parts(n):
    P = [p for p, u in actions(n)]
    sign = [parity(p) for p in P]
    L = [(1, [1] * len(P))]
    if n == 2:
        # A single Gram variable carries the trivial action.
        return L
    L.append((1, sign))
    v = [n * (p[0] == 0) - 1 for p in P]
    L.append((n - 1, v))
    if n == 4:
        L.append((3, [x * y for x, y in zip(sign, v)]))
        L.append((2, [3 * (p[0] // 2 == p[1] // 2) - 1 for p in P]))
    return L


def group_id(n):
    P = [p for p, u in actions(n)]
    m = len(P)
    mul = [[P.index(apply(p, q)) for q in P] for p in P]
    inv = [row.index(0) for row in mul]
    Z = [0] * m
    for dim, c in parts(n):
        assert c == [c[i] for i in inv]
        C = [0] * m
        for i in range(m):
            for j in range(m):
                C[mul[i][j]] += c[i] * c[j]
        assert C == [m * x for x in c]
        for g in range(m):
            for i, a in enumerate(c):
                Z[mul[mul[g][i]][inv[g]]] += dim * a
    assert Z == [m * m] + [0] * (m - 1)


def independent(C):
    """Select a spanning list of rows of an integer matrix."""
    E = {}
    for i, w in enumerate(C):
        u = list(w)
        for j, h in E.items():
            if u[j]:
                u = [x * h[j] - y * u[j] for x, y in zip(u, h)]
                g = gcd(*u)
                if g > 1:
                    u = [x // g for x in u]
        if any(u):
            j = next(k for k, x in enumerate(u) if x)
            yield i
            E[j] = u


@lru_cache(maxsize=256)
def columns(n, base, d, c):
    out = []
    for O in orbits(d, n):
        C = []
        for t in O:
            line = Counter()
            for (_, perm), a in zip(actions(n), c):
                line[apply(t, perm)] += a
            C.append([line[u] for u in O])
        loc = [sum(a * base**i for i, a in enumerate(t)) for t in O]
        for i in independent(C):
            out.append((loc[i], [(v, z) for v, z in zip(loc, C[i]) if z]))
    return out


def determinant(V, S):
    A = {}
    for p in permutations(S):
        k = sum(V[tuple(sorted((i, j)))] for i, j in zip(S, p) if i != j)
        A[k] = A.get(k, 0) + parity(p)
    return A


def generators(L, n):
    V = dict(zip(edges(n), L.vars))
    yield "square", 0, {0: 1}
    q = [{0: 1, x: -1, 2 * x: -2} for x in V.values()]
    if n == 2:
        yield "edge", 2, q[0]
        return
    F = [determinant(V, S) for S in combinations(range(n), 3)]
    for name, k, T in [("edge", 2, q), ("face", 3, F)]:
        a = [{0: 1}]
        for u in T:
            a.append({})
            for i in range(len(a) - 1, 0, -1):
                a[i] = combine(a[i], product(a[i - 1], u))
        for i, v in enumerate(a[1:], 1):
            if k * i <= L.d:
                yield name + str(i), k * i, v
    if n == 4:
        yield "det", 4, determinant(V, range(n))


def verify(L, n, detail=False):
    if n >= 3:
        group_id(n)
    groups = parts(n)
    count = 0
    worst = L.norm
    biggest = 0
    for name, k, g in generators(L, n):
        assert k <= L.d
        r = (L.d - k) // 2
        # The selector is invariant, so one moment per orbit suffices.
        W = {}
        for O in orbits(2 * r, n):
            v = moment(L.Y, g, L.index(O[0]))
            for t in O:
                W[L.index(t)] = v
        for j, (_, c) in enumerate(groups):
            F = columns(n, L.base, r, tuple(c))
            if not F:
                continue
            A = [[sum(b * W[u + v] for v, b in col) for _, col in F] for u, _ in F]
            low = L.test((n, name, j), A)
            count += 1
            worst = min(worst, low)
            biggest = max(biggest, len(A))
            if detail:
                print(n, name, j, len(A), low, flush=True)
    print("squares", n, "blocks", count, "largest", biggest, "pivot >=", worst, flush=True)


if __name__ == "__main__":
    for p in sys.argv[1:]:
        w = Law(p)
        for n in range(2, 5):
            verify(w, n)
