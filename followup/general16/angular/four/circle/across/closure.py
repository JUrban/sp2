"""Exact reflection propagation from four lines at one contact sphere."""

import sys
import json
from itertools import product, permutations, combinations
from collections import Counter
from functools import lru_cache as memo
from pathlib import Path
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")


def add(x, y):
    return tuple(i + j for i, j in zip(x, y))


def sub(x, y):
    return tuple(i - j for i, j in zip(x, y))


def matrix(t, B):
    a, b, c, d, e, f = t
    return ((B, a, b, d), (a, B, c, e), (b, c, B, f), (d, e, f, B))


def dot(A, x, y):
    return sum(a * b * c for a, row in zip(x, A) for b, c in zip(y, row))


def det(A):
    if not A:
        return 1
    return sum((-1) ** i * x * det([v[:i] + v[i + 1 :] for v in A[1:]]) for i, x in enumerate(A[0]))


def short(A, B):
    D = det(A)
    assert D > 0
    bounds = []
    for i in range(4):
        assert det([v[: i + 1] for v in A[: i + 1]]) > 0
        s = isqrt(B * det([v[:i] + v[i + 1 :] for v in A[:i] + A[i + 1 :]]) // D)
        bounds.append(range(-s, s + 1))
    return [(v, h) for v in product(*bounds) if (h := dot(A, v, v)) <= B and h > 0]


def mask(v):
    return sum(1 << i for i, x in enumerate(v) if x)


def odd(v):
    return sum(1 << i for i, x in enumerate(v) if x % 2)


def forced(A, B, small):
    # The union of the antipodal contact orbits of root cliques.
    clique = [
        all(
            2 * abs(A[i][j]) == B for i, j in combinations(range(4), 2) if c >> i & 1 and c >> j & 1
        )
        for c in range(16)
    ]
    r = [
        i
        for i in range(16)
        if clique[i] and not any(clique[i | 1 << j] for j in range(4) if not (i >> j & 1))
    ]
    diffs = set()
    for c in r:
        for d in r:
            for i in range(5):
                if i < 4 and not (c >> i & 1):
                    continue
                for j in range(5):
                    if j < 4 and not (d >> j & 1):
                        continue
                    diffs.add((c | d, ((1 << i) ^ (1 << j)) & 15))
    bad = []
    extra = []
    for v, h in small:
        if clique[mask(v)] and h == B:
            continue
        if not any((mask(v) & u) == mask(v) and o == odd(v) for u, o in diffs):
            continue
        if h < B:
            bad.append(v)
        elif not clique[mask(v)]:
            extra.append(v)
    return bad, extra


def propagate(A, B, small, R, law=None):
    zero = (0,) * 4
    basis = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    P = {zero, *basis}
    Q = [zero] + basis
    contact = [v for v, h in small if h == B]
    while Q:
        p = Q.pop()
        for v, h in small:
            q = add(p, v)
            if q not in P:
                continue
            if h < B:
                return "overlap", p, q
            for y in (sub(p, v), add(q, v)):
                if y not in P and dot(A, y, y) <= R * B:
                    P.add(y)
                    Q.append(y)
    if law:
        used = set()
        for p in P:
            T = tuple(v for v in contact if v > zero and (add(p, v) in P or sub(p, v) in P))
            if T in used:
                continue
            used.add(T)
            for k in (2, 3, 4):
                for L in combinations(T, k):
                    w = tuple(dot(A, L[i], L[j]) for i in range(k) for j in range(i))
                    if w not in law[k]:
                        return "gram" + str(k), p, L
    return "partial", len(P), None


def support(T, B):
    C = {2: set(), 3: set(), 4: set()}
    for t in T:
        A = matrix(t, B)
        for p in permutations(range(4)):
            for h in product((-1, 1), repeat=3):
                s = (1,) + h
                a = tuple(A[p[i]][p[j]] * s[i] * s[j] for i in range(4) for j in range(i))
                for k in C:
                    C[k].add(a[: k * (k - 1) // 2])
    return C


def check(tab, B=8, R=16):
    law = support(tab, B)
    kinds = Counter()
    bad = {}
    for i, t in enumerate(tab):
        A = matrix(t, B)
        S = short(A, B)
        X, Y = forced(A, B, S)
        if X:
            ans = "collision", X[0], None
        elif Y:
            ans = propagate(A, B, S, R, law)
        else:
            ans = "closed", None, None
        kinds[ans[0]] += 1
        if ans[0] != "closed":
            bad[tuple(t)] = ans
    print(kinds, flush=True)
    return bad


if __name__ == "__main__":
    d = json.loads(Path(sys.argv[1]).read_text())
    T = [u[:6] for u in d["entries"]]
    R = check(T, d["den"], int(sys.argv[2]) if len(sys.argv) > 2 else 16)
    for t in R:
        print(t, R[t])
