"""Exact standalone verification on H x H. Run with python3 -ISB verify.py."""

from collections import Counter
from itertools import product, permutations
from functools import lru_cache
import sys
import json
import lzma


def determinant_test(H):
    A = [row[: i + 1] for i, row in enumerate(H)]
    div = 1
    for i, r in enumerate(A):
        p = r[i]
        assert p > 0
        for j in range(i + 1, len(A)):
            b = A[j]
            f = b[i]
            for k in range(i + 1, j + 1):
                b[k] = (p * b[k] - f * A[k][i]) // div
        div = p


def lift(K, h):
    n = len(K[0])
    assert n > 0 and len(h) == n * (n + 1) // 2 and all(len(r) == n for r in K)
    assert all(type(x) == int for r in K + [h] for x in r)
    H = [[h[max(i, j) * (max(i, j) + 1) // 2 + min(i, j)] for j in range(n)] for i in range(n)]
    determinant_test(H)
    V = [[sum(x * y for x, y in zip(r, s)) for s in H] for r in K]
    return [[sum(x * y for x, y in zip(r, s)) for s in K] for r in V]


def pairs(A):
    for bits in product([0, 1], repeat=len(A)):
        x = tuple(t for p, s in zip(A, bits) for t in (p[s], p[1 - s]))
        yield x, (-1) ** sum(bits)


@lru_cache(None)
def expand(key):
    a, b, u, v = key
    sign = 2 * len(a) + len(b)
    ans = []
    for (x, p), y, (z, q), w in product(
        pairs(a), set(permutations(b)), pairs(u), set(permutations(v))
    ):
        vec = x + y + z + w
        assert len(vec) == 8 and all(type(t) == int and t >= 0 and t % 2 == vec[0] % 2 for t in vec)
        assert all(t > 0 for t in vec[:sign])
        ans.append((vec, p * q))
    return sign, ans


def values(n):
    if n == 0:
        return [0]
    return [-n, n]


@lru_cache(None)
def signed(tags):
    # Independently sum the characters on all choices of signs at each position.
    C = {(): 1}
    for marked, a, b in tags:
        D = Counter()
        for u, v in product(values(a), values(b)):
            s = -1 if marked and u * v < 0 else 1
            for t, w in C.items():
                D[tuple(sorted(t + (abs(u - v),)))] += s * w
        C = D
    return C


@lru_cache(None)
def one(X, Y):
    s, A = expand(X)
    t, B = expand(Y)
    assert s == t
    tags = Counter()
    for x, p in A:
        for y, q in B:
            k = tuple(sorted((i < s, u, v) for i, (u, v) in enumerate(zip(x, y))))
            tags[k] += p * q
    C = Counter()
    for k, z in tags.items():
        if z:
            for d, m in signed(k).items():
                C[d] += z * m
    return {d: v for d, v in C.items() if v}


def tuples(x):
    return tuple(map(tuples, x)) if type(x) == list else x


def norm(d):
    z = sum(j * j for j in d[0] + d[1])
    assert z % 4 == 0
    return z // 4


def verify(data):
    C = Counter()
    dims = []
    for base, K, h in data:
        assert len(base) == len(K) > 0
        B = lift(K, h)
        dims.append(len(K[0]))
        P = tuples(base)
        for i, (x, y) in enumerate(P):
            assert norm((expand(x)[1][0][0], expand(y)[1][0][0])) <= 6
            for j in range(i + 1):
                s, t = P[j]
                u = B[i][j] * (1 + (i != j))
                for a, p in one(x, s).items():
                    for b, q in one(y, t).items():
                        C[(a, b) if a <= b else (b, a)] += u * p * q
    print("blocks", len(dims), "total dimension", sum(dims), "largest", max(dims))
    Z = ((0,) * 8,) * 2
    print("constant", C[Z])
    print("at origin", sum(C.values()))
    print("difference from 64 times constant", sum(C.values()) - 64 * C[Z])
    assert sum(C.values()) == 64 * C[Z] > 0
    c = Counter()
    for d, w in C.items():
        n = norm(d)
        if n >= 4:
            assert w <= 0, (d, w)
        if w:
            c[n] += 1
    print("nonzero orbits by squared length", dict(sorted(c.items())))
    print("verified exact score 64")
    return C


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    with lzma.open(sys.argv[1] if len(sys.argv) > 1 else "sharp.json.xz", "rt") as f:
        verify(json.load(f))
