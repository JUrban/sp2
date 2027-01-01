"""Exact replay. Pure Python. Count signed supports coordinate by coordinate."""

from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import json
import lzma

HALF = 9
ZERO = ((0, 0), (0, 0))


def sq(A):
    return sum((2 if a == HALF else a) for a in A)


def length(d):
    return sum((2 + 2 * v if u == -1 else u + 4 * v) for u, v in d)


def choices(scale, mode):
    if mode == "axis":
        return [(i,) for i in [-scale, scale]]
    if mode == "pair":
        return [(i, 0) for i in [-scale, scale]] + [(0, i) for i in [-scale, scale]]
    return [(0,), (-2,), (2,)] if scale == 2 else [(-1,), (1,)]


@lru_cache(None)
def step(h, k, mode):
    # h,k=1 for half coordinates, 2 for integer coordinates. Units are doubled.
    C = Counter()
    for x, y in product(choices(h, mode), choices(k, mode)):
        z = [abs(i - j) for i, j in zip(x, y)]
        a = sum(i != 0 for i in x)
        b = sum(i != 0 for i in y)
        if mode == "axis":
            w = 1 if x[0] * y[0] > 0 else -1
        elif mode == "pair":
            w = 1 if bool(x[0]) == bool(y[0]) else -1
        else:
            w = 1
        if h != k:
            assert all(i in (1, 3) for i in z)
            C[a, b, 0, z.count(3)] += w
        else:
            assert all(i in (0, 2, 4) for i in z)
            C[a, b, z.count(2), z.count(4)] += w
    return C


@lru_cache(None)
def entry(s, j, h, k):
    if j and min(h, k) == 1:
        return {}
    C = {(0, 0, 0, 0): 1}
    for mode in ["axis"] * s + ["pair"] * j + ["free"] * (8 - s - 2 * j):
        T = Counter()
        for (x, y, w, z), p in step(h, k, mode).items():
            for (a, b, u, v), q in C.items():
                T[x + a, y + b, w + u, z + v] += p * q
        C = T
    result = {}
    for (a, b, u, v), c in C.items():
        if c:
            key = (a if h == 2 else HALF, b if k == 2 else HALF)
            result.setdefault(key, {})[(u if h == k else -1, v)] = c
    return result


@lru_cache(None)
def block(alpha, a, b):
    return entry(*alpha, 1 if a == HALF else 2, 1 if b == HALF else 2)[a, b]


def bases(k):
    groups = {}
    for s in range(9):
        for j in range((8 - s) // 2 + 1):
            groups[s, j] = list(range(s + j, 9 - j)) + [HALF] * (j == 0)
    for alpha, X in groups.items():
        for beta, Y in groups.items():
            if alpha > beta:
                continue
            base = [t for t in product(X, Y) if sq(t) <= k]
            if base:
                yield (alpha, beta), base


def entries(ab, base):
    for i, (r, s) in enumerate(base):
        for j in range(i + 1):
            x, y = base[j]
            T = Counter()
            for u, p in block(ab[0], r, x).items():
                for v, q in block(ab[1], s, y).items():
                    T[(u, v) if u <= v else (v, u)] += p * q
            assert bool(T[ZERO]) == (i == j)
            yield i, j, T


def orbits(k):
    # Directly enumerate possible supports and overlaps in the two blocks.
    def one(a, b):
        if a == b == HALF:
            return [(h, 0) for h in range(9)]
        if HALF in (a, b):
            return [(-1, h) for h in range(min(a, b) + 1)]
        return [
            (a + b - 2 * l, h)
            for l in range(max(a + b - 8, 0), min(a, b) + 1)
            for h in range(l + 1)
        ]

    base = next(bases(k))[1]
    D = set()
    for a, b in base:
        for x, y in base:
            for c, d in product(one(a, x), one(b, y)):
                D.add((c, d) if c <= d else (d, c))
    return sorted(D, key=lambda d: (length(d), d))


def positive(A):
    # Fraction-free symmetric elimination, using only the lower half.
    den = 1
    for i, row in enumerate(A):
        pivot = row[i]
        assert pivot > 0
        for j in range(i + 1, len(A)):
            b = A[j]
            f = b[i]
            for k in range(i + 1, j + 1):
                b[k] = (pivot * b[k] - f * A[k][i]) // den
        den = pivot


def read(path):
    with lzma.open(path, "rt") as f:
        return json.load(f)


def replay(data, quiet=False):
    k = data["radius"]
    D = orbits(k)
    W = [d for d in D if length(d) >= 4]
    scales = data["scale"]
    t = data["upper"]
    assert t > 0 and scales > 0
    assert len(data["y"]) == len(W) and all(0 <= v <= t for v in data["y"])
    y = dict(zip(W, data["y"]))
    P = Counter()
    N = 0
    for ab, base in bases(k):
        n = len(base)
        X = data["gram"][N]
        N += 1
        assert len(X) == n * (n + 1) // 2
        B = [X[j * (j + 1) // 2 : (j + 1) * (j + 2) // 2] for j in range(n)]
        Y = [[0] * (j + 1) for j in range(n)]
        for i, j, T in entries(ab, base):
            w = B[i][j] * (1 + (i != j))
            for d, c in T.items():
                P[d] += w * c
                Y[i][j] += c * (y.get(d, 0) - scales)
            Y[i][j] += t * T[ZERO]
        positive(B)
        positive(Y)
    assert N == len(data["gram"])
    assert set(P).issubset(set(D))
    f0 = P[ZERO] + sum(max(0, P[d]) for d in W)
    val = sum(P.values())
    assert 0 < val * scales <= f0 * t
    if not quiet:
        print("radius", k, "blocks", N, "orbits", len(D))
        print(" lower", val, "/", f0)
        print(" upper", t, "/", scales)
        print(" bracket in 1e-8", val * 10**8 // f0, -(-t * 10**8 // scales))
        print(" density ratio upper in 1e-8", -(-64 * f0 * 10**8 // val))
    return val, f0, t, scales


if __name__ == "__main__":
    import sys

    assert __debug__
    for path in sys.argv[1:] or sorted(Path(".").glob("r*.json.xz")):
        replay(read(path))
