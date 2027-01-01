"""Second reconstruction. Dynamic programming in the two free sets of coordinates."""

import json, lzma, sys
from itertools import product
from functools import lru_cache
from collections import Counter
import flint as fl


def frozen(x):
    return tuple(map(frozen, x)) if isinstance(x, list) else x


def length(x):
    assert all(t >= 0 and t % 2 == x[0] % 2 for t in x)
    return sum(t * t for t in x) // 4


def item(z):
    a, b, u, v = z
    assert all(len(p) == 2 for p in a + u)
    axes = sum(a, ()) + b
    body = sum(u, ()) + v
    assert len(axes + body) == 8 and all(axes)
    return length(axes + body)


def terms(d, pol):
    if pol:
        assert d != 0
        return [(d, 1), (-d, -1)]
    if not d:
        return [(0, 1)]
    return [(d, 1), (-d, 1)]


@lru_cache(None)
def axis(d, e, pol):
    S = Counter()
    for (x, a), (y, b) in product(terms(d, pol), terms(e, pol)):
        S[(abs(x - y),)] += a * b
    return S


def merge(X, Y):
    H = Counter()
    for u, a in X.items():
        for v, b in Y.items():
            H[tuple(sorted(u + v))] += a * b
    return H


def remove(d, v):
    a = list(d)
    a.remove(v)
    return tuple(a)


@lru_cache(None)
def free(d, e, pol):
    assert len(d) == len(e)
    if not d:
        return {(): 1}
    S = Counter()
    for v in set(d):
        for w in set(e):
            S.update(merge(axis(v, w, pol), free(remove(d, v), remove(e, w), pol)))
    return {k: v for k, v in S.items() if v}


@lru_cache(None)
def entry(x, y):
    S = {(): 1}
    for l in (0, 2):
        pol = l == 0
        assert len(x[l]) == len(y[l])
        for (u, v), (q, r) in zip(x[l], y[l]):
            A = merge(axis(u, q, pol), axis(v, r, pol))
            A.subtract(merge(axis(u, r, pol), axis(v, q, pol)))
            S = merge(S, {p: 2 * a for p, a in A.items() if a})
        S = merge(S, free(x[l + 1], y[l + 1], pol))
    return {k: v for k, v in S.items() if v}


def check_pos(H):
    n = H.nrows()
    assert H == H.transpose()
    a = list(H.charpoly())
    assert len(a) == n + 1
    assert all((-1) ** (n - i) * v > 0 for i, v in enumerate(a))


def trial(file, den):
    with lzma.open(file, "rt") as f:
        data = json.load(f)
    C = Counter()
    O = ((), (), (), (0,) * 8)
    expected = {(O, ((), (2,), (), (0,) * 6 + (2,))): 1, (O, ((), (2,), ((0, 2),), (0,) * 5)): 21}
    tests = []
    for base, K, h in data:
        Z = frozen(base)
        assert all(item(x) + item(y) <= 6 for x, y in Z)
        n = len(K[0])
        assert len(K) == len(Z) and len(h) == n * (n + 1) // 2
        B = fl.fmpz_mat(K)
        H = fl.fmpz_mat(
            [[h[max(i, j) * (max(i, j) + 1) // 2 + min(i, j)] for j in range(n)] for i in range(n)]
        )
        check_pos(H)
        for tag, w in expected.items():
            if tag in Z:
                row = Z.index(tag)
                for i in range(n):
                    if all(int(j == row) == K[j][i] for j in range(len(Z))):
                        tests.append((H, i, w))
        A = (B * H * B.transpose()).tolist()
        for i, (x, y) in enumerate(Z):
            for j, (r, s) in enumerate(Z):
                z = int(A[i][j])
                for a, p in entry(x, r).items():
                    for b, q in entry(y, s).items():
                        C[tuple(sorted((a, b)))] += z * p * q
    const = C[((0,) * 8,) * 2]
    assert sum(C.values()) == 64 * const > 0
    assert all(c <= 0 or length(a) + length(b) < 4 for (a, b), c in C.items())
    print(len([v for v in C.values() if v]), "nonzero coefficients")
    print("constant", const)
    print("score", sum(C.values()) // const)
    assert sorted(w for H, i, w in tests) == [1, 21]
    for H, i, w in tests:
        T = H * (196 * den)
        T[i, i] -= w * const
        check_pos(T)
    print("period reciprocal", den)
    return C


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    trial(
        sys.argv[1] if len(sys.argv) > 1 else "sharp.json.xz",
        int(sys.argv[2]) if len(sys.argv) > 2 else 5000000,
    )
