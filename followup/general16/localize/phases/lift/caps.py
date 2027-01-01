"""Audit midpoint types against all norm-twelve vectors and build the 40-label cap."""

from itertools import product, combinations
from collections import Counter, defaultdict
from functools import reduce
from operator import xor
from math import comb
import numpy as np
from geometry import (
    anchor,
    hyper,
    I,
    support,
    types,
    tag,
    parity,
    planes,
    incidence,
    roots,
    q,
    span,
)

if not __debug__:
    raise RuntimeError("Enable assertions.")


def shells():
    Z = defaultdict(list)
    for f in range(1, 16):
        for affine in [hyper[f], 65535 ^ hyper[f]]:
            H = support(affine)
            for sign in product([-1, 1], repeat=8):
                if sum(sign) % 4 == 0:
                    continue
                for pos in support(65535 ^ affine):
                    g = reduce(xor, (i for i, x in zip(H, sign, strict=True) if x == -1), pos)
                    assert parity(f, g)
                    for e in [-2, 2]:
                        w = [0] * 16
                        w[pos] = e
                        for i, j in zip(H, sign, strict=True):
                            w[i] = j
                        Z[f, g].append(w)
    assert sorted(Z) == types and all(len(v) == 512 for v in Z.values())
    return Z


def oriented(Z, s):
    R = Z[s]
    A = anchor(*s)
    # Choose the sign whose first nonzero coordinate is positive.
    Y = {}
    for v in R:
        if next(x for x in v if x) > 0:
            t = tag(A + v)
            assert t not in Y
            Y[t] = v
    assert sorted(Y) == list(range(256))
    return np.array([Y[i] for i in range(256)], dtype=np.int16)


def audit(Z):
    # For every center type, all 64 translates of all 1575 directions.
    forbidden = incidence().T
    p = np.asarray(planes, dtype=np.int16)
    labels = np.array([i for i in range(256)], dtype=np.int16)
    Q = np.array([q(i) for i in labels])
    base = np.array([[z for z in range(256) if all((z ^ v) > z for v in row)] for row in planes])
    a = base ^ p[:, 0, None]
    b = base ^ p[:, 1, None]
    for j, s in enumerate(types):
        Y = oriented(Z, s)
        gram = Y @ Y.T
        assert np.all(gram.diagonal() == 12)
        gram -= 12 * np.eye(256, dtype=np.int16)
        mask = labels[:, None] ^ labels
        assert np.array_equal(np.abs(gram), 4 * (1 - Q[mask]) * (mask != 0))
        assert np.array_equal(Y.T @ Y, 192 * np.eye(16, dtype=np.int16))
        R = gram[base, a] * gram[base, b] * gram[a, b]
        assert np.all(R != 0)
        assert np.all((R < 0) == forbidden[j, :, None])
        d = base ^ p[:, 2, None]
        for x, y, z in [(base, a, d), (base, b, d), (a, b, d)]:
            assert np.array_equal(gram[x, y] * gram[x, z] * gram[y, z], R)
    print("verified 61440 offsets and", 120 * 1575 * 64 * 4, "translated triples")


def coverage(T, bad):
    T = set(T)
    use = [i for i, p in enumerate(planes) if any(sum((x ^ b) in T for x in p) >= 2 for b in T)]
    return len(use), int(np.sum(~np.any(bad[use, :], axis=0)))


def cap(Z):
    s = 1, 1
    Y = oriented(Z, s)
    w = anchor(2, 3)
    v = Y @ w
    assert set(abs(v)) == {2, 6}
    T = np.flatnonzero(abs(v) == 6).tolist()
    A = Y[T] * np.sign(v[T, None])
    assert len(T) == 40
    D = A @ A.T
    assert set(np.unique(D)) == {0, 4, 12}
    G = (D == 0).astype(int)
    assert np.array_equal(G @ G, 8 * np.eye(40, dtype=np.int16) - 2 * G + 4)
    cnt = Counter(x ^ y for x, y in product(T, T))
    print("cap", T)
    print("ordered difference counts", sorted(Counter((q(x), y) for x, y in cnt.items()).items()))
    assert set(cnt) == set(range(256))
    bad = incidence()
    print("cap directions and available types", *coverage(T, bad))
    small = [0, 1, 2, 3, 4, 131]
    print("six-label failure directions and available types", *coverage(small, bad))
    assert coverage(small, bad) == (6, 0)
    assert all(coverage(H, bad)[1] > 0 for H in combinations(small, 5))


if __name__ == "__main__":
    Z = shells()
    audit(Z)
    cap(Z)
