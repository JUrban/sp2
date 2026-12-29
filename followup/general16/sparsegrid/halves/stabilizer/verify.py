"""An obstruction to all individual signed-axis tests. Python 3 + NumPy.
Positions are doubled. Group matrices act on rows and are scaled by eight.
"""

import lzma
from itertools import combinations, product
import numpy as np
from operator import xor
from functools import reduce

denom = 10**9
P = np.array([[2] + [0] * 7 + [2] + [0] * 7, [-1] * 8 + [0] * 8], dtype=np.int64)
assert np.array_equal(P @ P.T, np.array([[8, -2], [-2, 8]]))


def axes():
    for i in range(16):
        for s in [-4, 4]:
            w = [0] * 16
            w[i] = s
            yield w
    for support in combinations(range(16), 4):
        if reduce(xor, support):
            continue
        for signs in product([-2, 2], repeat=4):
            w = [0] * 16
            for i, z in zip(support, signs):
                w[i] = z
            yield w
    for neg in range(1 << 16):
        if neg.bit_count() % 2 or reduce(xor, [j for j in range(16) if neg >> j & 1], 0):
            continue
        yield [(-1 if neg >> i & 1 else 1) for i in range(16)]


def outer():
    for mask in range(1, 16):
        for c in range(2):
            A = [i for i in range(16) if (i & mask).bit_count() % 2 == c]
            for signs in product([-1, 1], repeat=8):
                if (sum(signs) % 4) == 0:
                    continue
                for i in range(16):
                    if i not in A:
                        for s in [-2, 2]:
                            w = [0] * 16
                            for j, v in zip(A, signs):
                                w[j] = v
                            w[i] = s
                            yield w


def keys(w):
    assert w.ndim == 2 and w.shape[1] == 16
    assert np.max(abs(w)) <= 4
    return np.ascontiguousarray(w, dtype=np.int8).view("V16").ravel()


def positions(V):
    k = keys(V)
    idx = k.argsort()
    assert len(np.unique(k)) == len(V)

    def to(W):
        ix = idx[np.searchsorted(k[idx], keys(W))]
        assert np.array_equal(V[ix], W)
        return ix

    return to


def image(V, A):
    w = V @ A
    assert (w % 8 == 0).all()
    return w // 8


def multiply(A, B):
    assert (A @ B % 8 == 0).all()
    C = A @ B // 8
    assert np.array_equal(C @ C.T, 64 * np.eye(16, dtype=np.int64))
    return C


def read(stream, size):
    values = [int(t) for t in next(stream).split()]
    if size is not None:
        assert len(values) == size
    return values


def orbits(W, group):
    lookup = positions(W)
    marks = [-1] * len(W)
    perm = np.stack([lookup(image(W, A)) for A in group]).T.tolist()
    for i in range(len(W)):
        if marks[i] >= 0:
            continue
        marks[i] = i
        queue = [i]
        for x in queue:
            for j in perm[x]:
                if marks[j] < 0:
                    marks[j] = i
                    queue.append(j)
                assert marks[j] == i
    return np.array(marks)


def verify(stream):
    G = np.array([read(stream, 256) for i in range(3)], dtype=np.int64).reshape(-1, 16, 16)
    candidates = np.array(list(outer()), dtype=np.int64)
    L = np.array(list(axes()), dtype=np.int64)
    assert len(candidates) == 61440 and len(L) == 4320
    W = candidates[(candidates @ P.T <= 2).all(axis=1)]
    assert len(W) == 48809
    pos = positions(L)
    for A in G:
        assert np.max(abs(A)) <= 8
        assert np.array_equal(A @ A.T, 64 * np.eye(16, dtype=np.int64))
        assert set(map(tuple, image(P, A))) == set(map(tuple, P))
    gen = np.stack([pos(image(L, A)) for A in G]).T
    mark = orbits(W, G)
    bound = np.full(len(W), denom, np.int64)
    T = {}
    nc = 0
    for n in range(13):
        *axis, rows = read(stream, 17)
        point = np.array(axis, dtype=np.int64)
        i = pos(point[None, :])[0]
        assert i not in T and 0 < rows < 10000
        q = [i]
        T[i] = np.eye(16, dtype=np.int64) * 8
        stabilizer = set()
        for j in q:
            for h, A in zip(gen[j], G):
                C = multiply(T[j], A)
                if h not in T:
                    q.append(h)
                    T[h] = C
                stabilizer.add(tuple(multiply(C, T[h].T).ravel()))
        assert np.array_equal(np.stack([image(point[None, :], T[j])[0] for j in q]), L[q])
        ids = np.flatnonzero(W @ point == 8)
        Z = W[ids]
        lookup = positions(Z)
        st = np.array(list(stabilizer), dtype=np.int64).reshape(-1, 16, 16)
        assert (point @ st == 8 * point).all()
        group = orbits(Z, st)
        total = 0
        freq = np.zeros(len(Z), np.int64)
        for _ in range(rows):
            m, *entries = read(stream, None)
            assert 0 < m <= denom and 0 < len(entries) <= 16 * 16
            U = np.array(entries, dtype=np.int64).reshape(-1, 16)
            indices = lookup(U)
            assert np.triu(U @ U.T, 1).max() <= 4
            total += m
            assert total <= denom
            freq[indices] += m
        nc += rows
        # Each incidence gets the average occupation in its local orbit.
        s = np.zeros(len(Z), np.int64)
        np.add.at(s, group, freq)
        local = s[group] // np.bincount(group)[group]
        np.minimum.at(bound, mark[ids], local)
        print(
            "orbit",
            n,
            "axes",
            len(q),
            "candidates",
            len(Z),
            "local orbits",
            len(np.unique(group)),
            "lists",
            rows,
        )
    assert len(T) == len(L) and not stream.read().strip()
    score = int(bound[mark].sum())
    print("axes", len(T), "positions", len(W), "orbits", len(np.unique(mark)), "lists", nc)
    print("total", score, "/", denom)
    print("PASS" if score > 487 * denom else "FAIL")
    assert score > 487 * denom


if __name__ == "__main__":
    with lzma.open("data.xz", "rt") as file:
        verify(file)
