"""Verify the torus weights using integers and the cell counts of pairs.cpp.
Standard library only. Input points are doubled throughout.
"""

import hashlib
import json
import lzma
import sys
from collections import Counter, defaultdict
from functools import lru_cache, reduce
from operator import xor
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def norm(x):
    s = dot(x, x)
    assert s % 4 == 0
    return s // 4


def grid(x):
    a = x[0] & 1
    t = sum(((a ^ x[i]) & 1) * i for i in [1, 2, 4, 8])
    return sum(x) % 4 == 0 and all(
        ((z ^ a) & 1) == ((t & i).bit_count() % 2) for i, z in enumerate(x)
    )


def wall(x):
    return (
        grid(x)
        and all((z & 1) == (x[0] & 1) for z in x)
        and reduce(xor, (i for i, z in enumerate(x) if z & 2), 0) == 0
    )


def mm(A, B):
    return [[dot(r, c) for c in zip(*B, strict=True)] for r in A]


def pd(A):
    # Positive leading principal minors by fraction-free elimination.
    assert A == list(map(list, zip(*A, strict=True)))
    a = [r.copy() for r in A]
    d = 1
    for i, r in enumerate(a):
        e = r[i]
        assert type(e) == int and e > 0
        for j in range(i + 1, len(a)):
            for k in range(i + 1, len(a)):
                a[j][k], m = divmod(a[j][k] * e - a[j][i] * r[k], d)
                assert m == 0
        d = e


def rotations():
    # Build just a list of grid isometries. Completeness is immaterial.
    I = [[4 * (i == j) for j in range(16)] for i in range(16)]
    hh = [
        [
            (-2 if (i & j & 3).bit_count() % 2 else 2) if i // 4 == j // 4 else 0
            for j in range(16)
        ]
        for i in range(16)
    ]
    maps = [
        [I[i ^ 1] for i in range(16)],
        [I[(2 * i + i // 8) % 16] for i in range(16)],
        [I[i ^ ((i & 1) << 1)] for i in range(16)],
        [[-v if i % 4 == 3 else v for v in r] for i, r in enumerate(I)],
        hh,
    ]
    seen = set()
    todo = [I]
    base = (
        [[4] + [0] * 15]
        + [[-2] + [2 * (i == j) for j in range(1, 16)] for i in range(1, 16)]
        + [[1] * 16]
        + [[(k & i).bit_count() % 2 for i in range(16)] for k in (1, 2, 4, 8)]
    )
    for T in todo:
        cols = tuple(zip(*T, strict=True))
        key = tuple(sorted(max(c, tuple(-z for z in c)) for c in cols))
        if key in seen:
            continue
        seen.add(key)
        assert mm(T, cols) == [[x * 4 for x in r] for r in I]
        for x in mm(base, T):
            assert all(i % 4 == 0 for i in x) and grid([i // 4 for i in x])
        yield tuple(tuple((i, k) for i, k in enumerate(c) if k) for c in cols)
        for M in maps:
            T2 = mm(M, T)
            assert all(not z % 4 for r in T2 for z in r)
            todo.append([[z // 4 for z in r] for r in T2])
    assert len(seen) == 135


def monomial(x, y):
    """Try affine permutations and parity-compatible coordinate sign changes."""
    ax = list(map(abs, x))
    ay = list(map(abs, y))
    count = Counter(ax)
    order = sorted(range(16), key=lambda j: count[ax[j]])

    def rec(A, B):
        if len(A) == 16:
            # Mapping A[j] to B[j]. Check affineness explicitly.
            f = [0] * 16
            for i, j in zip(A, B):
                f[i] = j
            assert len(set(f)) == 16
            assert all(
                f[z ^ u] == f[z] ^ f[u] ^ f[0] for z in range(16) for u in [1, 2, 4, 8]
            )
            need = 0
            can = {0}
            for i, j in enumerate(f):
                assert ax[i] == ay[j]
                if not x[i]:
                    can |= {a ^ j ^ 16 for a in can}
                elif x[i] != y[j]:
                    need ^= j ^ 16
            return need in can
        i = next(i for i in order if i not in A)
        J = [i] if not A else [a ^ i ^ A[0] for a in A]
        for j in range(16):
            if j in B or ax[i] != ay[j]:
                continue
            K = [j] if not B else [b ^ j ^ B[0] for b in B]
            if all(ax[a] == ay[b] for a, b in zip(J, K)) and rec(A + J, B + K):
                return True
        return False

    return rec([], [])


def groups(D):
    R = list(rotations())
    seen = defaultdict(list)
    reps = []

    @lru_cache(None)
    def identify(x):
        assert len(x) == 16 and grid(x)
        best = None
        for T in R:
            z = tuple(sum(x[i] * k for i, k in c) for c in T)
            assert all(t % 4 == 0 for t in z)
            y = tuple(t // 4 for t in z)
            h = tuple(sorted(map(abs, y), reverse=True))
            if best is None or h > best:
                best = h
                L = [y]
            elif h == best:
                L.append(y)
        for i in seen[best]:
            for y in L:
                if monomial(y, reps[i]):
                    return i
        j = len(reps)
        reps.append(L[0])
        seen[best].append(j)
        return j

    ids = [identify(x) for x in D]
    return reps, ids


def check_seven():
    # Odd squared norm requires eight half entries. Half the sign
    # patterns meet the grid condition, by flipping one such entry.
    a = [1] + [0] * 28
    for i in range(16):
        a = [
            sum(a[t - j * j] for j in range(-5, 6) if j % 2 == i % 2 and j * j <= t)
            for t in range(29)
        ]
    assert 15 * a[28] == 23224320


def get_weights(path):
    with lzma.open(path, "rt") as f:
        z = json.load(f)
    N = z["scale"]
    assert type(N) == int and N > 0
    C = {}
    for b in z["blocks"]:
        j = b["anchor"]
        W = b["basis"]
        A = b["gram"]
        assert all(type(u) == int for M in (W, A) for r in M for u in r)
        pd(A)
        print("anchor", j, "cells", len(W), "positive definite order", len(A))
        C[j] = mm(mm(W, A), list(zip(*W, strict=True)))
    assert set(C) == {2, 3}
    return N, C


def verify(stream, cert):
    check_seven()
    scale, B = get_weights(cert)
    n, g = map(int, stream.readline().split())
    assert g == 6
    D = []
    for i in range(n):
        a, b, *x = map(int, stream.readline().split())
        D.append(tuple(x))
    reps, ids = groups(D)
    assert len(reps) == 72
    u = [0] * len(reps)
    for k in range(g):
        j, q, *sizes = map(int, stream.readline().split())
        assert j == k and len(sizes) == q
        idx = 0
        if q:
            assert sum(sizes) == 2800321
        if k in B:
            assert len(B[k]) == q
            total = [[0] * q for _ in range(q)]
        for row in stream:
            if row.strip() == "-1":
                break
            if k not in B:
                continue
            i, j, t, r = map(int, row.split())
            assert 0 <= i < q and 0 <= j < q and 0 <= t < len(D) and r > 0
            total[i][j] += r
            u[ids[t]] += B[k][i][j] * r
            idx += 1
        if k in B:
            assert total == [[i * j for j in sizes] for i in sizes]
    assert not stream.read().strip()
    d = list(map(norm, reps))
    short = [i for i, z in enumerate(d) if z < 6 or z == 7]
    assert [d[i] for i in short] == [0, 2, 3, 4, 4, 5, 7]
    a, r, s, b, c, f, h = short
    assert wall(reps[b]) and not wall(reps[c])
    # Contacts of B, doubled once more as displacements.
    W = [
        i
        for i, x in enumerate(reps)
        if d[i] == 16 and all(z % 2 == 0 for z in x) and wall([z // 2 for z in x])
    ]
    assert len(W) == 1
    p = W[0]
    assert all(value <= 0 for i, value in enumerate(u) if i not in short + [p])
    assert u[b] == scale and u[c] == 120 * scale
    assert u[p] * 6000 > scale
    C = u[a] + scale + u[p]
    assert 1172 * scale < 1000 * C < 1173 * scale
    assert sum(u) == 256 * C
    # Relative to the coefficient at four, a loss below 0.088 at five
    # and a rebate above 0.00073 at seven.
    assert 0 < 125 * 4320 * u[f] < 11 * 2211840 * scale
    assert -100000 * 4320 * u[h] > 73 * 23224320 * scale
    print(
        "nonzero by squared norm", sorted(Counter(t for t, x in zip(d, u) if x).items())
    )
    print("mass factor", C / scale, "period price", u[p] / scale)
    print(
        "five and seven",
        u[f] * 4320 / (2211840 * scale),
        u[h] * 4320 / (23224320 * scale),
    )
    enc = json.dumps(sorted((z, k) for z, k in zip(d, u))).encode()
    print("sha256 of sorted norms and totals", hashlib.sha256(enc).hexdigest())
    print("PASS")


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        verify(
            f,
            sys.argv[2]
            if len(sys.argv) > 2
            else Path(__file__).with_name("weights.json.xz"),
        )
