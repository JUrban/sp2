"""Exploratory torus moment cones. All SDP values are numerical."""

import numpy as np
from itertools import combinations
from functools import lru_cache
import sys
import os
from collections import defaultdict, Counter


def equivalent(a, b):
    # Can a signed affine permutation with even, zero-sum mask send a to b?
    # Input small integer tuples of equal absolute-value profile.
    A = list(map(abs, a))
    B = list(map(abs, b))
    C = Counter(A)
    order = sorted(range(16), key=lambda x: C[A[x]])

    def rec(L, R):
        if len(L) == 16:
            z = 0
            span = {0}
            for i, j in zip(L, R):
                if A[i] == 0:
                    span |= {v ^ j ^ 16 for v in span}
                elif a[i] != b[j]:
                    z ^= j ^ 16
            return z in span
        i = next(i for i in order if i not in L)
        T = [i] if not L else [i ^ x ^ L[0] for x in L]
        w = [A[x] for x in T]
        for j in range(16):
            if j in R or B[j] != w[0]:
                continue
            S = [j] if not R else [j ^ x ^ R[0] for x in R]
            if [B[x] for x in S] == w and rec(L + T, R + S):
                return True
        return False

    return rec([], [])


def partition(W):
    a = np.loadtxt("charts", dtype=np.int16).reshape(135, 16, 16)
    v = []
    names = []
    buckets = defaultdict(list)

    @lru_cache(None)
    def identify(w):
        R = np.array(w, dtype=np.int16) @ a
        assert np.all(R % 4 == 0)
        R = R // 4
        S = np.sort(abs(R), axis=1)[:, ::-1]
        k = max(map(tuple, S.tolist()))
        for i in np.flatnonzero(np.all(S == k, axis=1)):
            for j in buckets[k]:
                if equivalent(v[j], tuple(R[i].tolist())):
                    return j
        i = np.flatnonzero(np.all(S == k, axis=1))[0]
        j = len(v)
        buckets[k].append(j)
        u = tuple(R[i].tolist())
        v.append(u)
        n = sum(x * x for x in u) // 4
        names.append(f"{n}/{sum(names[l].startswith(str(n) + '/') for l in range(j))}")
        return j

    ids = np.array([identify(tuple(w)) for w in W.tolist()])
    return np.array(v), ids, names


def get(path, limit):
    with open(path) as f:
        n, h = map(int, f.readline().split())
        points = np.array([list(map(int, f.readline().split()))[2:] for _ in range(n)])
        data = []
        for k in range(h):
            u, v, *a = map(int, f.readline().split())
            assert u == k and v == len(a)
            if v > limit or v == 0:
                for line in f:
                    if line.startswith("-"):
                        break
                continue
            L = []
            for line in f:
                if line.startswith("-"):
                    break
                L.append(line)
            M = np.fromstring(" ".join(L), sep=" ", dtype=np.int64).reshape(-1, 4)
            data.append((path + str(k), np.array(a), M))
    return points, data


def load(paths, limit):
    blocks = []
    P = []
    n = 0
    for p in paths:
        X, H = get(p, limit)
        P.append(X)
        for label, a, M in H:
            M[:, 2] += n
            blocks.append((label, a, M))
        n += len(X)
    Q = np.concatenate(P)
    V, ids, names = partition(Q)
    tables = {}
    for l, a, A in blocks:
        q = len(a)
        i, j, h, m = A.T
        B = np.zeros((len(a), len(a), len(V)), dtype=np.int64)
        np.add.at(B, (i, j, ids[h]), m)
        assert np.array_equal(B.sum(2), np.outer(a, a))
        assert np.array_equal(B.transpose(1, 0, 2), B)
        tables[l] = B
        print(l, q, int(a.sum()), "classes", ((B != 0).any((0, 1))).sum(), flush=True)
    return V, names, tables


def membership(V):
    f, b = [], []
    for u in V:
        f.append([(u[0] ^ u[j]) & 1 for j in [1, 2, 4, 8]])
        w = 0
        for i, z in enumerate(u):
            if z & 2:
                w ^= i
        b.append(w)
    return (~np.array(f).any(axis=1)) & (np.array(b) == 0)


def solve(V, names, tables, alpha):
    import cvxpy as cp

    n = (V * V).sum(1) // 4
    L = membership(V)
    print("orbit count", Counter(n.tolist()))
    print("contacts", [(t, v.tolist()) for k, t, v in zip(n, names, V) if k == 4])
    assert [int((n == i).sum()) for i in (0, 2, 3, 4, 5)] == [1, 1, 1, 2, 1]
    # The variable r is density relative to Barnes-Wall.
    r = cp.Variable()
    c = cp.Variable(len(n))
    F = [c[n == 0] == 1, c[n == 2] == 0, c[n == 3] == 0, c >= 0, c <= 1]
    price = 1 * L + 120 * (~L)
    if alpha < 0:
        F.append(c[n == 5] == 0)
    if alpha != -2:
        F.append(
            price[n == 4] @ c[n == 4] + 512 * max(alpha, 0) * cp.sum(c[n == 5]) <= 1
        )
    for l, B in tables.items():
        m = len(B)
        a = np.sqrt(np.diag(B.sum(2)))
        scale = np.sqrt(np.outer(a, a))
        K = (B / scale[:, :, None]).reshape(-1, len(n))
        F += [cp.reshape(K @ c, (m, m), order="C") - (r / 256) * scale >> 0]
    p = cp.Problem(cp.Maximize(r), F)
    z = p.solve(
        solver="CLARABEL",
        tol_gap_abs=1.0e-9,
        tol_gap_rel=1.0e-9,
        tol_feas=1.0e-9,
        max_iter=150,
        verbose=False,
    )
    print("result", alpha, p.status, z, flush=True)
    if c.value is not None:
        print(
            " ".join(
                t + "=" + str(round(x, 8))
                for t, x in zip(names, c.value)
                if abs(x) > 1.0e-8 and int(t.split("/")[0]) <= 6
            )
        )
        np.savez("primal" + str(alpha), r=r.value, c=c.value, V=V)


if __name__ == "__main__":
    paths, lim = sys.argv[1:3]
    V, names, T = load(paths, int(lim))
    np.savez("tables" + paths + lim, V=V, names=names, **T)
    print("orbit reps", len(V), flush=True)
    for s in sys.argv[3:]:
        solve(V, names, T, float(s))
