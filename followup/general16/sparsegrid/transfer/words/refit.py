"""Optional numerical price search. Verify its output with check.cpp."""

import numpy as np
from itertools import permutations, product, combinations
import ctypes as ct, sys, warnings
from fractions import Fraction as F
import math
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

warnings.filterwarnings("ignore", message="Unrecognized options detected:")
W = np.array([v for v in product([1, -1], repeat=8) if np.prod(v) == -1])
J = np.vstack([np.eye(8), -np.eye(8)]).astype(int)
C = ((W < 0) @ (1 << np.arange(8))).astype(np.int32)


def partitions():
    t = set()
    for p in permutations(range(1, 8)):
        X = np.r_[0, p]
        # Permute indices
        q = sorted(
            sum(
                (int(h) & 1) << i
                for i, h in enumerate([(bin(j & k).count("1") + s) & 1 for k in X])
            )
            for j in range(8)
            for s in (0, 1)
        )
        t.add(tuple(q))
    assert len(t) == 30
    return np.array(sorted(t), np.int32)


H = partitions()
Z = np.array(
    [
        np.argmin(np.array([int(a ^ b).bit_count() for a in C for b in F]).reshape(-1, 16), axis=1)
        for F in H
    ],
    np.int32,
)
assert all((np.bincount(h) == 8).all() for h in Z)
lib = ct.CDLL("./cw.so")
lib.clique.argtypes = [ct.c_void_p] * 5
lib.clique.restype = ct.c_double


def price(w):
    a = ct.c_long(0)
    u = np.zeros(128, np.int32)
    w = np.ascontiguousarray(w, dtype=float)
    b = lib.clique(w.ctypes.data, u.ctypes.data, C.ctypes.data, Z.ctypes.data, ct.byref(a))
    j = np.where(u)[0]
    assert abs(b - w @ u) < 1.0e-6
    assert np.triu(W[j] @ W[j].T, 1).max(initial=0) <= 0
    return b, j, a.value


def solve(P, moment=32, steps=250):
    P = np.array(P)
    h = P[:, :8]
    a = P[:, 8:]
    xr = np.unique(W @ h.T, axis=0, return_inverse=True)[1]
    X, idx, inv, cnt = np.unique(xr, return_index=True, return_inverse=True, return_counts=True)
    tx, iw, tw, cw = np.unique(
        J @ a.T, return_index=True, return_inverse=True, return_counts=True, axis=0
    )
    q = len(cw)
    n = len(X)
    t = (W[idx] @ h.T)[:, None, :] + 2 * tx
    price0 = np.where(
        np.max(t, axis=2) > 2, -1.0, 1.0 + np.sum((t == 0) | (t == -4), axis=2) / moment
    )
    offset = np.arange(n) * q

    def ind(i, k):
        return n + q + i * q + k

    # Variables word price h_i, signed capacity M_j, and per slot prices z_ij
    count = ind(n, 0)
    ws = np.r_[cnt, cw, np.zeros(q * n)]

    def ux(k):
        return n + k

    def row(m, r):
        a, b = zip(*m)
        D.append(np.array(a))
        V.append(np.array(b))
        B.append(r)

    D = []
    V = []
    B = []
    for i in range(n):
        for j, k in set(tuple(sorted((tw[j], tw[j + 8]))) for j in range(8)):
            row([(ind(i, j), 1), (ind(i, k), 1), (i, -1)], 0)

    def add(j, x):
        l, k = np.unique(inv[x], return_counts=True)
        row([(ux(j), -1)] + [(ind(i, j), -w) for i, w in zip(l, k)], -k @ price0[l, j])

    # seed frame codes
    for j in range(q):
        seen = set()
        for part in Z[:10]:
            for k in range(16):
                z = np.flatnonzero((part == k) & (price0[inv, j] > 0))
                b = tuple(np.bincount(inv[z]))
                if len(z) and b not in seen:
                    add(j, z)
                    seen.add(b)
    for step in range(steps):
        A = coo_matrix(
            (
                np.concatenate(V),
                (np.repeat(np.arange(len(D)), [len(r) for r in D]), np.concatenate(D)),
            ),
            (len(D), count),
        )
        res = linprog(
            ws,
            A_ub=A,
            b_ub=B,
            method="highs-ds",
            options={"threads": 1, "dual_feasibility_tolerance": 1.0e-8},
        )
        assert res.success, res
        w = res.x
        val = res.fun
        ns = 0
        bad = 0
        upper = val
        for j in range(q):
            p = price0[inv, j] - w[ind(inv, j)]
            z, b, s = price(p)
            ns += s
            err = z - w[ux(j)]
            if err > 1.0e-7:
                add(j, b)
                bad += 1
                upper += cw[j] * err
        if not bad:
            return val, (w, price0, tw, inv, cnt, cw)
    raise ArithmeticError("column generation limit")


D = np.array(([1] * 4 + [0] * 4) * 2)
A = np.array([1] * 8 + [0] * 8)


def types():
    yield "D", D[None]
    for j in range(3):
        R = D.copy()
        R[:4] = -1
        R[:j] = 1
        R[8] = (-1) ** j
        yield f"AD{j}", np.stack((R, A))
    for i, j in product([-1, 0, 1], repeat=2):
        if i + j > 0 or i > j:
            continue
        B = np.zeros(16, dtype=int)
        B[4 if i == 0 else 0] = 2 * (i or 1)
        B[12 if j == 0 else 8] = 2 * (j or 1)
        yield f"BD{i}{j}", np.stack((B, D))
    for a, b in [(0, 0), (0, 4), (4, 4), (2, 2)]:
        for s, t in product(range(a + 1), range(b + 1)):
            if s + t < (a + b) // 2 or (a == b and s > t) or (a == b == 4 and (s + t) % 2):
                continue
            M = D.copy() * 0
            for i, k, z in [(0, a, s), (8, b, t)]:
                M[i : i + k] = 1
                M[i : i + z] = -1
                M[i + 4 : i + 8 - k] = 1
            if (s + t) % 2:
                M[4] = -1
            assert M @ M == 8 and M @ D <= 0 and M.sum() % 4 == 0
            yield f"DD{a}{b}{s}{t}", np.stack((D, M))
            if a == b == 0:
                M[[4, 12]] *= -1
                yield "DD0000o", np.stack((D, M))


def fit(P):
    val, (p, e, t, r, n, c) = solve(P)
    # convert to rationals
    sol = [F(f).limit_denominator(10**5) for f in p]
    d = math.lcm(32, *(f.denominator for f in sol))
    q = len(c)
    m = len(n)
    M = [int(x * d) for x in sol[m : m + q]]
    w = np.array([int(x * d) for x in sol[m + q :]], dtype=object).reshape(m, q)
    z = w[r[:, None], t]
    assert all(x >= 0 for x in z.ravel())
    upper = sum((z[:, :8] + z[:, 8:]).max(1)) + sum(M[i] for i in t)
    return val, d, upper, z


def refit(P, name):
    print(len(P), *P.ravel())
    _, d, _, z = fit(P)
    print(d, *z.ravel())
    if name == "DD2211":
        # Both blocks agree, so the first certificate suffices in reverse order.
        assert np.array_equal(P[:, :8], P[:, 8:])
        r = np.argmax(W[:, ::-1] @ W.T, 1)
        j = np.r_[7:-1:-1, 15:7:-1]
        z = z[r[:, None], j]
    else:
        _, d, _, z = fit(P[:, ::-1])
    print(d, *z.ravel())


if __name__ == "__main__":
    items = sorted(types())
    print(len(items))
    for name, P in items:
        print(name, file=sys.stderr, flush=True)
        refit(P, name)
