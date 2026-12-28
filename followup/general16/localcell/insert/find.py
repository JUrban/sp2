from itertools import combinations
from functools import reduce
from operator import xor
import numpy as np
from scipy.optimize import linprog


def poss(p, q, A=1.2, m=3):
    I = range(16)
    E = np.eye(17)
    a = E[0]
    o = E[-1]
    U = np.sum(E[:16], axis=0)
    L = [o, *E[:16], A * o - a]
    for k in (3, 5, 6):
        for v in combinations(range(1, 16), k):
            if reduce(xor, v) != 0:
                continue
            R = E[list(v)].sum(0)
            L.append((a if k == 3 else 3 * o - a if k == 5 else 3 * o) - R)
    for k in range(m + 1):
        for v in combinations(I, k):
            h = q ^ reduce(xor, v, 0)
            b = p ^ (k % 2)
            X = U - 2 * E[list(v)].sum(0)
            if not h and not b:
                L.append(4 * a - X)
            if b and h not in v:
                L.append(6 * o - X - 2 * E[h])
    return np.array(L)


def basis(axes):
    # axes=0,1,2,.. span of all fixed
    H = 1 << axes

    def cat(i):
        return min(i, H)

    def pair(i, j):
        i, j = sorted([i, j])
        return (cat(i), cat(j), cat(i ^ j))

    T = (
        [("c",)]
        + [("a", cat(i)) for i in range(16)]
        + [("p", pair(i, j)) for i in range(16) for j in range(i, 16)]
    )
    R = list(dict.fromkeys(T))
    B = np.zeros((len(R), 17, 17))
    B[0, -1, -1] = 1
    for i in range(16):
        k = R.index(("a", cat(i)))
        B[k, i, -1] = B[k, -1, i] = 1
        for j in range(16):
            B[R.index(("p", pair(i, j))), i, j] = 1
    return B


def solve(L, axes=0, quiet=False):
    B = basis(axes)
    obj = B[:, :16, :16].trace(axis1=1, axis2=2)
    for i, w in [(0, 1), (1, 0.5), (2, 0.5), (3, 0)]:
        obj += 0.02 * (B[:, i, i] - 2 * w * B[:, i, 16] + w * w * B[:, 16, 16])
    I, J = np.triu_indices(18)
    C = L[:18] @ B @ L[:18].T
    A = C[:, I, J].T
    for it in range(120):
        res = linprog(-obj[1:], A_ub=-A[:, 1:], b_ub=A[:, 0], bounds=(-20, 20), method="highs-ds")
        if not res.success:
            return res.message
        X = np.tensordot(np.r_[1, res.x], B, axes=1)
        M = L @ X @ L.T
        v = M.min(1)
        if not quiet:
            print("step", it, -res.fun, len(A), min(v))
        if min(v) > -1e-8:
            h = np.where(res.ineqlin.marginals < -1e-8)[0]
            nz = [(int(I[i]), int(J[i]), -res.ineqlin.marginals[i]) for i in h]
            return -res.fun + obj[0], X, nz
        u = np.where(v < -1e-8)[0]
        w = M[u, :].argmin(1)
        D = np.einsum("mi,kij,mj->mk", L[u], B, L[w], optimize=True)
        _, k = np.unique(D.round(10), axis=0, return_index=True)
        A = np.vstack([A, D[k]])
        I = np.r_[I, u[k]]
        J = np.r_[J, w[k]]
    return None


def ordered(order):
    E = np.eye(17)
    return [
        E[i] - E[j] for m, i in enumerate(order) for j in range(1, 16) if j not in order[: m + 1]
    ]


import sympy as sp
import json
from pathlib import Path


def recover(p, q):
    d = max(2, q.bit_length())
    L = np.vstack([poss(p, q, 148 / 125), ordered([1, 2])])
    r, X, nz = solve(L, d, True)
    R = L.copy()
    R[17] *= 125
    R = R.round().astype(np.int64)
    B = basis(d).astype(np.int64)
    obj = B[:, :16, :16].trace(axis1=1, axis2=2) * 200
    for i, w in enumerate((2, 1, 1, 0)):
        obj += 4 * B[:, i, i] - 4 * w * B[:, i, 16] + w * w * B[:, 16, 16]
    obj = -obj
    obj[0] += 600
    V = [R[i] @ B @ R[j] for i, j, z in nz]
    A = sp.Matrix(np.array(V).T)
    y = sp.Matrix(obj)
    x = sp.linsolve((A[1:, :], y[1:, :]))
    sol = sp.Matrix(list(x)[0])
    assert not sol.free_symbols and min(sol) >= 0
    rest = y - A * sol
    assert min(rest) >= 0 and max(rest[1:]) == 0
    data = [(i, j, m) for (i, j, _), m in zip(nz, sol)] + [(0, 0, rest[0])]
    print(p, q, len(nz), rest[0] / 200)
    return [[str(v / 200), R[i].tolist(), R[j].tolist()] for i, j, v in data if v]


if __name__ == "__main__":
    lines = []
    for p in (0, 1):
        for q in range(5):
            for w, a, b in recover(p, q):
                lines.append(json.dumps([p, q, w, a, b], separators=(",", ":")))
    Path("products.jsonl").write_text("\n".join(lines) + "\n")
