"""Optional rational certificate generator. Run in a separate working directory."""

import sys
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
import sympy as sp

sys.path.insert(0, str(Path(__file__).parent.parent / "insert"))
from find import poss, ordered, basis


def goals(B):
    e = np.eye(17, dtype=int)
    z = 2 * e[0] + e[16]
    h = e[1:16].sum(0) - z
    return h @ B @ e[16], B[:, :16, :16].trace(axis1=1, axis2=2) - 2 * z @ B @ e[16]


def solve(L, axes=0, quiet=False):
    B = basis(axes)
    obj, eq = goals(B)
    I, J = np.triu_indices(18)
    C = L[:18] @ B @ L[:18].T
    A = C[:, I, J].T
    for it in range(120):
        res = linprog(
            -obj[1:],
            A_ub=-A[:, 1:],
            b_ub=A[:, 0],
            A_eq=eq[None, 1:],
            b_eq=-eq[:1],
            bounds=(-60, 60),
            method="highs-ds",
        )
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


def recover(p, q):
    d = max(2, q.bit_length())
    L = poss(p, q, 2.5)
    L[:, 0] += 2 * L[:, -1] * (L[:, -1] >= 3) / 3
    L[:, -1] -= 2 * L[:, -1] * (L[:, -1] >= 3) / 3
    L = np.vstack([L, ordered([1, 2])])
    r, X, nz = solve(L, d, True)
    R = L.copy()
    R[17] *= 2
    R = R.round().astype(np.int64)
    B = basis(d).astype(np.int64)
    obj, eq = goals(B)
    A = sp.Matrix(np.array([R[i] @ B @ R[j] for i, j, z in nz] + [eq]).T)
    y = -sp.Matrix(obj)
    sol = sp.Matrix(list(sp.linsolve((A[1:, :], y[1:, :])))[0])
    assert not sol.free_symbols and min(sol[:-1]) >= 0
    rest = y - A * sol
    assert min(rest) >= 0 and max(rest[1:]) == 0
    data = [(i, j, m) for (i, j, _), m in zip(nz, sol)] + [(0, 0, rest[0])]
    print(p, q, len(nz), rest[0], sol[-1])
    return [p, q, str(sol[-1]), [[str(v), R[i].tolist(), R[j].tolist()] for i, j, v in data if v]]


if __name__ == "__main__":
    with open("sums.jsonl", "w") as f:
        for p in (0, 1):
            for q in range(5):
                print(json.dumps(recover(p, q), separators=(",", ":")), file=f)
