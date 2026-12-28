"""Optional numerical search with a final exact projection onto the active equations."""

from math import comb
from scipy.optimize import linprog
from pathlib import Path
import numpy as np
from flint import fmpz_mat
import math, json
from scipy import sparse
import sys


def matrix(m):
    v = np.ones((m + 2, m + 2))
    for j in range(1, m + 1):
        for i in range(1, m + 1):
            v[i, j] = sum((-1) ** k * comb(i, k) * comb(m - i, j - k) for k in range(j + 1)) / comb(
                m, j
            )
    v[1:-1, -1] = 0
    v[-1, -1] = -1
    return v


def make(m):
    V = np.eye(1)
    Q = [()]
    for k in m:
        V = np.kron(V, matrix(k))
        Q = [p + (i,) for p in Q for i in range(k + 2)]
    s = np.array([sum(j if j <= k else k / 4 for j, k in zip(t, m)) for t in Q])
    M = np.array([np.prod([comb(k, i) if i <= k else 1 for k, i in zip(m, t)]) for t in Q], int)
    A = np.rint(V.T * M[None, :]).astype(np.int64)
    return Q, s, A, M


def get(m, gap=0.005):
    Q, s, A, M = make(m)
    X = A[s >= 4, 1:]
    L, n = X.shape
    T = X / M[None, 1:]
    d = np.r_[np.zeros(n), np.ones(n + L)]
    eq = d.copy()
    eq[:n] = 1
    eq[n:] = 0
    C = sparse.hstack([sparse.vstack([-sparse.eye(n), sparse.csr_matrix(T)]), sparse.eye(n + L)])
    v = linprog(
        -d,
        A_ub=C,
        b_ub=np.r_[np.zeros(n), -np.ones(L)],
        A_eq=eq[None, :],
        b_eq=[4095],
        bounds=[(0, None)] * n + [(0, gap)] * (n + L),
        options={"primal_feasibility_tolerance": 1.0e-9, "dual_feasibility_tolerance": 1.0e-9},
    )
    if not v.success:
        return print(m, v.message)
    z = v.x[:n]
    x = np.r_[1.0, z / M[1:]]
    ok = np.r_[True, z > gap * 0.01]
    J = 1 + T @ z > -gap * 0.01
    B = np.vstack([A[0].copy(), A[s >= 4][J]])[:, ok]
    B[0, 0] -= 4096
    H = fmpz_mat(B[:, ::-1].tolist())
    Y, den, rank = H.rref()
    y = Y.tolist()[:rank]
    I = [next(i for i, t in enumerate(row) if t != 0) for row in y]
    assert all(y[j][i] == den for j, i in enumerate(I))
    ix = np.where(ok)[0][::-1].tolist()
    for width in (256, 1024, 4096, 2**16, 2**20, 2**28, 2**40):
        vals = [round(width * x[j]) for j in ix]
        g = [a * int(den) for a in vals]
        for i, t in zip(I, y):
            g[i] = int(g[i] - sum(a * b for a, b in zip(t, vals)))
        b = [0] * len(Q)
        for i, T0 in zip(ix, g):
            b[i] = int(T0)
        c = math.gcd(*b) * (1 if b[0] > 0 else -1)
        b = [k // c for k in b]
        f = A.astype(object) @ np.array(b, dtype=object)
        if min(b) >= 0 and f[0] == 4096 * b[0] and max(f[s >= 4]) <= 0:
            print(
                m,
                n,
                sum(ok),
                sum(J),
                "rank",
                rank,
                "round",
                width,
                "diag",
                b[0],
                "max",
                max(b),
                "free",
                sum(f[s >= 4] < 0),
                "total",
                sum(a > 0 for a in b),
                flush=True,
            )
            return b
    print(
        "Failed", m, "min", min(b), "sum", f[0] - 4096 * b[0], "worst", max(f[s >= 4]), flush=True
    )


groups = [
    (i, j, 16 - i - j) for i in range(1, 6) for j in range(i, (16 - i) // 2 + 1) if (i, j) != (4, 4)
]
if __name__ == "__main__":
    rows = []
    for m in groups + [(4, 12), (8, 8)]:
        v = get(m) or get(m, 0.00005)
        if not v:
            raise RuntimeError(m)
        rows.append([m, v])
    Path(sys.argv[1]).write_text("[\n" + ",\n".join(json.dumps(a) for a in rows) + "\n]\n")
