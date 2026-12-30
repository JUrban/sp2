from itertools import combinations_with_replacement, permutations
import numpy as np
import cvxpy as cp
from scipy.sparse import coo_matrix
import sys
import time


def pol(n, t, k):
    a, b = np.ones_like(t), t
    if not k:
        return a
    for j in range(1, k):
        a, b = b, ((2 * j + n - 2) * t * b - j * a) / (n - 2 + j)
    return b


def build(z, deg=8, lp=21, N=4320, cap=None):
    m = len(z)
    z = np.array(z)
    x = z / 4
    mat = list(combinations_with_replacement(range(m), 3))
    tri = np.array(mat)
    a, b, c = x[tri].T
    ok = 1 - (a * a + b * b + c * c) + 2 * a * b * c >= -1e-10
    tri = tri[ok]
    a, b, c = z[tri].T
    print("labels", m, "triples", len(a), flush=True)
    g = np.array([(r, *u) for r, row in enumerate(tri) for u in set(permutations(row))])
    r, i, j, k = g.T
    # simplex feasible triples
    all0 = np.where(x == -1)[0]
    l0 = len(all0)
    edge = cp.Variable(m, nonneg=True)
    T = cp.Variable(len(tri), nonneg=True)
    ds = np.interp(z, [-4, -3, -2, -1, 0, 1, 2], [1, 1, 280, 1024, 1710, 1024, 280]) ** -0.5
    con = [cp.sum(edge) == N - 1]
    for d in range(1, lp + 1):
        con += [1 + pol(16, x, d) @ edge >= 0]
    p = x[k] - x[i] * x[j]
    h = np.sqrt((1 - x[i] ** 2) * (1 - x[j] ** 2))
    t = p / np.where(h > 0, h, 1)
    for d in range(deg + 1):
        R = coo_matrix((pol(15, t, d), (m * i + j, r)), shape=(m * m, len(a))).tocsc()
        M = cp.reshape(R @ T, (m, m), order="C") + cp.diag(edge)
        if d == 0:
            con += [cp.sum(M, axis=1) == (N - 1) * edge]
        M = cp.multiply(M, ds[:, None] * ds[None, :])
        if not d:
            V = cp.reshape(cp.multiply(edge, ds), (m, 1), order="C")
            M = cp.bmat([[np.ones((1, 1)), V.T], [V, M]])
        else:
            M = M[l0:, l0:]
        con += [M >> 0]
    if cap is not None:
        con += [edge[x <= -0.75] @ (-z[x <= -0.75] - 2.9) <= cap]
    obj = edge[0]
    prob = cp.Problem(cp.Minimize(obj), con)
    print("solve", flush=True)
    v = prob.solve(
        solver="CLARABEL", max_iter=120, tol_gap_abs=1e-8, tol_gap_rel=1e-9, tol_feas=1e-9
    )
    print(prob.status, prob.solver_stats.num_iters, v, flush=True)
    if edge.value is None:
        return
    print("edges", list(zip(z.round(4).tolist(), edge.value.round(6).tolist())), flush=True)
    print(
        "dims",
        [
            (M.dual_value.shape[0], np.round(np.linalg.eigvalsh(M.dual_value)[-3:], 7))
            for M in con
            if type(M).__name__ == "PSD"
        ],
    )
    return z, tri, edge.value, T.value, con


if __name__ == "__main__":
    nm = int(sys.argv[1])
    m = int(sys.argv[2]) if len(sys.argv) > 2 else nm
    zg = np.r_[
        np.linspace(-4, -3, m + 1), np.linspace(-2, -1, nm + 1), np.linspace(0, 1, nm + 1), 2.0
    ]
    res = build(zg, int(sys.argv[3]) if len(sys.argv) > 3 else 8)
    if res:
        z, t, u, v, c = res
        np.savez(f"pr{nm}_{m}.npz", z=z, t=t, u=u, v=v)
