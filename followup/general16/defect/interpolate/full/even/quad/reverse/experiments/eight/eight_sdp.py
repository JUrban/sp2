from itertools import combinations_with_replacement, permutations
import numpy as np
import cvxpy as cp
from scipy.sparse import coo_matrix
import sys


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
    from eight import stars

    all_s = stars(np.r_[z, 4])
    con += [edge[0] == 8]
    for h0, t0 in enumerate(z):
        rr = np.array([v[:m] for t, v in all_s if t == t0])
        r0 = cp.Variable(len(rr), nonneg=True)
        kk = (i == h0) & (j == 0)
        V = coo_matrix((np.ones_like(k[kk]), (k[kk], r[kk])), shape=(m, len(a))).tocsc()
        con += [cp.sum(r0) == edge[h0], rr.T @ r0 == V @ T]
    obj = edge[z == 0.5][0]
    prob = cp.Problem(cp.Minimize(obj), con)
    print("solve", flush=True)
    v = prob.solve(
        solver="CLARABEL", max_iter=120, tol_gap_abs=1e-8, tol_gap_rel=1e-9, tol_feas=1e-9
    )
    print(prob.status, prob.solver_stats.num_iters, v, flush=True)
    if edge.value is None:
        return
    print("edges", list(zip(z.round(4).tolist(), edge.value.round(6).tolist())), flush=True)
    return z, tri, edge.value, T.value, con


if __name__ == "__main__":
    n = int(sys.argv[1])
    k = int(sys.argv[2])
    d = int(sys.argv[3])
    z = [-3, -2, -1, 0, 0.5, 1, 2]
    if k == 1:
        z.insert(2, -1.5)
    if k == 2:
        z = [-3, -2, -1.75, -1.5, -1.25, -1, 0, 0.25, 0.5, 0.75, 1, 2]
    build(z, d, 21, n)
