"""Numerical facial reduction on H/2D8. The vanishing equations are imposed at the start."""

from basis import tables, norm
from allface import orbit
import twelve
from find import tri, exchange
import numpy as np
from scipy import sparse
import os, sys
import clarabel as cl


def make(k, width=8, mode=1):
    D, O = tables(k, width, mode)
    U, V, _ = twelve.face()
    F = twelve.single()[0]
    lookup = {}
    fixed = {}
    for d in D:
        i, j = sorted(map(orbit, d))
        fixed[d] = (i, j) in V
        lookup[d] = sum(0.5 * (F[a, i] * F[b, j] + F[b, i] * F[a, j]) for a, b in U if a or b)
    assert sum(sum(map(norm, d)) < 4 for d in D) == 8
    ordered = [D[0]] + [d for d in D[8:] if fixed[d]] + [d for d in D[8:] if not fixed[d]]
    idx = {d: i for i, d in enumerate(ordered)}
    A = []
    keys = []
    for ab, (base, T) in O.items():
        diag = np.sqrt(np.diag(T[D[0]]))
        norm0 = np.outer(diag, diag)
        M = sum(x * lookup[d] for d, x in T.items()) / norm0
        keep = [d for d in T if d in idx]
        ix = np.array([idx[d] for d in keep])
        Y = np.stack([T[d] / norm0 for d in keep])
        for W in exchange(base, ab):
            s, P = np.linalg.eigh(W.T @ M @ W)
            assert s[0] > -1.0e-6
            Q = W @ P[:, s < 1.0e-7]
            if Q.shape[1] == 0:
                continue
            R = Q.T @ Y @ Q
            i, j, d = tri(Q.shape[1])
            B = np.zeros((len(i), len(idx)))
            B[:, ix] = (R[:, i, j] * d).T
            B[abs(B) < 1.0e-9] = 0.0
            A.append(sparse.csr_matrix(B))
            keys.append((ab, Q, diag))
    A = sparse.vstack(A, format="csc")
    f = sum(fixed.values())
    assert all(not fixed[d] for d in D[1:8])
    print(
        "order",
        k,
        len(O),
        len(keys),
        sum(Q.shape[1] for a, Q, g in keys),
        "linear",
        A.shape,
        A.nnz,
        "fixed",
        f,
        flush=True,
    )
    return A, f, keys, ordered


def reduce(A, f):
    # column orthogonalize equality constraints mod identity column
    n = A.shape[1]
    S = A.T @ A
    s = np.sqrt(S.diagonal())
    s[s < 1.0e-8] = 1.0
    H = S.toarray() / np.outer(s, s)
    t, P = np.linalg.eigh(H[1:f, 1:f])
    print("rank", len(t), np.sum(t > 1.0e-9), t[t > 1.0e-9][0], flush=True)
    W = P[:, t > 1.0e-9] / np.sqrt(t[t > 1.0e-9])
    U = sparse.block_diag([[[1.0]], W, sparse.eye(n - f)], format="csc")
    s[0] = 1.0
    R = sparse.diags(1 / s) @ U
    return (A @ R).tocsc(), R, f - len(t) + W.shape[1]


def solve(k, wd, margin=1.0, orth=0, reg=1.0e-10):
    A, f, K, D = make(k, int(os.getenv("WIDTH", "8")), int(os.getenv("MODE", "1")))
    sizes = [Q.shape[1] for ab, Q, diag in K]
    m = sum(sizes)
    if orth:
        A, T, f = reduce(A, f)
        scale = np.ones(A.shape[1])
    else:
        scale = np.sqrt(np.maximum(1, (A.T @ A).diagonal()))
        scale[0] = 1.0
        T = sparse.diags(1 / scale)
        A = A @ T
    n = A.shape[1]
    ct = [cl.PSDTriangleConeT(d) for d in sizes]
    I = A[:, 0].toarray().ravel()
    S = sparse.eye(n, format="csc")[f:, :]
    if n > f:
        ct.append(cl.NonnegativeConeT(n - f))
    weights = I @ A
    weights[f:] += margin
    price = float(os.getenv("PRICE", "0"))
    if price:
        per = D.index(((0,) * 8, (0,) * 6 + (4, 4)))
        g = np.zeros(len(D))
        g[0] = 1
        g[per] = -1
        g = T.T @ g
        B = sparse.vstack([-A, -S, -sparse.csr_matrix(g.reshape(1, -1))], format="csc")
        ct.append(cl.NonnegativeConeT(1))
    else:
        B = sparse.vstack([-A, -S, -sparse.csr_matrix(weights.reshape(1, -1) / m)], format="csc")
        ct.append(cl.ZeroConeT(1))
    b = np.zeros(B.shape[0])
    b[-1] = -1
    q = np.zeros(n)
    q[0] = 1.0
    if price:
        q -= price * weights
    settings = cl.DefaultSettings()
    settings.max_threads = 1
    settings.verbose = bool(os.getenv("VERBOSE", ""))
    settings.chordal_decomposition_enable = False
    settings.static_regularization_constant = reg
    settings.tol_gap_abs = 1.0e-10
    settings.tol_gap_rel = 1.0e-9
    settings.tol_feas = 1.0e-10
    settings.max_iter = 200
    solver = cl.DefaultSolver(sparse.csc_matrix((n, n)), q, B, b, ct, settings)
    sol = solver.solve()
    print(sol.status, sol.iterations, sol.obj_val, sol.obj_val_dual, sol.solve_time, flush=True)
    z = np.array(sol.z)
    t = price if price else z[-1] / m
    X = z[: len(I)] + t * I
    slack = A.T @ X
    slack[0] -= 1
    if price:
        slack += g * z[-1]
    print("implied Gram", t, np.max(abs(slack[:f])), np.max(slack[f:]), flush=True)
    np.savez(wd + str(k) + ".npz", y=T @ np.array(sol.x), t=t, X=X, price=(z[-1] if price else 0.0))


if __name__ == "__main__":
    for k in sys.argv[1:]:
        solve(
            int(k),
            os.getenv("WD", "test"),
            float(os.getenv("SLACK", "1.")),
            int(os.getenv("ORTH", "0")),
            float(os.getenv("REG", "1.e-10")),
        )
