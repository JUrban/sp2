"""Solve the moment dual, with a shifted objective and smaller swap blocks."""

from sos import tables, norm
import numpy as np
from scipy import sparse
import clarabel as cl
import os


def exchange(base, ab):
    n = len(base)
    if ab[0] != ab[1]:
        yield np.eye(n)
        return
    for sign in [1, -1]:
        Q = []
        for i, (r, s) in enumerate(base):
            if r < s or (sign == 1 and r == s):
                j = base.index((s, r))
                v = np.zeros(n)
                v[i] = 1
                v[j] = sign
                Q.append(v / np.linalg.norm(v))
        if Q:
            yield np.stack(Q, axis=1)


def tri(n):
    j, i = np.tril_indices(n)
    return i, j, np.sqrt(1 + (i != j).astype(float))


def shifts(D, out, scale=0.0, adjust=1.0):
    h = sum(sum(map(norm, d)) < 4 for d in D)
    I = {d: i + 1 for i, d in enumerate(D[h:])}
    n = len(I) + 1
    I[D[0]] = 0
    M = []
    b = []
    ctype = []
    keys = []
    for ab, (base, T) in out.items():
        diag = np.sqrt(np.diag(T[D[0]]))
        X = np.array([T[d] for d in T]) / np.outer(diag, diag)
        ci = np.array([I[d] for d in T if d in I])
        for W in exchange(base, ab):
            Z = W.T @ X @ W
            size = W.shape[1]
            ix, iy, sd = tri(size)
            B = Z[:, ix, iy] * sd
            B[np.abs(B) < 1e-10] = 0
            c = np.array([d in I for d in T])
            t = np.array([d in I and I[d] > 0 for d in T])
            Y = np.zeros((len(ix), n))
            Y[:, ci] = B[c].T
            M.append(sparse.csc_matrix(Y))
            b.append(-B[~t].sum(axis=0))
            ctype.append(cl.PSDTriangleConeT(size))
            keys.append((ab, W, diag))
    mat = sparse.vstack(M, format="csc")
    w = np.maximum(1, np.sqrt(np.asarray(mat.power(2).sum(axis=0)).ravel())) ** scale
    w[0] = 1
    A = sparse.vstack(
        [-mat @ sparse.diags(1 / w), -sparse.eye(n, format="csc")[1:, :] * adjust], format="csc"
    )
    b = np.concatenate(b + [w[1:] * adjust])
    ctype.append(cl.NonnegativeConeT(n - 1))
    return A, b, ctype, w, keys


def recover(z, keys, out):
    pos = 0
    V = {k: np.zeros((len(base), len(base))) for k, (base, T) in out.items()}
    for ab, W, r in keys:
        d = W.shape[1]
        i, j, s = tri(d)
        X = np.zeros((d, d))
        X[i, j] = X[j, i] = z[pos : pos + len(i)] / s
        V[ab] += W @ X @ W.T
        pos += len(i)
    return V


def evaluate(V, y, D, out):
    S = {d: 0 for d in D}
    C = {d: 1.0 for d in D}
    C.update(dict(zip(D[len(D) - len(y) + 1 :], 1 - np.maximum(y[1:], 0))))
    tau = 0
    low = 0
    trloss = 0
    for ab, (base, T) in out.items():
        s = np.sqrt(np.diag(T[D[0]]))
        V0 = V[ab]
        A = sum(C[d] * x for d, x in T.items()) / np.outer(s, s)
        tau = max(tau, np.linalg.eigvalsh(A)[-1])
        low = min(low, np.linalg.eigvalsh(V0)[0])
        U = V0 / np.outer(s, s)
        for d, x in T.items():
            S[d] += np.sum(x * U)
    trloss = sum(max(0, v) for d, v in S.items() if sum(map(norm, d)) >= 4)
    print(
        "moment",
        tau,
        "SOS",
        sum(S.values()) / (S[D[0]] + trloss),
        "trace",
        S[D[0]],
        "excess",
        trloss,
        "min",
        low,
        flush=True,
    )
    return tau, S


def solve(
    k, name="moment", scale=0, adjust=1, reg=1e-9, verbose=False, solve_method="auto", maxsteps=150
):
    D, out = tables(k)
    A, b, K, w, keys = shifts(D, out, scale, adjust)
    print(k, A.shape, A.nnz, scale, adjust, reg, flush=True)
    n = len(w)
    p = cl.DefaultSettings()
    p.verbose = verbose
    p.max_threads = 1
    p.max_iter = maxsteps
    p.tol_gap_abs = 1e-8
    p.tol_gap_rel = 1e-10
    p.tol_feas = 1e-10
    p.static_regularization_constant = reg
    p.direct_solve_method = solve_method
    p.chordal_decomposition_enable = False
    q = np.zeros(n)
    q[0] = 1
    solver = cl.DefaultSolver(sparse.csc_matrix((n, n)), q, A, b, K, p)
    sol = solver.solve()
    print(sol.status, sol.iterations, sol.obj_val, sol.obj_val_dual, sol.solve_time, flush=True)
    V = recover(np.asarray(sol.z), keys, out)
    y = np.asarray(sol.x) / w
    y[1:] += 1
    np.savez(name + str(k) + ".npz", y=y, **{str(k): x for k, x in V.items()})
    return evaluate(V, y, D, out)


if __name__ == "__main__":
    import sys

    for k in sys.argv[1:]:
        solve(
            int(k),
            os.getenv("WD", "moment"),
            float(os.getenv("SCALE", "0")),
            float(os.getenv("ADJUST", "1")),
            float(os.getenv("REG", "1e-9")),
            os.getenv("VERBOSE", "") != "",
            os.getenv("MODE", "auto"),
            int(os.getenv("STEPS", "150")),
        )
