"""Numerical dual search on the reduced face."""

from cells import np, sys, membership
import cvxpy as cp
import os


def data(path, L):
    f = np.load(path)
    g = np.load("face" + path)
    V = f["V"]
    d = (V * V).sum(1) // 4
    bk = {}
    for k in g.files:
        if k not in ("w", "scale") and (L == "" or k in L):
            H = g[k]
            B = f[k].transpose(2, 0, 1)
            M = H.T @ B @ H
            bk[k] = M
    pos = g["w"] != -g["scale"] // 256
    assert list(d[:6]) == [0, 2, 3, 4, 4, 5]
    b = membership(V)
    assert b[3] and not b[4]
    idx = np.array(
        [
            i
            for i in np.where(d == 16)[0]
            if not np.any(V[i] % 2) and membership(V[i, None, :] // 2)[0]
        ]
    )
    assert len(idx) == 1
    return V, d, pos, int(idx[0]), bk


def search(path, L, obj):
    V, d, pos, k, bk = data(path, L)
    S = {}
    C = {}
    val = 0
    lam = cp.Variable()
    D = []
    Q = []
    X = []
    for z, B in bk.items():
        n = B.shape[1]
        G = np.linalg.cholesky(B[0].astype(float))
        R = np.linalg.inv(G)
        S[z] = R
        C[z] = cp.Variable((n, n), symmetric=True)
        M = R @ B @ R.T
        D += [C[z] >> lam * np.eye(n)]
        Q.append(M.reshape(len(V), -1))
        X.append(cp.vec(C[z], order="C") / 10000)
    Q = np.hstack(Q)
    X = cp.hstack(X)
    rows = Q @ X
    Z = np.flatnonzero(pos & (d >= 6) & (np.arange(len(V)) != k))
    A = np.flatnonzero((~pos) & (d >= 6))
    # At the origin, the value must be positive. The constant term follows by BW.
    U = np.r_[3, 4, Z]
    b = np.r_[1, 120, np.zeros(len(Z))]
    d0 = np.linalg.norm(Q[U], axis=1)
    H = Q[U] / d0[:, None]
    R = b / d0
    u, s, vt = np.linalg.svd(H, full_matrices=False)
    m = np.sum(s > 1.0e-9)
    L1 = vt[:m]
    W1 = (u[:, :m].T @ R) / s[:m]
    assert np.linalg.norm(H @ (L1.T @ W1) - R) < 1.0e-7
    G = Q - Q @ L1.T @ L1
    offset = Q @ L1.T @ W1
    norm = np.linalg.norm(G, axis=1)
    print(
        "SVD", m, len(U), s[m - 1], s[m : m + 1], "off", np.linalg.norm(W1), flush=True
    )
    A = A[norm[A] > 1.0e-7]
    norm = np.maximum(norm, 1)
    D += [
        10000 * L1 @ X == 10000 * W1,
        10000 * (G[k] @ X + offset[k]) / norm[k] >= lam,
        10000 * ((G[A] / norm[A, None]) @ X + offset[A] / norm[A]) <= -lam,
        lam >= 0,
    ]
    D += [rows[0] <= 1]
    print(
        "dual",
        list(bk.keys()),
        [len(C[t].shape) for t in C],
        k,
        "equations",
        len(Z),
        "free",
        len(A),
        flush=True,
    )
    if obj == "fee":
        target = -(G[5] @ X + offset[5]) / norm[5]
    else:
        D += [10000 * (G[5] @ X + offset[5] - float(obj) * 512) / norm[5] <= 0]
        target = lam
        if "PRICE" in os.environ:
            D += [lam >= float(os.getenv("MINSLACK", "0.001"))]
            if os.environ["PRICE"] == "period":
                target = rows[k]
            elif os.environ["PRICE"] == "fee":
                target = -(G[5] @ X + offset[5]) / norm[5] * 100
            elif os.environ["PRICE"] == "seven":
                target = -(G[9] @ X + offset[9]) / norm[9] * 100
    p = cp.Problem(cp.Maximize(target), D)
    v = p.solve(
        solver="CLARABEL",
        tol_gap_abs=1.0e-8,
        tol_gap_rel=1.0e-8,
        tol_feas=1.0e-9,
        max_iter=150,
        verbose=False,
    )
    print("solved", p.status, v, lam.value)
    if lam.value is None:
        return
    q = rows.value
    print("mass/256", sum(q) / 256, "origin", q[0], "period", q[k], "alpha", q[5] / 512)
    print(
        "entries",
        [(int(i), round(q[i], 7)) for i in range(len(q)) if abs(q[i]) > 1.0e-7],
    )
    h = {}
    for z, c in C.items():
        h[z] = S[z].T @ c.value @ S[z] / 10000
        e = np.linalg.eigvalsh(c.value)
        print(z, len(e), e[:4], e[-2:], np.sum(e > 1.0e-8))
    np.savez("dual" + L + str(obj) + os.getenv("PRICE", "") + ".npz", **h)


if __name__ == "__main__":
    for obj in sys.argv[3:]:
        search(sys.argv[1], sys.argv[2], obj)
