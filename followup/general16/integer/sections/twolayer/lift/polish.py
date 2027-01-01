"""Restore near-active displacement inequalities by Gram congruences."""

import numpy as np
from scipy import sparse
import os, sys
from find import tables, evaluate


def matrices(D, out):
    I = {d: i for i, d in enumerate(D[8:])}
    M = {}
    for ab, (base, T) in out.items():
        diag = np.sqrt(np.diag(T[D[0]]))
        norm = np.outer(diag, diag)
        ds = [d for d in T if d in I]
        i = np.array([I[d] for d in ds], dtype=np.int32)
        A = np.array([T[d] / norm for d in ds]).reshape(len(i), len(base) ** 2)
        M[ab] = (i, sparse.csr_matrix(A))
    return M


def total(M, V, n):
    S = np.zeros(n)
    for a, (i, A) in M.items():
        S[i] += A @ V[a].ravel()
    return S


def powers(V, p):
    if p == 0:
        return np.eye(len(V))
    if p == 1:
        return V
    t, U = np.linalg.eigh(V)
    return (U * np.maximum(0, t) ** p) @ U.T


def jac(M, V, n, p):
    J = np.zeros((n, n))
    Q = {}
    for a, (i, A) in M.items():
        b = V[a]
        m = len(b)
        W = A.toarray().reshape((len(i), m, m))
        Q[a] = powers(b, p)
        Z = b @ W
        if p != 0:
            Z = Z @ Q[a]
        J[np.ix_(i, i)] += 2 * (A @ Z.reshape(len(i), m * m).T)
    return J, Q


def step(M, V, J, Q, S, target, reg=1e-12):
    mask = np.ones(len(S), dtype=bool)
    m = np.where(mask)[0]
    B = J[np.ix_(m, m)]
    d = np.sqrt(np.diag(B))
    B = B / np.outer(d, d) + reg * np.eye(len(m))
    z = np.zeros(len(S))
    z[m] = np.linalg.solve(B, (target - S)[m] / d) / d
    U = {}
    for a, (i, A) in M.items():
        b = V[a]
        m = len(b)
        T = np.eye(m) + Q[a] @ (A.T @ z[i]).reshape(m, m)
        X = T @ b @ T.T
        U[a] = 0.5 * (X + X.T)
    return U, np.max(np.abs(z))


def run(k, infile, outfile, p=0.0, nsteps=4, w=0.0, reg=1e-12):
    D, O = tables(k)
    with np.load(infile) as data:
        V = {a: data[str(a)] for a in O}
        y = data["y"]
    M = matrices(D, O)
    tau, S0 = evaluate(V, y, D, O)
    S = total(M, V, len(D) - 8)
    ref = S.copy()
    for _ in range(nsteps):
        target = np.minimum(ref, 0)
        if w > 0:
            target[y[1:] > w] = 0
        J, Q = jac(M, V, len(S), p)
        U, err = step(M, V, J, Q, S, target, reg)
        S = total(M, U, len(S))
        V = U
        print("correction", err, np.max(np.abs(S - target)))
        evaluate(V, y, D, O)
    np.savez(outfile, y=y, **{str(a): v for a, v in V.items()})


if __name__ == "__main__":
    k, x, z, p, n, w = sys.argv[1:]
    run(int(k), x, z, float(p), int(n), float(w))
