"""Obtain an integer Gram certificate for the sharp score. Not needed for verification."""

from audit import recover, blocks
from basis import tables, ZERO, norm
from allface import orbit
from math import gcd, lcm
from scipy import linalg
import flint as fl
import numpy as np
import twelve
from collections import Counter
import os, sys, json, lzma


def integral_kernel(M):
    n = len(M)
    m, d, r = fl.fmpz_mat(M.tolist()).rref()
    d = int(d)
    m = m.tolist()
    p = [next(j for j in range(n) if m[i][j]) for i in range(r)]
    F = [j for j in range(n) if j not in p]
    K = np.zeros((n, len(F)), dtype="int64")
    for t, j in enumerate(F):
        v = [int(-m[i][j]) for i in range(r)]
        z = gcd(d, *v)
        K[p, t] = [a // z for a in v]
        K[j, t] = d // z
    assert not np.any(M @ K)
    return K, F


def raw(k, path):
    W, A, p, K, D = recover(k, path)
    Y = {}
    for (ab, Q, s), X in zip(K, blocks(K, W)):
        V = Q / s[:, None]
        M = V @ X @ V.T
        Y[ab] = Y.get(ab, 0) + M
    np.savez(os.environ["RAW"], **{str(a): v for a, v in Y.items()})


def linear(k, path):
    U, V, _ = twelve.face()
    F = twelve.single()[0]
    D, O = tables(k)
    P = {}
    keep = []
    for d in D:
        i, j = sorted(map(orbit, d))
        if sum(map(norm, d)) >= 4 and (i, j) in V:
            keep.append(d)
    # 2*LCM(8,28,56,70,16)^2 is a safe multiplier.
    mult = 2 * lcm(8, 28, 56, 70, 16) ** 2
    for d in D:
        i, j = sorted(map(orbit, d))
        P[d] = round(
            mult * sum(0.5 * (F[a, i] * F[b, j] + F[b, i] * F[a, j]) for a, b in U if a or b)
        )
    A = []
    X = []
    R = []
    vals = []
    sizes = []
    Y = np.load(path)
    for ab, (base, T) in O.items():
        M = sum(P[d] * B for d, B in T.items())
        K, J = integral_kernel(M)
        if not J:
            continue
        sizes.append(np.max(abs(K)))
        mat = Y[str(ab)]
        L = K[J, :].diagonal().astype(float)
        H = mat[np.ix_(J, J)] / np.outer(L, L)
        assert np.max(abs(K @ H @ K.T - mat)) < 1.0e-12
        vals.extend(np.linalg.eigvalsh(H))
        n = len(J)
        r, c = np.tril_indices(n)
        w = 1 + (r != c).astype(np.int64)
        dest = np.zeros((len(keep) + 1, len(r)), dtype=np.int64)
        for t, d in enumerate(keep):
            if d in T:
                dest[t] = (K.T @ T[d] @ K)[r, c] * w
        dest[-1] = (K.T @ (sum(T.values()) - 64 * T[ZERO, ZERO]) @ K)[r, c] * w
        R.append((ab, K))
        X.extend(H[r, c])
        A.append(dest)
    A = np.concatenate(A, axis=1)
    X = np.array(X)
    print(
        "integer equations",
        A.shape,
        np.max(abs(A)),
        np.count_nonzero(A),
        "kernel",
        max(sizes),
        "gram",
        np.min(vals),
        np.max(vals),
        "error",
        np.max(abs(A @ X)),
        flush=True,
    )
    return A, X, R


def pivots(A):
    B = A.astype(float)
    B /= np.maximum(1.0, np.linalg.norm(B, axis=1))[:, None]
    W = np.maximum(1.0, np.count_nonzero(A, axis=0))
    _, R, p = linalg.qr(B.T, mode="economic", pivoting=True)
    rank = np.sum(abs(R.diagonal()) > 1.0e-9)
    rows = p[:rank]
    print("rank", rank, abs(R[rank - 1, rank - 1]), abs(R[rank, rank]), flush=True)
    V = B[rows]
    V /= np.maximum(1.0e-14, np.linalg.norm(V, axis=0))
    V /= W
    _, R, p = linalg.qr(V, mode="economic", pivoting=True)
    cols = p[:rank]
    B = A[np.ix_(rows, cols)]
    print("pivots", np.count_nonzero(B), np.linalg.cond(B), flush=True)
    return rows, cols


def correct(A, X):
    rows, cols = pivots(A)
    v = np.array([round(x * 2.0**92) for x in X], dtype=object)
    z = A @ v
    b = fl.fmpz_mat([[int(z[i])] for i in rows])
    B = fl.fmpz_mat(A[np.ix_(rows, cols)].tolist())
    y = B.solve(b)
    D = lcm(*(int(y[i, 0].q) for i in range(len(rows))))
    delta = [int(y[i, 0] * D) for i in range(len(rows))]
    print("denominator", D.bit_length(), "shift", max(map(abs, delta)) / D / (2.0**92), flush=True)
    v = v * D
    v[cols] -= np.array(delta, dtype=object)
    assert not np.any(A @ v)
    return v


if __name__ == "__main__":
    if "RAW" in os.environ:
        raw(6, sys.argv[1])
    else:
        A, X, R = linear(6, sys.argv[1])
        v = correct(A, X)
        np.savez(sys.argv[2], v=v)
