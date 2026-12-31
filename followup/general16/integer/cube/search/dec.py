"""Numerical block decomposition for one Hamming block. No bound is certified here."""

import numpy as np
from collections import Counter
import os


def read(full=False):
    with open("star.dat", "rb") as f:
        n = int(np.fromfile(f, "<i4", 1)[0])
        C, N, R, S = [np.fromfile(f, "<i4", m) for m in (16, n, n, n * 6)]
        S = S.reshape(n, 6)
        H = np.fromfile(f, "<u2").astype("i") - 1
        H = H.reshape(4096, 4096)
    return C, N, R, S, H


def mat():
    C, N, R, S, H = read()
    n = len(N)
    p = []
    for k, t in enumerate(R):
        vals, c = np.unique(H[t >> 12] * n + H[:, t & 4095], return_counts=True)
        p.append(np.array([vals // n, vals % n, 0 * vals + k, c]))
    i, j, k, c = np.concatenate(p, axis=1)
    w = np.sqrt(N)
    c = c * w[k] / (w[i] * w[j])
    print("multiplications", len(i))
    np.savez("mul", i=i, j=j, k=k, c=c)


def dec():
    C, N, R, S, H = read()
    n = len(N)
    if not os.path.isfile("mul.npz"):
        mat()
    x = np.load("mul.npz")
    i, j, k, c = [x[t] for t in "ijkc"]
    gen = np.random.default_rng(16)
    a = gen.normal(size=n)
    a = a + a[S[:, 1]]
    A = np.bincount(k * n + i, weights=c * a[j], minlength=n * n).reshape(n, n)
    assert np.max(abs(A - A.T)) < 1e-10
    # right eigenvectors separated by first-point orbit
    tags = H[R >> 12, 0]
    vec = []
    val = []
    for t in np.unique(tags):
        ids = np.where(tags == t)[0]
        W, V = np.linalg.eigh(A[np.ix_(ids, ids)])
        val.extend(W)
        u = np.zeros((len(ids), n))
        u[:, ids] = V.T
        vec.extend(u)
    v = np.argsort(val)
    val = np.array(val)[v]
    vec = np.array(vec)[v]
    assert np.max(abs(A @ vec.T - vec.T * val)) < 1e-10
    split = np.where(np.diff(val) > 1e-9)[0] + 1
    B = np.split(vec, split)
    print("eigenvalues", Counter(len(U) for U in B), np.min(np.diff(val)[split - 1]))
    # Select one generic eigenspace per matrix block.
    P = np.zeros((n, n))
    F = []
    dims = []
    freq = []
    for U in sorted(B, key=len, reverse=True):
        row = np.bincount(i, weights=U[0, k] * U[0, j] * c, minlength=n)
        if np.linalg.norm(P @ row) > np.linalg.norm(row) * 0.9:
            continue
        L = np.array([np.bincount(i, weights=x[k] * y[j] * c, minlength=n) for x in U for y in U])
        f = 1 / np.dot(row, row)
        assert abs(f - round(f)) < 1e-6, f
        L *= np.sqrt(round(f))
        d = len(U)
        err = np.max(abs(L @ L.T - np.eye(d * d)))
        if err > 1e-5:
            print("error", d, f, err, np.linalg.eigvalsh(L @ L.T)[:5])
            break
        assert np.max(abs(L @ P)) < 1e-6
        dims.append(d)
        freq.append(round(f))
        P += L.T @ L
        F.append(L)
    L = np.concatenate(F)
    print(
        "dims",
        dims,
        "mult",
        freq,
        "shape",
        L.shape,
        "res",
        np.max(abs(P - np.eye(n))),
        "nnz",
        np.sum(abs(L) > 1e-9),
        flush=True,
    )
    assert np.max(abs(P - np.eye(n))) < 1e-6
    L[abs(L) < 1e-9] = 0
    np.savez("dec", F=L, dims=dims, freq=freq)


if __name__ == "__main__":
    dec()
