"""Floating point pair kernels by multiplication in circle coordinates."""

import numpy as np
from turn import matrix


def rotate(X):
    a, b, c, d = X
    A = (a + d) * 0.5 + (b - c) * 0.5j
    B = (a - d) * 0.5 - (b + c) * 0.5j
    return A, B, B.conj(), A.conj()


def unordered(K, q):
    h = K.shape[0]
    b = (h + 1 - q % 2) // 2 if h % 2 == 0 else (h + 1) // 2 - q % 2
    P = K[:b, :b].real + (-1) ** q * K[:b, : h - b - 1 if h - b else None : -1].real
    if 2 * b > h:
        P[-1] *= np.sqrt(0.5)
        P[:, -1] *= np.sqrt(0.5)
    return P.transpose(2, 0, 1).copy(order="C")


def tables(X, top):
    """Use only the last two levels. Provide all ordered modes."""
    C = rotate(X)
    prev = {}
    curr = {(0, 0): np.ones((1, 1, X.shape[1]), dtype=complex)}
    for d in range(1, top + 1):
        next = {}
        for y in range(d // 2 + 1):
            x = d - y
            p, q, L = matrix(x, y)
            h = x - y + 1
            r = p - q + 1
            A = curr[p, q]
            K = np.zeros((h, h, X.shape[1]), complex)
            w = np.array(L)

            def add(Y, I, f):
                z = w[I, f, None]
                K[I, I] += Y * z[:, None, :] * z[None, :, :]

            if p == x - 1:
                for k in range(2):
                    a = slice(k, k + r)
                    for l in range(2):
                        b = slice(l, l + r)
                        K[a, b] += A * C[2 * k + l] * w[a, k, None, None] * w[None, b, l, None]
                if p > q:
                    add(-prev[p - 1, q], slice(1, h - 1), 2)
                if q:
                    add(-prev[p, q - 1], slice(0, h), 3)
            else:
                for k in range(2):
                    for l in range(2):
                        K += A[1 - k : 2 - k, 1 - l : 2 - l] * C[2 * k + l] * w[0, k] * w[0, l]
                add(-prev[p - 1, q], slice(0, 1), 2)
                if q:
                    add(-prev[p, q - 1][1:2, 1:2], slice(0, 1), 3)
            next[x, y] = K
            yield x, y, K
        prev, curr = curr, next


def kernels(X, what):
    for p, q, K in tables(X, int(what)):
        if p > q or q % 2 == 0:
            yield p, q, unordered(K, q)
