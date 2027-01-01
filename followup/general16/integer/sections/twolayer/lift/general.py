"""Signed-permutation character averages without a displacement cutoff on each coordinate."""

import numpy as np
from itertools import combinations_with_replacement
from math import isqrt
from collections import Counter
import os, sys


def orbits(Q, k=8):
    for eps in (0, 1):
        for d in combinations_with_replacement(range(eps, isqrt(4 * Q) + 1, 2), k):
            if sum(a * a for a in d) <= 4 * Q:
                yield d


def character(X, Q):
    # X is twice the cosine of the angle
    X = np.asarray(X)
    N = len(X)
    I = np.r_[np.arange(N), N + np.flatnonzero(X.min(axis=1) > -2)]
    Y = [np.ones_like(X), np.sqrt(0.5 + 0.25 * X)]
    for i in range(2, isqrt(4 * Q) + 1):
        Y.append(2 * Y[1] * Y[-1] - Y[-2])
    old = {(): np.ones(N)}
    for k in range(1, 9):
        T = {}
        for d in orbits(Q, k):
            Z = np.zeros(N)
            for a, r in Counter(d).items():
                i = d.index(a)
                Z += r * Y[a][:, k - 1] * old[d[:i] + d[i + 1 :]]
            T[d] = Z / k
        old = T
    C = sorted(T, key=lambda d: sum(v * v for v in d))
    q = np.array([sum(v * v for v in d) // 4 for d in C])
    L = np.stack([T[d] for d in C], axis=1)
    H = L[I % N]
    H[N:, np.array([d[0] % 2 for d in C], bool)] *= -1
    return H, q, C, I, X


def evaluate(path, Q):
    data = np.load(path)
    a, b = data["pos"].T
    p = data["p"]
    X = data["X"]
    N = len(X)
    i = np.r_[np.arange(N), N + np.flatnonzero(X.min(axis=1) > -2)]
    U, J = np.unique(i[np.r_[a, b]] % N, return_inverse=True)
    L, q, C, I, Y = character(X[U], Q)
    inv = {k: r for r, k in enumerate(I)}
    j = np.array([inv[t + (z >= N) * len(U)] for t, z in zip(J, i[np.r_[a, b]])])
    T = L[j[: len(a)]].T @ (p[:, None] * L[j[len(a) :]])
    M = (T + T.T) / 2
    print(len(C), np.min(M))
    s, t = np.where(np.triu(M < -1.0e-9))
    print(len(s))
    for k in np.argsort(q[s] + q[t], kind="stable")[:12]:
        h, l = s[k], t[k]
        print(q[h] + q[l], C[h], C[l], M[h, l])


if __name__ == "__main__":
    evaluate(sys.argv[1], int(sys.argv[2]))
