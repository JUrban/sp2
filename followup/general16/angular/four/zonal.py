"""Floating point evaluation and whitening of exact pair polynomials."""

from functools import lru_cache
import numpy as np
from descent import indices, exact


@lru_cache(maxsize=None)
def coefficients(p, q):
    z = exact(p, q)
    m = len(z)
    powers = sorted({u for row in z for f in row for u in f})
    R = np.array([[[float(f.get(t, 0)) for t in powers] for f in row] for row in z])
    I = np.array([b == c == 0 for a, b, c, d in powers], float)
    A = R @ I
    L = np.linalg.inv(np.linalg.cholesky(A))
    R = np.einsum("ab,bck,dc->kad", L, R, L, optimize=True)
    return np.array(powers), R


def evaluate(X, p, q):
    powers, R = coefficients(p, q)
    deg = p + q
    t = np.ones((4, deg + 1, X.shape[1]))
    for j in range(1, deg + 1):
        t[:, j] = X * t[:, j - 1]
    y = np.ones((len(powers), X.shape[1]))
    for i in range(4):
        y *= t[i, powers[:, i]]
    return (y.T @ R.reshape((len(powers), -1))).reshape((-1, R.shape[1], R.shape[2]))


def kernels(X, what):
    if ":" in what:
        L = [tuple(map(int, y.split(":"))) for y in what.split(",")]
    else:
        L = [(s - q, q) for s in range(1, int(what) + 1) for q in range(s // 2 + 1)]
    for p, q in L:
        if indices(p, q):
            yield p, q, evaluate(X, p, q)
