"""Numerical compression to the two degree cutoffs in the D4 comparison.

The second cutoff is on the degree as a polynomial of two endpoints
before replacing their sum and difference by unit frame axes.
"""

from functools import cache

import numpy as np
from scipy import sparse

from descent import exact, indices


@cache
def gram(p, q):
    # Return the value at identity before whitening.
    return np.array(
        [
            [sum(float(v) for (a, b, c, d), v in f.items() if b == c == 0) for f in line]
            for line in exact(p, q)
        ]
    )


def generators(t, p, q, d):
    k = (d - p - q) // 2 + 1
    if k >= len(t):
        return
    J = np.array(indices(p, q))
    # Norm factors times the raw tensor functions.
    E = (1 + t[:, None]) ** ((p - J) / 2) * (1 - t[:, None]) ** ((q + J) / 2)
    L = np.linalg.cholesky(gram(p, q))
    # monomials in t could equally be shifted Legendre polynomials
    U = np.einsum("ti,ij,tk->tjki", E, L, np.polynomial.legendre.legvander(t, k - 1))
    return U.reshape((len(t) * len(J), k * len(J)))


def subspace(t, p, q, d):
    R = generators(t, p, q, d)
    if R is not None:
        return np.linalg.qr(R, mode="reduced")[0]


def changes(t, p, q, d):
    """Thin QR and its analytic derivative with locally fixed signs."""
    U, R = np.linalg.qr(generators(t, p, q, d), mode="reduced")
    C = np.linalg.inv(R)
    for k in range(len(t)):
        v = t.astype(complex)
        v[k] += 1.0e-24j
        H = generators(v, p, q, d).imag @ C * 1.0e24
        P = U.T @ H
        L = np.tril(P, -1)
        yield U, H - U @ (P - L + L.T)


def projection(U):
    a, b = U.shape
    i, j = np.tril_indices(a)
    k, l = np.tril_indices(b)
    S = np.ones(len(i))
    S[i != j] = np.sqrt(2.0)
    T = np.ones(len(k))
    T[k != l] = np.sqrt(2.0)
    A = U[i[None, :], k[:, None]] * U[j[None, :], l[:, None]]
    A += U[i[None, :], l[:, None]] * U[j[None, :], k[:, None]]
    A *= 0.5 * T[:, None] * S[None, :]
    return sparse.csc_matrix(A)


def compress(t, p, q, d, G):
    U = subspace(t, p, q, d)
    if U is None:
        return
    return U.shape[1], (projection(U) @ G).tocsc()
