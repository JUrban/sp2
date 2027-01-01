"""Compare polynomial compression, endpoint normalization and integer congruence."""

from math import lcm

import numpy as np

from descent import indices
from paired import total_block
from search import unvec
from total import changes, gram, projection, subspace


def svec(A):
    i, j = np.tril_indices(len(A))
    return A[i, j] * np.where(i == j, 1.0, np.sqrt(2.0))


def check():
    rng = np.random.default_rng(216)
    t = [49, 31, 20, 1, -29, -42, -53]
    B = 100
    n = len(t)
    for d in range(5, 17):
        for q in range(d // 2 + 1):
            p = d - q
            J = indices(p, q)
            r = len(J)
            h = (16 - d) // 2 + 1
            if h >= n or not r:
                continue
            u = np.array(t) / B
            U = subspace(u, p, q, 16)
            for k, (V, H) in enumerate(changes(u, p, q, 16)):
                np.testing.assert_allclose(U, V, atol=1e-14)
                step = np.eye(n)[k] * 1.0e-6
                inc = subspace(u + step, p, q, 16) - subspace(u - step, p, q, 16)
                np.testing.assert_allclose(H, inc / (2.0e-6), atol=2.0e-6, rtol=2.0e-5)
            X = rng.standard_normal((n * r, n * r))
            X = X + X.T
            np.testing.assert_allclose(
                unvec(projection(U) @ svec(X), U.shape[1]), U.T @ X @ U, atol=2e-12
            )
            # Compare the raw endpoint and integer congruences, in the same column order.
            L = np.linalg.cholesky(gram(p, q))
            mat = []
            raw = []
            for j in J:
                e = (q + j) // 2
                D = [(B + x) ** e * (B - x) ** (d // 2 - e) for x in t]
                c = lcm(*D)
                for k in range(h):
                    y = np.zeros((n, r))
                    y[:, J.index(j)] = [v**k * (c // den) for v, den in zip(t, D)]
                    mat.append(y.ravel().astype(float))
                    y = np.zeros((n, r))
                    y[:, J.index(j)] = u**k * (1 + u) ** ((p - j) / 2) * (1 - u) ** ((q + j) / 2)
                    raw.append((y @ L).ravel())
            A = rng.integers(-100, 101, size=(n * r, n * r)).tolist()
            W = np.array(mat)
            goal = total_block(A, B, t, p, q, 16)
            np.testing.assert_allclose(
                np.array(goal, float), W @ np.array(A, float) @ W.T, rtol=2.0e-10
            )
            # Orthogonal numerical basis spans the same column space as the endpoint tests.
            M = np.array(raw).T
            np.testing.assert_allclose(U @ U.T @ M, M, atol=5.0e-13, rtol=2.0e-11)
            for i, v in enumerate(W):
                # Restore frame congruence up to a common scalar and compare directions
                f = ((1 + u) ** (d / 2) * (1 - u) ** (d // 2))[:, None]
                Y = ((v.reshape(n, r) * f) @ L).ravel()
                np.testing.assert_allclose(
                    Y / np.linalg.norm(Y), raw[i] / np.linalg.norm(raw[i]), atol=2.0e-14
                )
    print("Endpoint compression and integer congruence checked through degree 16.")


if __name__ == "__main__":
    check()
