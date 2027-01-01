"""Evaluation of the fixed-size pair, triple and pair-indexed tests.

A signed node weight enters linearly. Output matrices are ordered by node,
then by row and column of the test. The tests are polynomials even at
interpolation nodes that are not Gram matrices.
"""

from functools import lru_cache
from itertools import combinations

import numpy as np
from blocks import edges
from descent import indices
from scipy.special import roots_jacobi
from supports import g
from total import gram
from zonal import evaluate

from symmetric import gramians, univariate


def sym(A):
    return 0.5 * (A + A.swapaxes(-1, -2))


def elementary_tests(x, N, d, mark=True):
    # Averaging an edge over all six positions.
    for h, v in enumerate(g(x, d)[1:], 1):
        yield ("edge", h), (1 + (N - 1) * v.mean(axis=1))[:, None, None]
    if not mark:
        return
    V = univariate(x, d // 2).transpose(1, 2, 0)
    # Pairs of edges that meet and their third edges.
    rows = []
    for i, j in combinations(range(6), 2):
        s = set(edges[i]) ^ set(edges[j])
        if len(s) == 2:
            rows.append((i, j, edges.index(tuple(sorted(s)))))
    a, b, c = np.array(rows).T
    t, u, w = x[:, a], x[:, b], x[:, c]
    v = w - t * u
    f = (1 - t * t) * (1 - u * u)
    # The polynomial recurrence avoids square roots.
    last, H = np.zeros_like(v), np.ones_like(v)
    for h in range(d // 2 + 1):
        p = d // 2 - h + 1
        R = V[:, :, :p]
        A = (R.swapaxes(1, 2) @ (((1 - x * x) ** h)[:, :, None] * R)) / 6
        B = R[:, a].swapaxes(1, 2) @ (H[:, :, None] * R[:, b])
        yield ("triple", h), sym(A + ((N - 2) / 12) * B)
        last, H = H, ((2 * h + 13) * v * H - h * f * last) / (h + 13)


def raw_factors(t, p, q, d):
    J = np.array(indices(p, q))
    deg = (d - p - q) // 2
    P = univariate(t, deg).T
    L = np.linalg.cholesky(gram(p, q))
    z = t[:, None]
    W = (1 + z) ** ((p - J) / 2) * (1 - z) ** ((q + J) / 2)
    return np.einsum("ni,nj,ik->njik", W, P, L).reshape((len(t), -1, len(J)))


@lru_cache(maxsize=256)
def whiten(p, q, d):
    vals, w = roots_jacobi(d + 2, 6.5, 6.5)
    B = raw_factors(vals, p, q, d)
    A = np.einsum("a,ajk,alk->jl", w / sum(w), B, B)
    return np.linalg.inv(np.linalg.cholesky(A))


def factors(t, p, q, d):
    return whiten(p, q, d) @ raw_factors(t, p, q, d)


def relations(x, same, i, j):
    G = gramians(x)
    a, b = np.array(edges).T[:, i]
    c, d = np.array(edges).T[:, j]
    T = [x[:, i], x[:, j], G[:, a, c], G[:, a, d], G[:, b, c], G[:, b, d]]
    # Deduplicate the repeated-node tests.
    if same:
        T = np.stack(T, axis=-1).reshape((-1, 6))
        T, loc = np.unique(T, axis=0, return_inverse=True)
        return T.T, loc
    return np.array(T).reshape((6, -1)), None


def cross(V):
    t, u, a, b, c, d = V
    X = np.array([a + b + c + d, a - b + c - d, a + b - c - d, a - b - c + d]) * 0.5
    X /= np.sqrt(
        np.array([(1 + t) * (1 + u), (1 + t) * (1 - u), (1 - t) * (1 + u), (1 - t) * (1 - u)])
    )
    return X


def orientation(x, N, d1, d, only=None):
    """Sum over unordered pairs. Common and disjoint terms are symmetrized."""
    S = [(i, j) for i, j in combinations(range(6), 2) if i + j != 5]
    assert len(S) == 12
    terms = []
    for rep, pairs, wt in [
        (True, S, 2 * (N - 2) / 12),
        (False, [(0, 5), (1, 4), (2, 3)], (N - 2) * (N - 3) / 6),
    ]:
        i, j = np.array(pairs).T
        T, loc = relations(x, rep, i, j)
        X = cross(T)
        terms.append((X, T[0], T[1], loc, wt))
    grid, idx = np.unique(x.ravel(), return_inverse=True)
    idx = idx.reshape(x.shape)
    for m in range(d1 + 1):
        for q in range(m // 2 + 1):
            p = m - q
            if (only is not None and (p, q) not in only) or not indices(p, q):
                continue
            R = factors(grid, p, q, d)
            n = R.shape[1]
            # Each edge with itself.
            W = R @ R.swapaxes(1, 2)
            A = W[idx].mean(axis=1)
            for X, t, u, loc, wt in terms:
                K = evaluate(X, p, q)
                a, b = np.searchsorted(grid, t), np.searchsorted(grid, u)
                B = R[a] @ K @ R[b].swapaxes(1, 2)
                if loc is not None:
                    B = B[loc]
                A += wt * B.reshape((len(x), -1, n, n)).sum(axis=1)
            yield ("pairs", p, q), sym(A)


def tests(x, N, d1, d, mark=True):
    yield from elementary_tests(x, N, d, mark)
    if d1 >= 0:
        yield from orientation(x, N, d1, d)


def verify(d):
    # Compare against a literal sum with no interpolation or symmetry reduction.
    rng = np.random.default_rng(216)
    n = 8
    Z = rng.normal(size=(n, 16))
    Z /= np.linalg.norm(Z, axis=1)[:, None]
    C = Z @ Z.T
    i, j = np.tril_indices(n, -1)
    t = C[i, j]
    sample = C[
        np.array(list(combinations(range(n), 4)))[:, :, None],
        np.array(list(combinations(range(n), 4)))[:, None, :],
    ]
    x = sample[:, *np.tril_indices(4, -1)]
    e = (Z[i] + Z[j]) / np.sqrt(2 + 2 * t)[:, None]
    f = (Z[i] - Z[j]) / np.sqrt(2 - 2 * t)[:, None]
    u, v = np.indices((len(t), len(t))).reshape((2, -1))
    X = np.array([e @ e.T, e @ f.T, f @ e.T, f @ f.T]).reshape((4, -1))
    for (_, p, q), M in orientation(x, n, d, d):
        A = factors(t, p, q, d)
        K = evaluate(X, p, q)
        W = (A[u] @ K @ A[v].swapaxes(1, 2)).sum(axis=0) / len(t)
        np.testing.assert_allclose(M.mean(axis=0), W, atol=2.0e-8, rtol=5.0e-9)
        assert np.linalg.eigvalsh(W)[0] > -1.0e-7
    for (name, h), M in elementary_tests(x, n, d):
        A = M.mean(axis=0)
        if name == "edge":
            np.testing.assert_allclose(A[0, 0], g(C, h)[h].sum() / n, atol=1.0e-10)
            continue
        K = np.zeros_like(A)
        for k in range(n):
            sel = np.arange(n) != k
            a = C[k, sel]
            b = np.sqrt(1 - a * a)
            W = (Z[sel] - a[:, None] * Z[k]) / b[:, None]
            S = univariate(a, d // 2 - h) * b**h
            K += S @ g(W @ W.T, h, 15)[h] @ S.T / (n * (n - 1))
        np.testing.assert_allclose(A, K, atol=1.0e-10)
        assert np.linalg.eigvalsh(A)[0] > -1.0e-8
    print("All pair sums, projections and endpoint tests passed at degree", d)


if __name__ == "__main__":
    verify(16)
