"""Independent cross-checks of the floating point zonal matrices."""

import numpy as np
from itertools import permutations
from math import comb
from scipy.special import eval_gegenbauer
from zonal import exact, evaluate, kernels
from blocks import Array
from search import Test, unvec
from extra import apply


def check_univariate(D):
    rng = np.random.default_rng(413)
    for p in range(1, D + 1):
        for run in range(3):
            X = rng.normal(size=(2, 2))
            (u, v) = rng.normal(size=2)
            X *= 0.9 / np.linalg.norm(X)
            u = u / (1 + abs(u))
            v = v / (1 + abs(v))
            target = 0.0
            for su in [u, -u]:
                for sv in [v, -v]:
                    r = np.sqrt((1 + u**2) * (1 + v**2))
                    a = np.array([1.0, su]) @ X @ np.array([1.0, sv]) / r
                    target += eval_gegenbauer(p, 7.0, a) * r**p / (2.0**p * comb(6 + p, 6)) / 4.0
            obs = sum(
                (u ** (2 * i)) * (v ** (2 * j)) * float(c) * np.prod(X.ravel() ** m)
                for i, row in enumerate(exact(p, 0))
                for j, g in enumerate(row)
                for m, c in g.items()
            )
            np.testing.assert_allclose(obs, target, atol=2.0e-11, rtol=1.0e-10)
    print("Ordinary spherical polynomials verified through", D)


def random_frames(D):
    rng = np.random.default_rng(257)
    V = np.array([np.linalg.qr(rng.normal(size=(16, 2)))[0] for _ in range(31)])
    X = np.einsum("aji,bjl->ilab", V, V).reshape(4, -1)
    for p, q, K in kernels(X, str(D)):
        s = K.shape[1]
        A = K.reshape(len(V), len(V), s, s).transpose(0, 2, 1, 3).reshape(len(V) * s, -1)
        np.testing.assert_allclose(A, A.T, atol=2e-10)
        np.testing.assert_allclose(np.diag(A), 1.0, atol=2e-10)
        assert np.min(np.linalg.eigvalsh(A)) > -1.0e-10, (p, q)
    print("Random pair frames checked through", D)


def graph(D=8):
    # A true Gram matrix with three products and trivial adjacencies allowed.
    rng = np.random.default_rng(421)
    t = np.array([0.205, 0.035, -0.103])
    N = 12
    types = np.tril(rng.integers(len(t), size=(N, N)), -1)
    types += types.T
    Gram = t[types]
    np.fill_diagonal(Gram, 1.0)
    code = np.linalg.cholesky(Gram)
    r = Array(t)
    keys = {tuple(v): i for i, v in enumerate(r.rep)}
    weights = np.zeros(r.kq)
    for i, j, k, l in permutations(range(N), 4):
        lab = (types[i, j], types[i, k], types[j, k], types[i, l], types[j, l], types[k, l])
        if lab in keys:
            weights[keys[lab]] += 1
    weights *= r.cnt4
    assert weights.sum() == N * (N - 1) * (N - 2) * (N - 3)
    weights /= weights.sum()
    P, T = r.marginal(weights)
    x = np.r_[P, T, weights]
    a = Test(r, N)
    apply(a, str(D))
    I, J = np.triu_indices(N, 1)
    u = code[I] + code[J]
    v = code[I] - code[J]
    e = np.stack(
        [u / np.linalg.norm(u, axis=1)[:, None], v / np.linalg.norm(v, axis=1)[:, None]], axis=-1
    )
    X = np.einsum("aji,bjl->ilab", e, e).reshape(4, -1)
    H = np.eye(len(t))[types[I, J]]
    for key, n, M, *_ in a.blocks:
        if key[0] != "global":
            continue
        p, q = key[1:]
        K = evaluate(X, p, q)
        L = K.shape[1]
        summed = np.einsum("iA,jB,ijst->AsBt", H, H, K.reshape(len(I), len(I), L, L)).reshape(
            n, n
        ) / len(I)
        F = unvec(M @ x, n)
        np.testing.assert_allclose(F, summed, atol=2.0e-10)
        assert np.min(np.linalg.eigvalsh(F)) > -1e-10, (p, q)
    print("Full pair sums verified through", D)


if __name__ == "__main__":
    check_univariate(12)
    random_frames(12)
    graph(10)
