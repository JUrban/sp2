"""Exploratory averaged incident capacity and forced opposite counts for E8."""

from search8 import R, B, co, dual
import numpy as np


def axes():
    return R[[i for i, r in enumerate(R) if tuple(r) > tuple(-r)]]


def frames(A):
    adj = A @ A.T == 0

    def children(J, S):
        if not len(S):
            yield J
            return
        for x in S:
            child = S[adj[x, S]]
            yield from children(J + [x], child[child > x])

    W = []
    for I in children([], np.arange(len(A))):
        if len(I) == 8:
            W.append(I)
    return np.array(W)


def evaluate(A, W, h):
    delta = abs(A @ h / 2)
    s = np.minimum(delta % 1, 1 - delta % 1)
    w = (B @ A.T // 4 - np.rint(delta)[None, :].astype(int)) % 2
    m = np.arange(501) / 1000
    F0 = (s[:, None] > m / 2).sum(0) + (s[:, None] > (1 - m) / 2).sum(0)
    C = []
    for mask in [w.astype(bool), w == 0]:
        g = np.where(mask, 0.5, s)
        a = np.min(np.sort(g[:, W], axis=2), axis=1)
        vals = 13 + np.sum(1 - 2 * a[:, 5:], axis=1) - 2 * a[:, 0]
        C.append(vals)
    print(
        "norm",
        np.round(np.linalg.norm(h), 3),
        "opposite",
        np.min(F0),
        np.mean(F0).round(1),
        "cap",
        np.mean(C).round(4),
        np.mean(C, axis=1).round(3),
        "bad",
        np.mean(np.concatenate(C) < 13.5).round(3),
    )


if __name__ == "__main__":
    A = axes()
    W = frames(A)
    print(W.shape)
    assert W.shape == (2025, 8)
    rng = np.random.default_rng(16)
    d = dual / (2 * co[:, None])
    for h in [
        np.zeros(8),
        *d,
        *[rng.dirichlet(np.ones(9))[1:] @ d for _ in range(6)],
        *[rng.normal(size=8) * s for s in [0.03, 0.05, 0.1, 0.2, 0.3]],
    ]:
        evaluate(A, W, h)
