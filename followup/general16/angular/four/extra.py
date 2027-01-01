"""Numerical four-point tests with pairs as matrix indices."""

import numpy as np
import os
from blocks import tri_num, actions
from supports import ix, off, smat
from search import eye


def frames(r, N):
    """For each column and orbit representative list the pair products,
    the cross products, and the factors in the moment matrix divided by
    twice N(N-1). The orientation of each pair will be averaged separately.
    """
    t = r.t
    m = r.m
    T = r.tri.V
    Q = r.rep
    j = np.arange(m)
    P0 = np.ones(m)
    I = [j]
    J = [j]
    cols = [j]
    C = [np.array([P0, t, t, P0])]
    coeff = [P0]
    for k in range(3):
        i, h, l = np.roll(T, k, axis=1).T
        I.append(i)
        J.append(h)
        C.append(np.array([np.ones(len(T)), t[h], t[i], t[l]]))
        cols.append(m + np.arange(r.kt))
        coeff.append(np.full(len(T), 2.0 * (N - 2) / 3.0))
    for k in range(3):
        p = actions[actions[:, 0] == k][0]
        a, b, c, d, e, f = Q[:, p].T
        I.append(a)
        J.append(f)
        C.append(t[np.array([b, d, c, e])])
        cols.append(m + r.kt + np.arange(r.kq))
        coeff.append(np.full(len(Q), (N - 2.0) * (N - 3) / 6.0))
    I = np.concatenate(I)
    J = np.concatenate(J)
    A, B, C, D = np.hstack(C)
    aa = 2 * np.sqrt(1 + t[I])
    bb = 2 * np.sqrt(1 - t[I])
    cc = np.sqrt(1 + t[J])
    dd = np.sqrt(1 - t[J])
    X = np.stack(
        [
            (A + B + C + D) / (aa * cc),
            (A - B + C - D) / (aa * dd),
            (A + B - C - D) / (bb * cc),
            (A - B - C + D) / (bb * dd),
        ]
    )
    return I, J, np.concatenate(cols), np.concatenate(coeff), X


def moment(a, frame, p, q, kernel):
    r = a.r
    N = a.N
    m = r.m
    i, j, col, w, X = frame
    K = kernel
    assert K.shape[0] == len(w)
    b = K.shape[1]
    s = m * b
    J = (i * b)[:, None, None] + np.arange(b)[None, :, None]
    F = (j * b)[:, None, None] + np.arange(b)[None, None, :]
    rows = ix(J, F)
    v = K * w[:, None, None] * off(J, F)
    G = smat(rows.ravel(), col.repeat(b * b), v.ravel(), (tri_num(s), a.nvar))
    G.eliminate_zeros()
    scale = m / (max(N * N * 0.45 ** (p + q), 1.0)) ** 0.45
    slack = float(os.getenv("MARGIN", "0"))
    rate = (max(N * N * 0.45 ** (p + q), 1.0)) ** slack / m
    if bound := os.getenv("TOTAL"):
        from total import compress

        block = compress(r.t, p, q, int(bound), G)
        if block is not None:
            v, W = block
            a.block(("poly", p, q), v, W, 0.0, eye(v), scale, weight=rate)
            return
    a.block(("global", p, q), s, G, 0.0, eye(s), scale, weight=rate)


def apply(a, what):
    frame = frames(a.r, a.N)
    moment(a, frame, 0, 0, np.ones((len(frame[0]), 1, 1)))
    if what != "0":
        from zonal import kernels

        for p, q, K in kernels(frame[-1], what):
            moment(a, frame, p, q, K)
