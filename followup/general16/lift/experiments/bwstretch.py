"""Sample the scalar lift inequality on anisotropic stretches of a Barnes-Wall model."""

import numpy as np
from cmv import build, e8, kernel, layer
from scipy.interpolate import CubicSpline
from functools import lru_cache


def splines(n=256, H=96, L=320):
    # Evaluate each alternative separately, take max after interpolation.
    fl = build(144, 54)
    grid = np.arange(4 * n, L * n + 1) / n
    values = np.arange(4 * n, (L + 2 * H) * n + 1) / (2 * n)
    fx = np.concatenate([fl(x) for x in np.array_split(values, max(1, len(values) // 1000))])
    i = np.arange(H)
    j = np.array([e8(int(k)) for k in i])
    n0 = np.array([e8(int(k // 4)) if k % 4 == 0 else 0 for k in i])
    n1 = (i % 2) * j
    n2 = j - n0 - n1
    a = np.stack(
        [
            sum(c * fx[2 * n * g : 2 * n * g + len(grid)] for g, c in enumerate(wt) if c)
            for wt in [n0, n1 / 120, n2 / 135]
        ],
        axis=-1,
    )
    w0 = kernel(fl, 0, H=H)[1]
    sp = CubicSpline(grid, a, axis=0, extrapolate=False)

    def W(s):
        s = np.asarray(s, float)
        m = sp(np.clip(s, 4, L))
        k = m @ np.array([1.0, 120.0, 135.0]) / 256
        r = np.where(s < 6, m[..., 2], np.where(s < 8, m[..., 1:].max(axis=-1), m.max(axis=-1)))
        return np.where(s == 0, w0, np.where(s > L, 0, r - k))

    return W


def bwblocks(d=4):
    return [
        np.array([((i & j).bit_count() % 2) ^ k for i in range(2**d)])
        for j in range(2**d)
        for k in range(2)
    ]


def diagonal(idx, N=176):
    # s = sum w_j^2 / 2. m = sum_{j in idx} w_j^2 / 2
    T = 2 * N

    @lru_cache(maxsize=None)
    def theta(m, n):
        if m == n == 0:
            t = np.zeros(T + 1)
            t[0] = 1
            return t
        x = np.zeros(T + 1)
        for j in range((-int(T**0.5)) & ~1, int(T**0.5) + 1):
            if j * j <= T and j % 2 == int(n > 0):
                x[j * j] += 1
        return np.convolve(x, theta(m - int(n == 0), n - int(n > 0)))[: T + 1]

    mask = np.zeros(16, int)
    mask[idx] = 1
    k = len(idx)
    M = np.zeros((T + 1, T + 1))
    u, v = np.indices(M.shape)
    for c in bwblocks():
        l = c @ mask
        r = c.sum() - l
        A = np.outer(theta(k - l, l), theta(16 - k - r, r))
        if l + r == 0:
            A[((u + v) % 8) != 0] = 0
        else:
            A *= 0.5
        M += A
    flag = (M != 0) & (u + v <= T)
    return (u[flag] + v[flag]) / 2, u[flag] / 2, M[flag]


def energy(W, data, mults, compress=False):
    s, m, weights = data
    assert np.all((s == 0) | (s >= 4))
    if compress:
        m = s - 2 * m
    return np.array([W(s + a * m) @ weights for a in mults])


if __name__ == "__main__":
    W = splines()
    print("sample", W(np.array([0, 4, 4.2, 6.32, 8, 11, 16, 24, 40, 130])))
    mults = np.array([0.0, 0.0001, 0.001, 0.005, 0.01, 0.025, 0.05, 0.08, 0.2, 0.4, 1, 2, 4, 10])
    print("fractional changes in squared lengths", mults)
    for k in range(1, 17):
        data = diagonal(list(range(k)))
        print(k, energy(W, data, mults))
        if k == 1:
            print("compress", energy(W, data, mults[:10], True))
    for ids in [[0, 1, 2, 4], [0, 1, 2, 4, 8], [0, 1, 2, 4, 8, 15], [0, 1, 2, 4, 8, 9, 10, 12]]:
        print(ids, energy(W, diagonal(ids), mults))
