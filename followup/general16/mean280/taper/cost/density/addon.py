import numpy as np

ids = [(0.125, 7040.0), (0.15, 7045.0), (0.2, 7070.0)]


def activate(spec):
    global G
    G = np.array(spec)


def params():
    return G.T


def intercept():
    h, q, K, a, c, N, f = params()
    return a * N / 500


def single(t, Y):
    h, q, K, a, c, N, f = params()
    return np.maximum(0.0, 1.0 - (4 * t * Y[:, None]) / h) * (K - a) / 500


def tri(t, X):
    h, q, K, r, c, N, f = params()
    a, b, d = X.T
    z = 4 * t * (1 - np.array([a, a * b, a * b * d]))
    leg = lambda m: np.roll(m, 1, axis=0) * np.roll(m, -1, axis=0)
    T = (8 + z.sum(axis=0) - 2 * z - 4) / (2 * np.sqrt(leg(4 + z)))
    s = 8 * (0.5 - T[..., None])
    v = leg(np.maximum(0.0, 1.0 - z[..., None] / h))
    e = (
        np.where(f == 1, np.clip(1.0 - (s - 0.85) / 0.15, 0.0, 1.0), np.clip(1.0 - s / q, 0.0, 1.0))
        - c * np.maximum(-s, 0.0) / h
    )
    return (2 / 500) * (v * e).sum(0) / (a * a * b).clip(1.0e-24)[:, None]


def choose(t):
    grid = np.array(
        [
            0.0,
            0.0004,
            0.002,
            0.004,
            0.008,
            0.01,
            0.015,
            0.025,
            0.05,
            0.10,
            0.125,
            0.139,
            0.15,
            0.17,
            0.19,
            0.199,
            0.2,
            0.24,
            0.3,
            0.4,
            0.5,
            0.56,
            0.64,
            0.7,
            0.71,
            0.72,
            0.75,
            0.80,
            0.85,
            0.90,
            0.95,
            1.0,
            1.1,
            1.3,
            1.5,
            1.7,
            1.9,
            2.0,
            2.1,
            2.2,
            2.39,
        ]
    )
    d = np.array(
        [
            [w, u, v]
            for w in grid
            for u in grid
            if u < 0.201 and u <= w
            for v in grid
            if v <= u and (u == v or v == 0 or u == w)
        ]
    )
    A = 1 - d / (4 * t)
    return grid / (4 * t), np.c_[A[:, 0], A[:, 1] / A[:, 0], A[:, 2] / A[:, 1]]
