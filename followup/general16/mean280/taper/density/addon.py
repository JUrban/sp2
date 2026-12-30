import numpy as np, os
from itertools import combinations_with_replacement

C = int(os.getenv("MEAN", "0"))
grid = np.array(
    [
        0,
        0.0001,
        0.001,
        0.002 - 1.0e-10,
        0.00200000001,
        0.0025,
        0.0030001,
        0.005,
        0.00684,
        0.008,
        0.01 - 1.0e-10,
        0.01000000001,
        0.011,
        0.014,
        0.017,
        0.018,
        0.01912,
        0.02 - 1.0e-10,
        0.0200000001,
        0.021,
        0.02404,
        0.04,
        0.05,
        0.07,
        0.095,
        0.1 - 1.0e-10,
        0.10000001,
        0.2,
        0.4,
        0.7,
        1.0,
        1.4,
        1.8,
        1.9999,
    ]
)
# linear tent on two legs, angular tent _or_ opposite leg, angular penalty, estimated K
if C == 0:
    S = [(0.4, 0.4, 0, 10000.0)]
if C == 1:
    S = [(0.4, 0.4, 0, 520.0), (0.2, 0.2, 0, 520.0), (0.1, 0.1, 0, 520.0)]
if C == 2:
    S = [(0.4, 0.4, 22, 520.0), (0.2, 0.2, 22, 520.0), (0.1, 0.1, 22, 520.0)]
if C == 3:
    S = [(0.2, 0.4, 22, 520.0), (0.1, 0.4, 22, 518.0), (0.05, 0.4, 22, 516.0)]
if C == 4:
    S = [(0.4, 0.4, 0, 525.0), (0.2, 0.2, 0, 520.0), (0.1, 0.1, 0, 517.0)]
if C == 5:
    S = [(0.2, 0.4, 22, 510.0), (0.1, 0.4, 22, 505.0), (0.05, 0.4, 22, 500.0)]
if C == 6:
    S = [(0.4, 0.4, 0, 510.0), (0.2, 0.2, 0, 505.0), (0.1, 0.1, 0, 500.0)]
if C in (7, 8, 9, 10, 11, 12):
    q = [0.2, 0.1, 0.05, 0.025, 0.02, 0.02][C - 7]
    K = [520, 520, 520, 520, 515, 525][C - 7]
    S = [(0.15, q, 20, K), (0.1, q, 20, K - 2), (0.05, q, 20, K - 4)]
h, side, slope, K = np.array(S).T


def marks(X):
    return (1 - X[..., None] / h).clip(0, 1)


def single(t, Y):
    return marks(4 * t * Y) * K / 500


def tri(t, X):
    a, b, c = X.T
    U = 4 * t * (1 - np.array([a, a * b, a * b * c]))
    M = marks(U)
    V, W = np.roll(U, -1, axis=0) + 4, np.roll(U, 1, axis=0) + 4
    A = (V + W - 4 - U) / (2 * np.sqrt(V * W))
    p = A[..., None] - 0.5
    E = np.where(
        slope > 0,
        np.clip(1 + 8 * p / side, 0.0, 1.0) - slope * p.clip(0),
        np.maximum(0, 1 - U[..., None] / side),
    )
    T = np.roll(M, 1, axis=0) * np.roll(M, -1, axis=0)
    return (2 / 500) * (T * E).sum(0) / (a * a * b).clip(1.0e-24)[:, None]


def choose(t):
    y = grid / (4 * t)
    d = np.array(list(combinations_with_replacement(grid[grid <= 0.4], 3)))
    d = d[(d[:, 0] < 0.006) | (d[:, 0] == d[:, 1]) | (d[:, 1] == d[:, 2])]
    A = 1 - d / (4 * t)
    return y, np.c_[A[:, 0], A[:, 1] / A[:, 0], A[:, 2] / A[:, 1]]
