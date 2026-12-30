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
# leg cutoff, slope, lower excluded cutoff, angle cutoff, rate
S = []
for h, k in [(0.002, 516.997), (0.01, 525.195)]:
    S.extend([(h, 0, -1, h, k), (h, 1 / h, -1, h, k), (h, 0, 0.002 if h > 0.002 else 0.0001, h, k)])
S += [(0.01, 0, 0.005, 0.01, 525.195), (0.01, 0, 0.008, 0.01, 525.195)]
if C in (1, 2, 3, 4):
    S += [(0.01, 0, -1, 0.02, 530), (0.01, 0, 0.002, 0.02, 530)]
if C in (2, 3, 4):
    K = [0, 0, 500, 520, 530][C]
    for h in [0.04, 0.1, 0.4]:
        S.extend([(h, 0, -1, h, K), (h, 1 / h, -1, h, K)])
if C == 5:
    S = [(0.01, 0, -1, 0.01, 10000.0)]
if C == 6:
    S = [(0.01, 0, -1, 0.01, 480.0)]
h, rate, cut, w, price = np.array(S).T


def marks(X):
    u = X[..., None]
    return np.where((u <= h) & (u > cut), 1 - rate * u, 0)


def single(t, Y):
    return marks(4 * t * Y) * price / 500


def tri(t, X):
    a, b, c = X.T
    U = 4 * t * (1 - np.array([a, a * b, a * b * c]))
    M = marks(U)
    T = np.minimum(np.roll(M, 1, axis=0), np.roll(M, -1, axis=0))
    return (2 / 500) * (T * (U[:, :, None] <= w)).sum(0) / (a * a * b).clip(1.0e-24)[:, None]


def choose(t):
    y = grid / (4 * t)
    d = np.array(list(combinations_with_replacement(grid[grid <= 0.4], 3)))
    d = d[(d[:, 0] < 0.006) | (d[:, 0] == d[:, 1]) | (d[:, 1] == d[:, 2])]
    A = 1 - d / (4 * t)
    return y, np.c_[A[:, 0], A[:, 1] / A[:, 0], A[:, 2] / A[:, 1]]
