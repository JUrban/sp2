import numpy as np, os
from itertools import combinations_with_replacement

C = int(os.getenv("MEAN", "0"))
band = np.array([0.003, 0.005, 0.008])
K = np.array([526.94, 528.87, 531.78])
if C == 1:
    K = K * 0 + 500
if C == 2:
    K = K * 0 + 450
if C == 3:
    K = K * 0 + 280
if C == 4:
    K = K * 0 + 1.0e4
if C >= 100:
    K = K * 0 + C


def single(t, Y):
    return (4 * t * Y[:, None] <= band) * K / 500


def tri(t, X):
    a, b, c = X.T
    G = 4 * t * (1 - a * b * c)
    return (6 / 500) * (G[:, None] <= band) / (a * a * b).clip(1.0e-24)[:, None]


grid = np.sort(
    np.r_[
        0,
        0.00013,
        0.001,
        0.002,
        0.00200000001,
        0.0025,
        0.004,
        0.00684,
        0.01,
        0.01000000001,
        0.015,
        0.018,
        0.01912,
        0.02404,
        0.04,
        0.07,
        0.1,
        0.2,
        0.4,
        0.7,
        1.0,
        1.4,
        1.8,
        1.9999,
        band,
        band + 1.0e-10,
        band - 1.0e-10,
    ]
)


def choose(t):
    y = grid / (4 * t)
    d = np.array(list(combinations_with_replacement(grid[grid < 0.02], 3)))
    A = 1 - d / (4 * t)
    return y, np.c_[A[:, 0], A[:, 1] / A[:, 0], A[:, 2] / A[:, 1]]
