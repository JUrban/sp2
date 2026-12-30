"""Regenerate rates.json. Numerical search only. Requires NumPy and SciPy."""

from pathlib import Path
import json, sys
import numpy as np
from scipy.optimize import linprog


def zonal(t, n, d):
    y = [np.ones_like(t), t]
    for j in range(1, d):
        y.append(((2 * j + n - 2) * t * y[-1] - j * y[-2]) / (n - 2 + j))
    return np.array(y[1:]).T


def cap(t):
    x = np.maximum(t, 0)
    s = x / (1 + 2 * x)
    a = 1 / np.maximum(16 * s, 0.1)
    f3 = 14 * (1 - s) * (2 + 15 * s) / (1 - 14 * s * s)
    f4 = 28 * (1 - s) * (1 + a) ** 2 / (3 / 16 - s + 2 * a * (1 - s) + (1 - 14 * s) * a * a)
    p = np.select(
        [t < -0.5, t < 0, t <= 1 / 3],
        [0, np.minimum(15, -1 - 1 / np.minimum(t, -1.0e-10)), f3],
        default=f4,
    )
    return np.where(t < 0, np.floor(p + 1.0e-10), p)


def fit(N, h):
    t = np.unique(np.r_[np.linspace(-1, 0.5, 12001), [-1 / k for k in range(2, 17)]])
    s = cap(t)
    B = zonal(t, 16, 8)
    C = zonal((4 * t - 1) / 3, 15, 5)
    V = (t == 0.5).astype(float)[:, None]
    H = V @ (np.r_[np.ones(5), 1 - 2 * h][None, :])
    T = np.c_[C, np.ones(len(C))]
    M = np.r_[np.c_[B, H, -np.ones(len(B))], np.c_[B, H + s[:, None] * T, -np.ones(len(B))]]
    R = -np.r_[V, V].ravel() - 4.0e-7
    obj = np.r_[np.ones(8), np.zeros(5), h * h, N - 1]
    bounds = [(0, None)] * 14 + [(0, None if N else 0)]
    p = linprog(
        obj,
        M,
        R,
        bounds=bounds,
        method="highs-ds",
        options=dict(
            threads=1, primal_feasibility_tolerance=1.0e-9, dual_feasibility_tolerance=1.0e-9
        ),
    )
    if not p.success:
        raise RuntimeError(p.message)
    return np.rint(p.x * 10**11).astype(int).tolist()


def main(out):
    data = []
    for N, h, k in [
        (0, 526, 525.85),
        (6999, 519, 519.28),
        (6934, 517, 517.35),
        (4320, 432, 432.29),
        (1386, 280, 279.94),
    ]:
        data.append([N, h, str(k), fit(N, h)])
    Path(out).write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
