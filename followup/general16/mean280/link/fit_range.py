"""Numerical generation of bands.json. The proof uses rational inequalities only."""

from pathlib import Path
from math import comb
import json, sys
import numpy as np
from scipy.optimize import linprog


def zonal(t, n, d):
    y = [np.ones_like(t), t]
    for j in range(1, d):
        y.append(((2 * j + n - 2) * t * y[-1] - j * y[-2]) / (n - 2 + j))
    return np.array(y)


def fit(h, b, u, N=0, d=8, e=5, g=10000, margin=5.0e-7):
    # width h is the maximal excess squared length beyond 4
    a = 0.5 - b / 8
    c = 1 - 2 / (4 + h)
    assert a >= c * c
    j = np.arange(1, 16, dtype=float)
    nodes = (2 * a * a * j / (1 + (j - 1) * c)) - 1.0
    D = (c - a) ** 2 / (2 * (1 - c))
    Y = 2 * a * a / (c + D) - 1
    t = np.unique(
        np.r_[np.linspace(-1, c, g + 1), np.linspace(a, c, int(np.sqrt(g)) + 1), nodes, Y, 0, 1 / 3]
    )
    L = 2 * a * a / (1 + t).clip(1.0e-20)
    cap1 = np.floor((1 - c) / (L - c).clip(1.0e-14) + 1.0e-9)
    s = np.maximum(0, (c - L + D) / (1 - L - D).clip(1.0e-10))
    A = 1 / (16 * s).clip(0.05)
    f3 = 14 * (1 - s) * (2 + 15 * s) / (1 - 14 * s * s)
    f4 = 28 * (1 - s) * (1 + A) ** 2 / (3 / 16 - s + 2 * A * (1 - s) + (1 - 14 * s) * A * A)
    cap = np.where(t >= Y - 1.0e-12, np.where(t <= 1 / 3, f3, f4), np.minimum(15, cap1))
    cap = cap.clip(0)
    B = zonal(t, 16, d)[1:].T
    r = (t - c * c) / (1 - c * c)
    v = (t - a * a) / (1 - a * a)
    j = np.arange(e + 1)
    p = (1 - j / e)[:, None] * r + (j / e)[:, None] * v
    x = j / e
    D = np.array([[comb(e, k) * s**k * (1 - s) ** (e - k) for k in j] for s in x])
    vals = np.tensordot(np.linalg.inv(D), zonal(p, 15, e)[1:], axes=(1, 1))
    C = vals.transpose(0, 2, 1)
    C = np.concatenate([C, np.ones((*C.shape[:2], 1))], axis=2)
    V = (t >= a - 1.0e-13).astype(float)[:, None]
    R = -np.tile(V, (len(C) + 1, 1)).ravel() - margin
    h0 = V @ np.r_[np.ones(e), 1 - 2 * u][None, :]
    M = np.vstack(
        [
            np.c_[B, h0 + v, -np.ones(len(B))]
            for v in [np.zeros_like(h0)] + [cap[:, None] * cc for cc in C]
        ]
    )
    obj = np.r_[np.ones(d), np.zeros(e), u * u, N - 1]
    bounds = [(0, None)] * (len(obj) - 1) + [(0, None if N else 0)]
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
    assert 1 + p.x[d : d + e].sum() + (1 - 2 * u) * p.x[-2] > 0
    print(h, b, u, N, d, e, round(p.fun, 6), "slope", round(p.x[-1], 6), flush=True)
    return np.rint(p.x * 10**12).astype(int).tolist()


def main(out):
    data = []
    for h, b, u, N in [
        (2, 2, 522, 7031),
        (10, 10, 534, 7161),
        (40, 40, 575, 7670),
        (2, 2, 530, 0),
        (10, 10, 545, 0),
        (40, 40, 583, 0),
        (3, 3, 527, 7161),
        (4, 4, 528, 7161),
        (5, 5, 529, 7161),
        (6, 6, 530, 7161),
        (7, 7, 531, 7161),
        (8, 8, 532, 7161),
        (2, 10, 527, 7031),
        (10, 2, 529, 7161),
        (2, 40, 552, 7031),
        (10, 40, 553, 7161),
        (40, 10, 554, 7670),
        (0, 10, 525, 6999),
        (0, 40, 545, 6999),
        (2, 0, 521, 7031),
        (10, 0, 528, 7161),
        (2, 2, 433, 4320),
        (10, 10, 438, 4320),
        (40, 40, 463, 4320),
    ]:
        row = fit(h / 1000, b / 1000, u, N)
        val = sum(row[:8]) + row[-2] * u * u + row[-1] * (N - 1)
        rounded = val // 10**10 + 1
        data.append([h, b, N, u, "%d.%02d" % divmod(rounded, 100), row])
    Path(out).write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
