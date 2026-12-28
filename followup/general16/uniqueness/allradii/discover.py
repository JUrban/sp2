"""Numerical discovery for the two tables. Run in an empty scratch directory.

SciPy/HiGHS versions can give different tables. Verify any output separately.
"""

import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.special import jv

from extract import extract

M = np.array([8250, 270000])
radii = np.array([2.0, 2.6])
opt = {"primal_feasibility_tolerance": 1e-8, "dual_feasibility_tolerance": 1e-9}


def angular():
    # Force normalized 2 x 2 diagonal dominance at each sampled degree.
    top = 35
    ends = [(a * a + b * b - 4) / (2 * a * b) for a, b in [(2, 2), (2, 2.6), (2.6, 2.6)]]
    grid = []
    for end in ends:
        x = np.arange(-0.98, end, 0.005)
        grid.append(np.r_[x[x < end - 1e-8], end])
    C = []
    for i, x in enumerate(grid):
        h = [np.ones_like(x), x]
        for j in range(1, top):
            h.append(((2 * j + 14) * x * h[-1] - j * h[-2]) / (j + 14))
        C.append(
            np.hstack(
                [np.array(h) if i == k else np.zeros((top + 1, len(t))) for k, t in enumerate(grid)]
            )
        )
    eq = np.array([c[0] for c in C])
    W = np.vstack([s * C[1][1:] - C[i][1:] for i in [0, 2] for s in [-1, 1]])
    rhs = [M[0] - 1, math.sqrt(M[0] * M[1]), M[1] - 1]
    d = eq.shape[1]
    result = linprog(
        np.r_[np.zeros(d), -1],
        A_ub=np.c_[W, np.ones(len(W))],
        b_ub=np.ones(len(W)),
        A_eq=np.c_[eq, np.zeros(3)],
        b_eq=rhs,
        bounds=[(0, None)] * d + [(None, None)],
        method="highs-ds",
        options=opt,
    )
    if not result.success or result.fun >= 0:
        sys.exit(result.message)
    print("Sampled angular slack", -result.fun)
    data = {}
    i = 0
    for j, x in enumerate(grid):
        w = result.x[i : i + len(x)]
        data[f"t{j}"] = x[w > 0]
        data[f"v{j}"] = w[w > 0]
        i += len(x)
    np.savez("angles.npz", **data)


def omega(d, x):
    return math.gamma(d / 2) * (x / 2) ** (1 - d / 2) * jv(d / 2 - 1, x)


def radial():
    # Variables are levels divided by c, shell masses divided by M,
    # mixture weight, tail divided by c, and Fourier slack.
    cap = 17 / 160
    target = 0.064001 / cap
    edge = np.linspace(2, 6, 161)
    k = np.arange(0.0, 35, 0.012)
    k[0] = 1e-5
    volume = math.pi**8 / math.gamma(9)
    A = cap * volume * edge**16 * omega(18, k[:, None] * edge)
    B = omega(16, k[:, None] * radii)
    n = len(edge) - 1
    a = np.c_[-np.diff(A, axis=1), -B * M, np.zeros(len(k)), A[:, -1], np.ones(len(k))]
    inner = np.where(edge[:-1] < 4.6 - 1e-8)[0]
    extra = np.zeros((len(inner) + 2, a.shape[1]))
    extra[np.arange(len(inner)), inner] = 1
    extra[: len(inner), -3] = 1
    extra[len(inner) :, n : n + 2] = np.eye(2)
    extra[len(inner) :, -3] = -1
    rhs = np.r_[np.ones(len(k) + len(inner)), np.zeros(2)]
    a = np.vstack([a, extra])
    cost = np.zeros(a.shape[1])
    cost[-1] = -1
    bounds = [(0, 1)] * (n + 3) + [(target, target), (-10, 1)]
    scale = np.maximum(1, np.abs(a).max(1) / 1e5)
    result = linprog(
        cost,
        A_ub=a / scale[:, None],
        b_ub=rhs / scale,
        bounds=bounds,
        method="highs-ipm",
        options=opt,
    )
    if not result.success or result.fun >= 0:
        sys.exit(result.message)
    p, rho, d = result.x[-3:]
    print("Sampled Fourier slack", d, "p", p)
    print("Relative shell weights", result.x[n : n + 2])
    if not np.allclose(result.x[n : n + 2], p):
        sys.exit("Shell weights do not saturate")
    jumps = np.diff(np.r_[0, cap * result.x[:n], rho * cap])
    used = abs(jumps) > 1e-13
    np.savez("test6.npz", r=edge[used], beta=jumps[used], p=p)


if __name__ == "__main__":
    if any(Path(f).exists() for f in ("angles.npz", "test6.npz", "angles.txt", "levels.txt")):
        sys.exit("Run discovery in a fresh directory")
    angular()
    radial()
    extract(Path.cwd())
