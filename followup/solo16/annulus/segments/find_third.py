"""Search for a two-sphere cap on partners at squared distance eight without common contacts."""

import numpy as np
import cvxpy as cp
import json


def gang(t, k):
    t = np.array(t, float)
    Z = [np.ones_like(t), t]
    for j in range(1, k):
        Z.append(((2 * j + 14) * t * Z[-1] - j * Z[-2]) / (14 + j))
    return np.array(Z)


def attempt(n=4260, m=20000, k=14, grid=600):
    F = gang(np.arange(3) / 4, k)[::2]
    G = gang(np.r_[np.linspace(0, 1, grid), [2, 3]] / np.sqrt(32), k)[::2]
    H = gang(np.r_[np.linspace(-1, 0.375, grid), [0.5, 0.625, 0.75]], k)
    f = cp.Variable(k // 2 + 1)
    g = cp.Variable(k // 2 + 1)
    h = cp.Variable(k + 1)
    mar = cp.Variable()
    res = f[0] + 2 * g[0] + h[0] - (2 * cp.sum(f) / n + cp.sum(h) / m)
    C = [h[1::2] >= mar, F.T @ f <= -mar, G.T @ g <= -mar, H.T @ h <= -mar]
    for j in range(1, k // 2 + 1):
        a, b, c = f[j], h[2 * j], g[j]
        C.append(cp.SOC(a + b - 2 * mar, cp.hstack((a - b, 2 * c))))
    C.extend([res >= mar * 4, 2 * cp.sum(f) / n + cp.sum(h) / m <= 100])
    pb = cp.Problem(cp.Maximize(mar), C)
    pb.solve(
        solver="CLARABEL", tol_gap_abs=1.0e-10, tol_gap_rel=1.0e-9, tol_feas=1.0e-10, max_threads=1
    )
    print(n, m, k, mar.value, pb.status, flush=True)
    assert mar.value > 0
    F0 = f.value
    G0 = g.value
    H0 = h.value
    return [np.rint(row * 10000).astype(int).tolist() for row in [F0, G0, H0]]


if __name__ == "__main__":
    print(json.dumps(attempt()))
