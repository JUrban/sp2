"""Floating-point residuals for saved finite samples. Does not verify unsampled conditions."""

import sys
import numpy as np
from scipy.special import eval_genlaguerre, jv
from math import comb, factorial


def inspect(name, path, extra):
    f = np.load(path)
    x, a, p, s, F = [f[q] for q in ["x", "a", "p", "s", "F"]]
    n = len(p)
    assert a[0] == 0.0 and x[0] == 0.0 and s[0] == 1.0
    U = F.reshape(len(x), n, n)
    scale = np.ones((len(x), n))
    scale[:, 0] = s
    V = scale[:, :, None] * scale[:, None, :] * U
    y = np.r_[np.geomspace(0.01, 0.5, 6), np.arange(0.6, 8.0, 0.22), np.arange(8.0, 18.0, 0.55)]
    if extra:
        y = np.arange(0.001, 120.0, 0.008)
    grid = 0.0
    err = [
        0.0,
        -np.linalg.eigvalsh(U).min(),
        abs(U - U.transpose(0, 2, 1)).max(),
        abs(U[:, 0, 0] - 1).max(),
        abs(U[0, 0, 1:] - np.sqrt(p[1:])).max(),
    ]
    for i in range(1, n):
        diag = U[:, i, i]
        r = np.sqrt(4 * np.pi * y[:, None] * a[i] * x[None, 1:])
        H = factorial(7) * (r / 2) ** -7 * jv(7, r)
        grid = max(grid, (np.exp(-y) - (diag[0] + H @ diag[1:])).max())
        err.extend([p[i] - diag[0], abs(diag.sum() - 1.0), abs(np.pi * a[i] * x @ diag / 8 - 1)])
    cross = 0.0
    maxn = 10 if not extra else 40
    eq = 0.0
    for i in range(1, n):
        for j in range(i):
            t = np.pi * (a[i] - a[j]) * x
            b = np.sqrt(p[i] / (p[j] if j > 0 else 1.0))
            w = V[:, i, j] * (b * np.exp(-t / 2))
            eq = max(eq, abs(w.sum() - 1))
            for k in range(1, maxn + 1):
                u = eval_genlaguerre(k, 7, t) @ w / comb(k + 7, 7)
                cross = max(cross, -u, u - 1)
    print(
        "%s check %s matrix %.3g  zero %.3g  radial %.3g  excited %.3g"
        % (name, "extra" if extra else "fitted", max(err), eq, grid, cross)
    )
    if not extra:
        if max(max(err), eq, grid, cross) > 2e-8:
            raise ArithmeticError("large residual")


if __name__ == "__main__":
    for name in ["bw", "cyclic", "tapered"]:
        for ext in [False, True]:
            inspect(name, "m2" + name + ".npz", ext)
