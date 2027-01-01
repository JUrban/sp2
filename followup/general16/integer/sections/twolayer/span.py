"""Try limited support on the full finite torus."""

from all import hmatrix
import numpy as np
from scipy.optimize import linprog


def bound(F, q, k, verbose=False):
    a, b = np.triu_indices(len(q))
    d = q[a] + q[b]
    x, y = a[d <= k], b[d <= k]
    d = q[x] + q[y]
    S = (F[a[:, None], x] * F[b[:, None], y] + F[a[:, None], y] * F[b[:, None], x]) / 2
    T = np.sqrt(S[0])
    S = S / T
    c = linprog(
        -S[0],
        -S,
        np.zeros(len(S)),
        bounds=[(1, 1) if i == 0 else (None, None if i < 4 else 0) for i in d],
        options={"time_limit": 20},
    )
    print(k, len(x), (-c.fun, 64 / -c.fun, (S @ c.x).min()) if c.success else c.message, flush=True)
    if c.success and verbose:
        z = c.x / T / (1 + (x != y).astype(float))
        for a, b, w in zip(x, y, z):
            if abs(w) > 1e-8:
                print(a, b, q[a], q[b], round(w, 9))
    return c


if __name__ == "__main__":
    for fold in [True, False]:
        F, q = hmatrix(fold)
        print(fold, q)
        for k in range(3, 14):
            c = bound(F, q, k)
            if c.success and -c.fun > 63.99999:
                bound(F, q, k, True)
                break
