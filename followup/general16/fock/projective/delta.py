import numpy as np
from scipy.special import hyp0f1, eval_genlaguerre
from math import comb
import sys


def check(path):
    f = np.load(path)
    a, p, x, m = f["a"], f["p"], f["x"], f["s"]
    k = len(p)
    h = np.tile(np.sqrt(p), (len(x), 1))
    h[:, 0] = m
    F = f["F"].reshape(-1, k, k) * h[:, None, :] * h[:, :, None]
    xi = np.r_[
        0, np.geomspace(0.0001, 0.1, 9), np.arange(0.15, 4.0, 0.05), np.arange(4.0, 12.0, 0.25)
    ]
    A = hyp0f1(8, -(np.pi**2) * np.outer(xi, x))
    D = np.eye(k)
    for i in range(2, k):
        D[i, i - 1] = -1
    E = np.tile(D, (len(x), 1, 1))
    d = np.exp(-np.pi / 2 * np.outer(x, np.diff(a)))
    for i in range(2, k):
        E[:, i, i - 1] = -d[:, i - 1]
    b = E @ F @ E.transpose(0, 2, 1)
    base = np.r_[1, np.diff(p)]
    for B, label in [(b, "increments"), (F, "full")]:
        rows = []
        for i in range(1, k):
            for j in range(i):
                u = np.pi * x * (a[i] - a[j])
                c = (
                    B[:, i, j]
                    * np.exp(-0.5 * u)
                    / (base[j] if label == "increments" else (p[j] if j > 0 else 1.0))
                )
                L = np.array([eval_genlaguerre(n, 7, u) / comb(n + 7, 7) for n in range(13)])
                q = A @ (c[:, None] * L.T)
                r, n = np.unravel_index(q.argmin(), q.shape)
                rows.append((round(float(q[r, n]), 10), i, j, int(n), round(float(xi[r]), 6)))
        print(path, label, *sorted(rows)[:2])


if __name__ == "__main__":
    for path in sys.argv[1:]:
        check(path)
