"""Choose shifted sections of the Blichfeldt inequality. Optional discovery only."""

from pathlib import Path
from math import comb
import json
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix


ann = Path(__file__).resolve().parents[4] / "solo16/annulus"
Q = np.array(json.loads((ann / "wide/lines.json").read_text())["rows"], float) * 1e-12
C = np.array([(-0.5) ** i * comb(6, i) / (7 + i) / (8 + i) for i in range(7)])


def area(h, r, t, b):
    w = r * b
    z = (2 - (t - h) ** 2 - (r - b) ** 2) / 2
    u = np.minimum(2, np.maximum(0, z) / np.maximum(w, 1e-30))
    return np.where(z >= 2 * w, z - w, w * (3003.0 / 32) * u**8 * np.polyval(C[::-1], u))


def low(a, u):
    p = 16 * (a - 10)
    i = np.minimum(95, np.maximum(0, np.floor(p).astype(int)))
    A = Q[i] + (p - i)[..., None] * (Q[i + 1] - Q[i])
    val = np.sum(A * ((u / 8) ** 2)[..., None] ** np.arange(4), axis=-1)
    return np.where((a >= 10) & (a <= 16), np.maximum(0.0, val), 0.0)


def cases(n):
    rows = []
    for j in (0, 1):
        a, u = np.meshgrid(
            np.linspace(10, 16, 6 * n + 1), np.arange(-4 * n if j else -16 * n, 4 * n + 1) / n
        )
        take = u**2 <= 16 * a + 1.0e-8
        a, u = a[take], u[take]
        u0 = -4 * np.sqrt(np.linspace(10, 16, 6 * n + 1))
        if not j:
            a, u = np.r_[a, np.linspace(10, 16, 6 * n + 1)], np.r_[u, u0]
        h = u / 4 + 2 * j
        r = np.sqrt(np.maximum(0, a - (u / 4) ** 2))
        f = low(a, u) + (2 - j) * low(a + 4 - u, 8 - u)
        rows.append(np.c_[h, r, f])
    y = np.vstack(rows)
    return y[y[:, 2] > 1.0e-12]


def kernel(y, g):
    h, r, f = y.T
    t, b = g.T
    return np.minimum(area(h[:, None], r[:, None], t, b) * 4320 / (f[:, None]), 1.0e6)


def grid(step):
    return np.array([[t, b] for t in np.arange(-4, 3.01, step) for b in np.arange(0, 4.01, step)])


def fit():
    start = cases(8)
    fine = cases(64)
    g = grid(0.25)
    for it in range(12):
        res = linprog(
            np.ones(len(g)),
            -csr_matrix(kernel(start, g)),
            -np.ones(len(start)),
            method="highs-ipm",
            options={"threads": 1},
        )
        assert res.success
        use = res.x > 1e-8
        k = kernel(fine, g[use]) @ res.x[use]
        print(it, res.fun, use.sum(), k.min(), len(start), flush=True)
        if k.min() > 0.99999:
            break
        samples = np.argsort(k)[:175]
        start = np.vstack((start, fine[samples[k[samples] < 0.99999]]))
    return [
        [round(t * 4), round(r * 4), max(100, int(np.ceil(1.0e7 * 1.065 * w)))]
        for (t, r), w in zip(g[use], res.x[use])
    ]


if __name__ == "__main__":
    table = fit()
    print(sum(z for x, y, z in table))
    Path("shift.json").write_text(json.dumps(table) + "\n")
