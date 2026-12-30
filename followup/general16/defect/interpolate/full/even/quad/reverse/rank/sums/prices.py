"""Numerical search for the transfer amounts in the projection bound."""

from levels import *
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import json, warnings

warnings.filterwarnings("ignore", message=".*threads.*")


def fit(T, w):
    d, l, h, k, b = np.array(T, dtype=float).T
    g, y = np.array([row(t, w) for t in T], dtype=float).T
    C = PARAMS[w][0]
    n = len(k)
    i, j = np.triu_indices(n)
    ok = (d[i] + d[j] <= 15) & (h[i] * h[j] >= 0.25 - 1e-10)
    i = i[ok]
    j = j[ok]
    y0 = y / b
    A = 1 / b[i] - 2 / (w * w * np.minimum(k[j], b[i]))
    D = 1 / b[j] - 2 / (w * w * np.minimum(k[i], b[j]))
    rhs = y0[i] + y0[j] - C * g[i] * g[j] / w - 2
    # Choose t in [0,y] and maximize common residual.
    ids = np.nonzero(i == j)[0]
    for q in range(100):
        u = np.arange(len(ids))
        M = coo_matrix(
            (
                np.r_[A[ids], D[ids], np.ones(len(ids))],
                (np.tile(u, 3), np.r_[i[ids], j[ids], n + 0 * u]),
            ),
            shape=(len(ids), n + 1),
        ).tocsr()
        res = linprog(
            np.r_[np.zeros(n), -1],
            M,
            rhs[ids],
            bounds=[(0, v) for v in y] + [(None, None)],
            method="highs-ipm",
            options=dict(threads=1),
        )
        assert res.success
        t = res.x[:n]
        slack = rhs - A * t[i] - D * t[j]
        if min(slack) > 1e-5:
            break
        ids = np.unique(np.r_[ids, np.argsort(slack)[: n * 2]])
        if min(slack) + res.fun >= -1e-7:
            break
    print(w, q, len(ids), min(slack))
    assert min(slack) > 1e-6
    return [min(int(100000 * v), int(100000 * row(z, w)[1])) for v, z in zip(t, T, strict=True)]


if __name__ == "__main__":
    data = json.loads(Path("caps.json").read_text())
    T = list(types(dict(zip(tests(), [r[0] for r in data], strict=True))))
    a = [fit(T, w) for w in (8, 16)]
    Path("transfer.json").write_text(json.dumps(a, separators=(",", ":")) + "\n")
