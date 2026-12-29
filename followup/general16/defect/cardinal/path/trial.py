"""Sample a local allocation for a signed interpolation matrix. Diagnostic only."""

from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import maximum_flow
import sys

TOP = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(TOP / "localcell"), str(Path(__file__).resolve().parents[1])]
from card import C
from coords import inner

S = np.array(inner()[0]) / np.sqrt(8)
nodes = np.arange(0, 10.501, 0.001)
W = CubicSpline(nodes, C(nodes), extrapolate=False)
rng = np.random.default_rng(16)


def cen(x, r=2):
    return r * x / np.linalg.norm(x)


def flow(u, v, G):
    sc = 1e7
    m, n = len(u), len(v)
    y, l = np.where(G)
    A = coo_matrix(
        (
            (sc * np.r_[u, v, np.full(len(y), 2)]).astype(np.int32),
            (
                np.r_[np.full(m, m + n), np.arange(n) + m, y],
                np.r_[np.arange(m), np.full(n, m + n + 1), m + l],
            ),
        ),
        shape=(m + n + 2, m + n + 2),
    )
    return maximum_flow(A.tocsr(), m + n, m + n + 1).flow_value / sc


def axes():
    for name, h in [
        ("C", S[0]),
        ("D", np.array([-3] + [1] * 15)),
        ("S", np.eye(16)[0]),
        ("6", np.array(inner()[1][0])),
        ("R", rng.normal(size=16)),
    ]:
        yield name, cen(h, 1)


D = np.array(
    [0, 0.001, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.25, 2.5, 2.75, 3, 3.25, 3.5, 3.75, 4]
)


def weights(r):
    c = np.maximum(0, W(r))
    x = np.maximum(0, 4 - r)
    return np.stack(
        [
            c,
            c / (1 + c * 10),
            c / (1 + c * 30),
            c / (1 + c * 100),
            np.sqrt(c) * np.minimum(1, np.maximum(0.00001, x) / 0.25) ** 0.5,
            (x**3) / 1500,
            x * x / 4000,
            x / 6000,
        ]
    )


def capS(d, u):
    a = cen(u - cen(d, 1), 1)
    z = 4 + d @ d - 2 * np.linalg.norm(d) * (S @ u)
    h = z < 4 - 1e-8
    v = S[h]
    v = v - 2 * (v @ a[:, None]) * a[None, :]
    w = weights(z[h])
    return v, z[h], w / w.sum(axis=1, keepdims=True)


def evalp(d, A, B):
    a, r, v = A
    b, s, w = B
    z = r[:, None] + s[None, :] - d @ d + 2 * (a @ b.T)
    return np.array([flow(x, y, z < 4 - 1e-8) for x, y in zip(v, w)])


def test(n, it=500):
    d = cen(rng.normal(size=16), np.sqrt(n))
    data = []
    for i in range(it):
        u = cen(rng.normal(size=16), 1)
        t = cen(rng.normal(size=16), 1)
        A = capS(d, u)
        Q = capS(d, t)
        data.append(evalp(d, A, Q))
    print(n, np.round(np.quantile(data, [0, 0.02], axis=0), 4), flush=True)


def use(u, r):
    v = np.sqrt(r) * u
    pro = S @ v
    y1 = r + 4 + 2 * pro
    j = (y1 > 4 + 1e-8) & (y1 < 6 - 1e-8)
    ni = y1[j]
    cnt = -W(ni)
    data = []
    for i in range(0, len(ni), 512):
        d = v + S[j][i : i + 512]
        n = ni[i : i + 512]
        m = n[:, None] + 4 - 2 * (d @ S.T)
        p, k = np.where(m < 4 - 1e-10)
        mass = np.array([np.bincount(p, u, minlength=len(n)) for u in weights(m[p, k])])
        data.append(mass)
    if not data:
        return np.zeros(8)
    wt = np.concatenate(data, axis=1)
    return np.sum(cnt / wt, axis=1) * weights(r) / W(r)


if __name__ == "__main__":
    for r in D[2:-1]:
        y = np.array([use(u, r) for l, u in axes()])
        print("%5.3f" % r, *["%.3f" % v for v in y.max(0)], flush=True)
    for n in [4.1, 4.4, 4.8, 5.25, 5.5, 5.9]:
        test(n, 500)
