"""Add rows on a denser grid, using the current trial as a separation test."""

import numpy as np
from model import *
from solve import default_grid, fixed
from scan import evaluate
import sys


def gridn(n, step=0):
    def nodes(a):
        return a + np.r_[0.0, (np.arange(n) + step) / n % 1, 1.0, 0.001, 0.01, 0.99, 0.999]

    s = np.unique(
        np.round(
            np.r_[
                nodes(-4),
                nodes(-2),
                nodes(0),
                2.0,
                -3.8,
                -3.8001,
                -3.790,
                -3.05505,
                -3.03,
                -3.08,
                0.875,
                0.915,
                0.945,
            ],
            10,
        )
    )
    i, j = np.triu_indices(len(s))
    l = len(s) - j
    k = len(s) - 1 - (np.arange(l.sum()) - np.repeat(l.cumsum() - l, l))
    v = np.c_[np.repeat(i, l), np.repeat(j, l), k]
    x, y, z = s[v].T / 4
    m = 1 + 2 * x * y * z - x * x - y * y - z * z >= -1.0e-11
    return s, v[m]


def cut(M, a, n, it):
    s, v = gridn(n, 0.0 if it % 2 == 0 else 0.5)
    w = evaluate(M, a, s, v)
    u = s[v]
    b = M.pairs(s) @ a
    c = M.multiplier(s) @ a
    mu = min(2, max(0.05, a[-2])) * 0.92
    w += mu * 1.0e-6 * np.sum(np.where(u <= -3, 4 + u, abs(u - np.round(u))), axis=1)
    g = s[(b > 1.0e-10) | (c > 1.0e-10)]
    p = np.flatnonzero(w > 1.0e-11)
    # Highest rows and representatives across boxes.
    p = p[np.argsort(-w[p])]
    if len(p):
        r = s[v[p]]
        lab = np.round(r * 6).astype(int)
        _, ix = np.unique(lab, axis=0, return_index=True)
        _, ix2 = np.unique(np.searchsorted([-3.8, -2.5, -0.5, 1.5], r), axis=0, return_index=True)
        p = p[np.unique(np.r_[ix[:0], np.sort(ix)[:350], ix2, np.arange(min(40, len(p)))])]
    print(
        "cut", len(s), len(w), "maxima", max(b), max(c), max(w), "count", len(g), len(p), flush=True
    )
    return g, s[v[p]]


def cycle(M, t, T, first=None):
    k = int(os.getenv("LOOPS", "8"))
    path = os.getenv("SAVE")
    base = T
    a = first
    seed = np.random.default_rng(2027)
    for it in range(k):
        if a is not None:
            g, r = cut(M, a, int(os.getenv("GRIDN", "35")), it)
            t = np.unique(np.r_[t, g])
            T = np.unique(np.r_[T, r], axis=0)
            if len(T) > 4100:
                u = T
                w = evaluate(M, a, np.unique(T), np.searchsorted(np.unique(T), u))
                weight = np.prod(np.where(T <= -3, 50.0, 1.0), axis=1)
                choose = np.argsort(w / weight)[-2800:]
                T = np.unique(
                    np.r_[
                        T[choose], r, T[supported(T)], T[seed.choice(len(T), 160, replace=False)]
                    ],
                    axis=0,
                )
        if path:
            os.environ["SAVE"] = f"{path}.{it}"
        print("step", it, len(t), len(T), flush=True)
        a = fixed(M, t, T)
        if a is None:
            break
        if os.getenv("RESCALE") and path:
            os.environ["WARM"] = f"{path}.{it}.npz"
    return a


if __name__ == "__main__":
    B = tuple(map(int, sys.argv[1].split(",")))
    M = Model(B, int(sys.argv[2]))
    t, T = default_grid(int(sys.argv[3]))
    w = os.getenv("START")
    a = np.load(w)["x"] if w else None
    if w:
        t, T = np.load(w)["t"], np.load(w)["T"]
    cycle(M, t, T, a)
