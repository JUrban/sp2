"""Numerical search for the height-dependent integer and threshold."""

import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "order"))
from find_scores import tail, iprob, rho1, rho2, den
from functools import cache
import json


@cache
def geometry():
    p = np.arange(75, 190) / 200.0
    t = (np.arange(10, 185) + 0.5) / 200.0
    c = 1.5

    def axes(s):
        return t / np.sqrt(1 - t * t) * np.sqrt((4 - s) / (4 + s))

    B = np.array([iprob(p, p, rho1(s, c)) for s in (2, 1, 0, -1)])
    D = np.array([iprob(p[:, None], axes(s), rho2(s, c), m=31) for s in (2, 1, 0, -1)])
    E = np.array([iprob(p[:, None], axes(s), rho2(s, c, 2.5), m=31) for s in (2, 1, 0)])
    return p, t, B, D, E


def gen(k=56):
    p, t, B, D, E = geometry()
    w = np.array([k, k, 0.6 * k, 6])
    e = np.array([10, 8, 2])
    gain = tail(p, 15)[:, None] - np.tensordot(w, D, axes=1) - np.tensordot(e, E, axes=1)
    K = np.arange(1, 150)[:, None, None]
    M = (2 * gain[None, :, :] - (w @ B)[None, :, None] / K) / (K + 1)
    i = M.max(axis=0).argmax(axis=0)
    j = 1 + M.max(axis=1).argmax(axis=0)
    return np.c_[np.rint(p[i] * 1000), j].astype(int).tolist()


def approx(row, lo):
    p, t, B, D, E = geometry()
    i, j = np.array(row).T
    i = i // 5 - 75
    c = 1.5
    w = (t > lo / 200.0) * den(t, 16) / 200.0 / (j + 1)
    A = 2 * tail(p[i], 15) @ w
    F = B[:, i] @ (w / j) + 2 * D[:, i, np.arange(len(i))] @ w
    T = E[:, i, np.arange(len(i))] @ w
    # expected removed unordered edges, counted per directed pair
    edge = 0
    # sphere of dimension 16, use a separate quadrature
    if lo != 10:
        h = lo / 200.0
        x, z = np.polynomial.legendre.leggauss(90)
        a = h + (1 - h) * (x + 1) / 2.0
        edge = (
            0.5
            * np.dot(
                z,
                den(a, 16) * tail((h + c / 4 * a) / np.sqrt((1 - a * a) * (1 - (c / 4) ** 2)), 15),
            )
            * (1 - h)
            * 0.5
        )
    X = A - edge
    return np.r_[(1 if lo == 10 else 0.5) / X, F / X, T / X]


def main():
    rows = []
    for k, lo in ((60, 87), (120, 90), (47, 87), (88, 87)):
        cfg = gen(k)
        rows.append([k, lo, cfg[lo - 10 :]])
        print(k, lo, np.round(approx(cfg, lo) * np.r_[1.0, np.full(7, 1.0e9)]).astype(int))
    Path("proposed.json").write_text(json.dumps(rows) + "\n")


if __name__ == "__main__":
    main()
