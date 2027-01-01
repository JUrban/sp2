"""Fast display of missed pair and triple inequalities between grid nodes."""

import numpy as np
from model import grid, bw, Model, P, basis, chord, cap
from solve import unvec
import sys


def evaluate(M, x, z, v):
    y = z[v]
    W = np.zeros(len(v))
    for k in range(3):
        ii, jj, ll = v[:, [k, (k + 1) % 3, (k + 2) % 3]].T
        a, b, c = z[ii], z[jj], z[ll]
        W += np.where((a == 2) & (b == 2), chord(c)[1], 0)
        f = basis(z, 0, M.cond) @ x[M.names["c"]]
        W -= 0.5 * (cap(a) * f[jj] + cap(b) * f[ii])
        H = P(M.D, c / 4 - a * b / 16, 15, (1 - a * a / 16) * (1 - b * b / 16))
        for d in range(M.D + 1):
            V = basis(z, d, M.B)
            C = V @ x[M.names[d]][unvec(M.sizes[d])] @ V.T
            W += C[ii, jj] * H[d]
    return W / 3


def worst(M, x, z, T):
    P = M.pairs(z) @ x
    C = M.multiplier(z) @ x
    W = evaluate(M, x, z, np.searchsorted(z, T))
    for t, p in [(z[1:], P[1:]), (z, C), (T, W)]:
        k = np.argsort(p)[-4:][::-1]
        print("max", np.round(p[k], 10), np.round(t[k].T if t.ndim == 2 else t[k], 6))
    return W


def fine(n):
    z = np.r_[np.linspace(-4, -3, n + 1), np.linspace(-2, -1, n + 1), np.linspace(0, 1, n + 1), 2]
    return grid(np.round(z, 10))


if __name__ == "__main__":
    n = int(sys.argv[1])
    z, T = fine(n)
    for f in sys.argv[2:]:
        data = np.load(f)
        M = Model(tuple(data["B"]), int(data["D"]))
        x = data["x"]
        print("path", f, "gap", M.pairs(bw[:1]) @ x)
        W = worst(M, x, z, T)
