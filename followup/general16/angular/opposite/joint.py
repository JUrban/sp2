import numpy as np
from scipy.special import eval_gegenbauer as G
import cvxpy as cp, scipy.sparse as sp, os


def interp(x, gp):
    j = np.clip(np.searchsorted(gp, x), 1, len(gp) - 1)
    a = np.clip((x - gp[j - 1]) / (gp[j] - gp[j - 1]), 0.0, 1.0)
    i = np.arange(len(x))
    return sp.csr_matrix((np.r_[1 - a, a], (np.r_[i, i], np.r_[j - 1, j])), shape=(len(x), len(gp)))


class Quad:
    def __init__(self, T, cons):
        K = int(os.environ.get("K", "6"))
        N = int(os.environ.get("N", "32"))
        F = float(os.environ.get("F", "128"))
        ep = 1.0 / F
        J = int(os.environ.get("J", "0"))
        s = np.unique(
            np.r_[
                1.0 + np.arange(2 * N + 2) / N, 1.0 + ep, 1.58, 1.59, 1.60, 1.604, 1.61, 1.64, 2.4
            ]
        )
        s = s[s <= 3 + 4 / F + 0.5 / N]
        self.r = s
        self.T = T
        self.V = cp.Variable((len(s), K + 1), nonneg=True)
        W = self.V
        a = np.zeros((len(s), K + 1))
        a[:, 0] = np.where(s >= 1.61, 0, np.minimum(542.0, np.clip(540 - (s - 1) * 805, 90, 560)))
        if J == 0:
            a[1:, 0] = 0.0
        ia = np.where(a[:, 0] == 0)[0]
        cons.append(W[ia, 0] == 0.0)
        self.lin = a[:, 0]
        # Discrete grid condition at the center height, ignoring all perturbation cost
        i, j = np.where(np.triu(s[:, None] + s[None, :] <= 4 + 4 * ep + 1e-8))
        k = np.arange(K + 1)
        r = 6.5
        u0 = G(k, r, 1)

        def term(i, j):
            q = 1.0 - 2 * s[j] / (4 - s[i])
            return cp.sum(cp.multiply(G(k, r, q[:, None]) / u0, W[i, :]), axis=1)

        cons.append(term(i, j) + term(j, i) <= 0.0)
        self.diag = 1.0e-6 * (cp.sum(W, axis=1) - 2 * cp.multiply(a[:, 0], W[:, 0]))
        self.edge = 1.0e-6 * cp.multiply(a[:, 0] ** 2, W[:, 0])
        self.h = lambda v: (1 - F * v).clip(0)

    def row(self, y):
        return interp(1 + self.T * y, self.r) @ self.edge

    def term(self, L, i):
        T = self.T
        x, y, z = L.T

        def add(x, y, d, f):
            u = 2 * self.h(x * T) * self.h(y * T) * f
            return sp.diags(u) @ interp(d, self.r)

        if i:
            r = 1 + T * x
            s = 1 + T * y
            hi = r + s + 2 * np.sqrt(r * s)
            A = add(x, y, hi + z * (1 + T - hi), 1.0)
        else:
            u, v, w = 1 - x, 1 - x * y, 1 - x * y * z
            A = add(u, v, 1 + T * w, 1) + add(u, w, 1 + T * v, z) + add(v, w, 1 + T * u, y * z)
        return A @ self.diag
