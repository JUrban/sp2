"""Separate conditions on three-point marginals of continuous moments."""

import sys
from itertools import permutations

import numpy as np
from scipy import sparse

from implicit import Cone, Rank
from symmetric import elementary, heads, univariate

triples = np.array([[0, 1, 2], [0, 3, 4], [1, 3, 5], [2, 4, 5]])


def marginal(x):
    Y = np.sort(x[:, triples], axis=-1).reshape((-1, 3))
    W, J = np.unique(Y, axis=0, return_inverse=True)
    H = sparse.csr_matrix(
        (np.full(len(J), 0.25), (J, np.arange(len(J)) // 4)), shape=(len(W), len(x))
    )
    return W, H


def conditions(x, d, individual=True):
    """The constant-square matrix already occurs on four vertices."""
    t = x[:, np.array(list(permutations(range(3))))]
    r = univariate(t, d // 2)
    a, b, c = x.T
    z = (1 + x) * (0.5 - x)
    V = [("tri" + str(i), 2 * i, u) for i, u in enumerate(elementary(z), 1)]
    V.append(("triDet", 3, 1 + 2 * a * b * c - a * a - b * b - c * c))
    if individual:
        V.append(("triEdge", 2, np.ones(len(x))))
    for name, k, g in V:
        if k > d:
            continue
        deg = (d - k) // 2
        B = np.stack(
            [
                r[i, :, :, 0] * r[j, :, :, 1] * r[l, :, :, 2]
                for h in range(deg + 1)
                for i, j, l in heads(h, 3)
            ],
            axis=1,
        )
        if name == "triEdge":
            B *= np.sqrt((1 + t[:, :, 0]) * (0.5 - t[:, :, 0]))[:, None, :]
        yield Rank(("face3", name), B, g / (6 * np.max(abs(g))))


class Lift(Cone):
    def __init__(self, C, H):
        super().__init__(C.n, C.label, C.penalty)
        self.C = C
        self.H = H
        self.diag = H.T @ C.diag

    def forward(self, y):
        return self.C.forward(self.H @ y)

    def backward(self, T):
        return self.H.T @ self.C.backward(T)

    def schur(self, K, U):
        V = np.zeros((self.H.shape[0],) * 2)
        self.C.schur(V, U)
        Y = self.H.T @ V
        K += self.H.T @ Y.T


def faces(x, d, individual=True):
    V, H = marginal(x)
    for c in conditions(V, d, individual):
        yield Lift(c, H)


def check(p):
    data = np.load(p)
    x = data["t"]
    w = data["x"][:-1]
    d = int(data["d"])
    print(
        p.split("/")[-1],
        len(x),
        len(marginal(x)[0]),
        [round(float(np.linalg.eigvalsh(c.forward(w))[0]), 9) for c in faces(x, d)],
        flush=True,
    )


if __name__ == "__main__":
    for p in sys.argv[1:]:
        check(p)
