"""Spectral consistency of long chords on a contact sphere. Numerical tests."""

from itertools import combinations_with_replacement
from functools import lru_cache
import numpy as np
from scipy.special import eval_gegenbauer
from scipy.optimize import linprog
from scipy import sparse
import os, sys


def zonal(t, b=29):
    h = np.arange(b + 1)[:, None]
    return eval_gegenbauer(h, 7, t / 4.0) / eval_gegenbauer(h, 7, 1.0)


def states(full=0):
    return np.array([-3, -2] + ([-1.5] if full else []) + [-1, 0, 0.5, 1, 2, 4.0])


@lru_cache(None)
def profiles(full=0):
    T = states(full)
    pairs = []
    for i, t in enumerate(T):
        for ind in combinations_with_replacement(range(len(T)), 8):
            y = T[list(ind)]
            if y.sum() != -6 * t or np.dot(y, y) > 8 + 4 * t * t:
                continue
            if (t == 4) and not np.all(y == -3):
                continue
            if t == -3:
                if not (np.all(y[:7] == 2) and y[-1] == 4):
                    continue
            elif y[-1] == 4:
                continue
            if t == 2 and (y == -3).sum() > 2:
                continue
            pairs.append((i, np.bincount(ind, minlength=len(T))))
    return np.array([i for i, _ in pairs]), np.array([v for _, v in pairs], float)


def points(step, full=0):
    return np.linspace(-8, 8, 16 * step + 1)


def loops(z, N):
    x, y = np.ones(len(z)), z / 8.0
    yield x
    yield y
    for _ in range(2, N + 1):
        x, y = y, (z * y - x) / 7.0
        yield y


# Nonbacktracking walk probabilities through the indicated degree.
def test(step, N=10, full=0):
    T = states(full)
    m = len(T)
    z = points(step, full)
    Z = zonal(T)
    L = np.nonzero(z == -6.0)[0][0]
    eq = []
    rhs = []
    ine = []
    u = []
    nv = m * len(z)

    def row(w, v):
        return (w[:, None] * v[None, :]).ravel()

    def exact(a, b=0.0):
        eq.append(a)
        rhs.append(b)

    def low(a, b=0.0):
        ine.append(-a)
        u.append(-b)

    eye = np.eye(m)
    P = sparse.kron(sparse.eye(len(z), format="csc"), np.vstack((Z[2:], eye[-1])))
    I = sparse.eye(len(z), format="csc")
    D = sparse.kron(sparse.diags(z), eye[-1]) - sparse.kron(I, eye[0])
    E = sparse.kron(I, Z[:2])
    f = np.zeros(2 * len(z))
    f[-2] = 1.0
    f[2 * L + 1] = 1.0
    first = list(loops(z, N))
    for k, W in enumerate(first):
        for i, t in enumerate(T):
            V = row(W, eye[i])
            if k <= 2:
                exact(V, float(t == [4, -3, 2][k]))
            elif k == 3 and t not in (-3, -2, -1.5, -1, 0):
                exact(V)
            else:
                low(V)
    # top eigenspace measures must be nonnegative
    e8 = np.eye(len(z))[-1]
    J = row(e8, eye[-1])
    for h in eye:
        low(row(e8, h))
    exact(row(e8, eye[0]) - 8 * J)
    low(5600 * J - row(e8, Z[0]))
    low(row(e8, Z[0]) - 100 * J)

    def run(sign):
        R = linprog(
            1000 * J * sign,
            sparse.vstack([-P, sparse.csc_matrix(ine)]),
            np.r_[np.zeros(P.shape[0]), u],
            sparse.vstack([D, E, sparse.csc_matrix(eq)]),
            np.r_[np.zeros(D.shape[0]), f, rhs],
            bounds=(None, None),
            options={"threads": 1},
        )
        print(R.message)
        if R.x is None:
            return
        a = R.x.reshape(-1, m)
        print(
            "n",
            1.0 / a[-1, -1],
            "counts",
            (a[-1] / a[-1, -1]).round(4),
            "rank(-6)",
            a[L, -1] / a[-1, -1],
        )
        for k, W in enumerate(first[:8]):
            print(k, (W @ a).round(5))

    run(-1)
    run(1)


if __name__ == "__main__":
    test(*map(int, sys.argv[1:]))
