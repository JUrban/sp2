"""Directional derivative of the continuous weight at lattice equality."""

import numpy as np
from bwstretch import bwblocks
from itertools import product, combinations
from scipy.optimize import linprog
import sys
import warnings

warnings.filterwarnings("ignore", message="Unrecognized options")


def shells():
    x, y = [], []
    for i, j in combinations(range(16), 2):
        for t in (2, -2):
            z = np.zeros(16, int)
            z[i] = 2
            z[j] = t
            x.append(z)
    for c in bwblocks():
        if c.sum() != 8:
            continue
        for sign in product([-1, 1], repeat=7):
            z = np.zeros(16, int)
            z[c != 0] = [1, *sign]
            if np.prod(sign) == 1:
                x.append(z)
            else:
                for i in np.flatnonzero(c == 0):
                    for t in (2, -2):
                        v = z.copy()
                        v[i] = t
                        y.append(v)
    return np.array(x), np.array(y)


def design(x):
    return (
        np.c_[x * x, np.array([(2 * x[:, i] * x[:, j]) for i, j in combinations(range(16), 2)]).T]
        * 0.5
    )


def expand(h):
    A = np.diag(h[:16])
    A[np.triu_indices(16, 1)] = h[16:]
    A = A + np.triu(A, 1).T
    return A


def solve(X, Y, tr, rnd, rounds, out):
    best = 0
    table = {}
    for i in range(rounds):
        v = rnd.normal(size=X.shape[1])
        if i % 6 == 0:
            s = rnd.choice(Y.shape[0], size=rnd.integers(1, 9), replace=False)
            v = Y[s].mean(axis=0) + 0.001 * v
        if i % 6 == 1:
            s = rnd.choice(Y.shape[0], size=rnd.integers(1, 9), replace=False)
            v = (rnd.choice([1, -1], size=len(s))[:, None] * Y[s]).mean(axis=0) + 0.001 * v
        if i % 6 == 2:
            v = X[rnd.integers(X.shape[0])] + 0.001 * v
        prev = -1
        data = []
        for j in range(13):
            z = linprog(
                v,
                -X,
                np.zeros(X.shape[0]),
                tr[None, :],
                [1],
                bounds=(None, None),
                options=dict(threads=1),
            )
            assert z.success
            a = Y @ z.x
            val = -a[a < 0].sum() * 2
            data.append(float(round(val, 3)))
            if val > best + 1e-5:
                print(
                    i,
                    j,
                    "best",
                    round(val, 8),
                    "negative",
                    sum(a < -1e-6),
                    "pos",
                    sum(X @ z.x > 1e-6),
                    "min",
                    a.min(),
                    "eigs",
                    np.round(np.linalg.eigvalsh(expand(z.x)), 5),
                    flush=True,
                )
                best = val
                np.savez(out, h=z.x, T=expand(z.x))
            if val <= prev + 1e-5:
                break
            prev = val
            v = Y[a < -1e-7].sum(axis=0) + 0.0001 * rnd.normal(size=X.shape[1])
        k = float(round(val, 3))
        table[k] = table.get(k, 0) + 1
        if i % 5 == 4:
            print("round", i, data, "best", best, flush=True)
    print(sorted(table.items())[-12:])


if __name__ == "__main__":
    x, y = shells()
    X, Y = map(design, (x, y))
    tr = np.r_[np.ones(16), np.zeros(120)]
    assert np.all(X.sum(axis=0) == 540 * tr) and np.all(Y.sum(axis=0) == 11520 * tr)
    seed = int(sys.argv[1])
    solve(X, Y, tr, np.random.default_rng(seed), int(sys.argv[2]), "hbest" + str(seed))
