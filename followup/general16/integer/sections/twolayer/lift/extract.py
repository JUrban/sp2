"""Recover exact probabilities from support and independent active constraints."""

from separate import tests, replay
from rational import inputs
import sys, numpy as np, sympy as sy
from scipy.linalg import qr
from math import lcm, gcd
from pathlib import Path


def exact(support, p, path):
    A = []
    for d, row in tests(support):
        if abs(np.dot(np.array(row, float), p)) < 1.0e-9:
            A.append(row)
    _, R, I = qr(np.array(A, float).T, pivoting=True)
    m = len(p)
    assert abs(R[m - 2, m - 2]) > 1.0e-9
    (ker,) = sy.Matrix([A[j] for j in I[: m - 1]]).nullspace()
    D = lcm(*(int(x.q) for x in ker))
    weights = [int(x * D) for x in ker]
    assert min(weights) > 0 and gcd(*weights) == 1
    Path(path).write_text("".join(f"{i}  {j}  {v}\n" for (i, j), v in zip(support, weights)))
    return replay(path)


def recover(k, filename, path):
    f = np.load(filename)
    X = inputs(k, k != 2)
    assert np.allclose(f["X"], np.array(X, float))
    I = list(range(len(X))) + [len(X) + i for i, x in enumerate(X) if -2 not in x]

    def label(j):
        i = I[j]
        x = X[i % len(X)]
        r = x.count(2)
        s = x.count(-2)
        return (
            ("+" if i < len(X) else "-")
            + str(r)
            + str(s)
            + " "
            + str((x[r] + 2) / 4 if r + s < 8 else 1)
        )

    support = [(label(a), label(b)) for a, b in f["pos"]]
    return exact(support, f["p"], path)


if __name__ == "__main__":
    recover(int(sys.argv[1]), *sys.argv[2:])
