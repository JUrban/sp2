"""Rigorous angular lower bound. NumPy only proposes two real factors per degree."""

import os

for key in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[key] = "1"

from forms import *
from constants import K, inflation, epsilon
import numpy as np


def scale():
    # Search heuristic for a well-conditioned basis on the test data.
    sizes = np.array([0.17, 1.19, 416.18, 280.58, 2.84, 0.5])
    sizes = sizes * np.array(list(map(float, selector))) ** 2
    sizes /= sum(sizes)
    V = np.array(
        [
            [float(z) for z in at(s + delta, length)]
            for delta in [Q(".003"), Q("-.003")]
            for s in points
        ]
    )
    eig, U = np.linalg.eigh((V.T * np.tile(sizes / 2, 2)) @ V + 1.0e-9 * np.eye(length))
    return U * np.sqrt(eig), U / np.sqrt(eig)


def propose(A, X, Y):
    f = np.array([float(x) for x in A.entries()]).reshape(length, length)
    f = (f + f.T) / 2
    block = X.T @ f @ X
    v, M = np.linalg.eigh((block + block.T) / 2)
    B = (Y @ M) * np.sqrt(np.maximum(-v, 0))
    p, H = np.linalg.eigh(f + B @ B.T)
    C = H * np.sqrt(np.maximum(p, 0))
    assert np.isfinite(B).all() and np.isfinite(C).all()
    return Mat(B.tolist()), Mat(C.tolist())


def diagonal(D):
    # Chebyshev coefficients of z(x)^t D z(x).
    m = D.nrows()
    v = [R(0)] * (2 * m - 1)
    for i in range(m):
        for j in range(m):
            y = D[i, j] / 2
            v[i + j] += y
            v[abs(i - j)] += y
    return v


def lower(workers=1):
    g = forms(workers)
    T = next(g)
    X, Y = scale()
    budget = Mat(length, length)
    loss = ball(epsilon)
    for d, A in enumerate(g):
        B, C = propose(A, X, Y)
        add = B * B.transpose()
        pos = C * C.transpose()
        err = A + add - pos
        # The infinity norm bounds the spectral radius of a symmetric matrix.
        u = max(sum(abs(a) for a in row).upper() for row in err.tolist())
        loss += length * K[d] * u
        budget += K[d] * add
        if d == 0:
            gram = pos
    assert d == last
    assert loss < R(".25")
    print("error per input below 0.25", flush=True)
    h = Mat([angles.t]) * Mat([at(s, length) for s in points])
    cost = (h * gram * h.transpose())[0, 0] / ball(r)
    u = (h * gram * (2 / ball(r))).entries()
    v = diagonal(budget)
    for j, a in enumerate(diagonal(T)):
        v[j] += a * (1 + ball(inflation))
    v[0] += R(".25")
    assert cost < angles.charge
    return u, v


def rounded(workers):
    u, v = lower(workers)
    ans = []
    for h in (u, v):
        b = [int((t.mid() * 10**7).floor().unique_fmpz()) for t in h]
        assert sum(abs(R(x) / 10**7 - y) for x, y in zip(b, h, strict=True)) < R(".0001")
        ans.append(b)
    return ans


if __name__ == "__main__":
    assert __debug__
    u, v = rounded(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    print("Chebyshev degrees", len(u) - 1, len(v) - 1)
    print("PASS")
