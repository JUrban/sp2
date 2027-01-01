"""Restore the trace shift, evaluate residuals, and check positivity after correction."""

import sys
import forced as f
import numpy as np
from scipy import linalg


def shift(A, p, X):
    s = np.sqrt((A.T @ A).diagonal())
    s[s < 1.0e-12] = 1.0
    B = A[:, :p].toarray() / s[:p]
    q = np.zeros(p)
    q[0] = 1 / s[0]
    z = B.T @ X - q
    print("before", np.max(abs(z)), (A[:, p:].T @ X / s[p:]).max())
    C = B.T @ B
    y = linalg.lstsq(C, z, cond=1.0e-12)[0]
    W = X - B @ y
    print("after", np.max(abs(B.T @ W - q)), (A[:, p:].T @ W / s[p:]).max(), np.linalg.norm(W - X))
    return W


def blocks(K, X):
    pos = 0
    for ab, Q, s in K:
        n = Q.shape[1]
        i, j, w = f.tri(n)
        V = np.zeros((n, n))
        V[i, j] = V[j, i] = X[pos : pos + len(i)] / w
        pos += len(i)
        yield V
    assert pos == len(X)


def recover(k, path):
    A, p, K, D = f.make(k)
    t = np.load(path)
    X = t["X"].copy()
    if t["t"] < 0:
        X -= 2 * float(t["t"]) * A[:, 0].toarray().ravel()
    W = shift(A, p, X)
    print(
        "eigenvalues",
        np.quantile(
            np.hstack([np.linalg.eigvalsh(V) for V in blocks(K, W)]), [0, 0.01, 0.1, 0.5, 0.9, 1]
        ),
    )
    return W, A, p, K, D


if __name__ == "__main__":
    recover(int(sys.argv[1]), sys.argv[2])
