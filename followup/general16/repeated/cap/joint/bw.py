import numpy as np
from itertools import product, combinations
from supports import g


def points():
    S = list(np.r_[2 * np.eye(16), -2 * np.eye(16)])
    for i, j, k, l in combinations(range(16), 4):
        if i ^ j ^ k ^ l:
            continue
        A = np.zeros((16, 16))
        A[:, [i, j, k, l]] = list(product([-1, 1], repeat=4))
        S.extend(A)
    B = np.array([np.ones(16)] + [(np.arange(16) >> i) & 1 for i in range(4)])
    B = np.concatenate((B, [a * b for a, b in combinations(B[1:], 2)]))
    S.extend(0.5 - np.array(list(product([0, 1], repeat=11))) @ B % 2)
    return np.array(S)


def table(X):
    Z = np.array([-4, -2, -1, 0, 1, 2])
    M = X[1:] @ X[0]
    B = np.searchsorted(Z, M)
    L = np.bincount(B)
    T = np.zeros((6, 6, 6))
    for t in range(6):
        P = X[1:][B == t]
        for u in range(6):
            Q = X[1:][B == u]
            v = P @ Q.T
            a = v[v < 4]
            T[t, u] = np.bincount(np.searchsorted(Z, a), minlength=6)
    assert np.all(T == T.transpose(0, 2, 1))
    return Z, L, T


def zero(Z, L, T, n=13):
    x = Z[1:] / 4
    h = np.sqrt(1 - x * x)
    y = (Z[None, None, :] / 4 - x[:, None, None] * x[None, :, None]) / (
        h[:, None, None] * h[None, :, None]
    )
    print("distribution", L, "contact link", T[-1, -1] / 280)
    for j, p in enumerate(g(y, n, 15)):
        H = np.diag(L[1:]) + (p * T[1:, 1:]).sum(-1)
        print(j, np.round(np.linalg.eigvalsh(H), 2))


if __name__ == "__main__":
    Z, L, T = table(points())
    zero(Z, L, T)
    np.savez("bw.npz", Z=Z, L=L, T=T)
