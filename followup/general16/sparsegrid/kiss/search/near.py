from base import *

U = np.r_[
    np.ones(8, dtype=np.int8), np.full(3, 2, np.int8), np.zeros(5, np.int8)
]  # parity! sum 14 even? G requires 0 mod4; swap one sign
U[0] *= -1
# all doubles
L = A
W = L[L @ U == 12]


def narrow():
    print(
        U, len(W), np.unique(W @ W.T, return_counts=True), np.unique(W @ W[0], return_counts=True)
    )
    d = P @ U
    m = (W @ P.T == -4) & (d <= -2)
    m = np.where(m)
    V = P[m[1]]
    X = W[m[0]] + V
    X, I, J, T = np.unique(X, axis=0, return_index=True, return_inverse=True, return_counts=True)
    t = X @ U
    print(len(X), np.unique(np.c_[t, T], axis=0, return_counts=True))
    for k in np.unique(t):
        R = X[t == k]
        print(k, len(R), np.unique(R @ W.T, return_counts=True))
    return X, W


if __name__ == "__main__":
    narrow()
