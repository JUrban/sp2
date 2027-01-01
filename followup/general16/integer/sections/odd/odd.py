from far import shells
import numpy as np


def roots():
    g, X = shells(1)
    V = X[1]
    V = V[(V[np.arange(len(V)), np.argmax(V != 0, axis=1)] > 0)]
    v = V % 2 @ (1 << np.arange(8))
    id = np.zeros(256, int) - 1
    id[v] = np.arange(len(v))
    B = id[v[:, None] ^ v]
    return g, V, v, B


def matrix(theta, V, B):
    w = 2 * np.cos(V @ theta * np.pi)
    return np.where(B < 0, 0, w[B])


if __name__ == "__main__":
    g, V, v, B = roots()
    rng = np.random.default_rng(16)
    for a in (
        list(np.eye(8) / 2) + [np.zeros(8)] + list(np.eye(8) / 3) + list(rng.uniform(size=(6, 8)))
    ):
        M = matrix(a, V, B)
        l = np.linalg.eigvalsh(M)
        u = np.round(l, 6)
        print(a.round(3), round(l[0], 5), sum(u == u[0]), round(l[-1], 5))
