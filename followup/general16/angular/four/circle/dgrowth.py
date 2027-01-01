"""Sizes of the disjoint term, in normalized coordinates."""

from ldeg import *


def high(r, N, u, D):
    f = frames(r, N)
    p, t = r.marginal(u)
    i, j, col, W, X = f
    v = np.r_[0 * p, 0 * t, u][col] * W / np.sqrt(p[i] * p[j])
    m = r.m
    T = {}
    for x, y, Y in run(X, D, m, (i * m + j).astype(int), v):
        if (x + y) % 2:
            continue
        L = Y.shape[1]
        A = Y.reshape(m, m, L, L).transpose(0, 2, 1, 3).reshape(m * L, m * L)
        if r.z:
            a = np.arange(L) % 2 != ((x - y) // 2) % 2
            A[-L:][a] = 0.0
            A[:, -L:][:, a] = 0.0
        V = (A + A.T) * 0.5
        T[x, y] = np.linalg.norm(V)
    for y in range(10):
        print(
            "q",
            y,
            [(x, round(a, 6)) for (x, b), a in T.items() if b == y and (x - y) % 10 == 0],
            flush=True,
        )


if __name__ == "__main__":
    high(*import_file(sys.argv[1]), int(sys.argv[2]))
