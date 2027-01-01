"""Regression at an assumed tight collision bound. A negative entry cannot be a count."""

from parity import *


def detail(data):
    n, B, t, C = data
    d = {i: Counter() for i in t}
    q = {i: Counter() for i in t}

    def label(a, b, c):
        v, w = sorted([abs(b), abs(c)], reverse=True)
        return v, w if a * b * c >= 0 else -w

    for (a, b, c, x, y, z), w in C.items():
        i = abs(a)
        j = label(a, b, c)
        k = label(a, x, y)
        d[i][j] += w
        q[i][j, k] += w
    for i in (0, 2, 4):
        S = sum(d[i].values())
        L = sorted(d[i], key=lambda x: ((x[0] % 2 != x[1] % 2), x), reverse=True)
        h = sum(b % 2 != c % 2 for b, c in L)
        p = np.array([d[i][j] / S for j in L])
        M = np.array([[q[i][j, k] / S for k in L] for j in L])
        V = (M * (n - 3) + np.diag(p)) / (n - 2)
        u = np.linalg.solve(V[:h, :h], p[:h])
        a = 1 - u @ p[:h]
        e = (p - u @ V[:h]) / a
        print(i, "bound", round(a * (n - 1) * S / sum(C.values()), 6), "weights", u.round(3))
        print("posterior", [(j, round(float(z), 4)) for j, z in zip(L, e) if abs(z) > 1e-8])
        print("p1", sum(z for (j, k), z in zip(L, e) if j == 1))


if __name__ == "__main__":
    for p in sys.argv[1:]:
        detail(read(p))
