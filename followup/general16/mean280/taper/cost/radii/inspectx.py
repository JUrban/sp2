from model import *


def check(f):
    m = np.load(f)
    n = len(m["H"])
    h, p, s, t, i, j = [m[k] for k in ["H", "p", "s", "t", "i", "j"]]
    v = s[:n]
    y = s[n : n + len(i)] * C
    M = np.zeros((n, n))
    np.add.at(M, (i, j), y)
    M = M + np.triu(M, 1).T + np.diag(p * v)
    scale = M.sum()
    print(
        f, "score", round(scale, 3), "counts", np.round(v * scale / p, 2), "min", round(y.min(), 6)
    )
    print(
        "M",
        M.round(2),
        "row deviation",
        np.max(abs(M.sum(axis=1) - scale * v)),
        "rank mismatch",
        np.linalg.norm(M - np.outer(v, v) * scale),
    )
    for a in range(n):
        for b in range(a + 1):
            w = (i == b) & (j == a)
            if min(v[a], v[b]) < 1.0e-4:
                continue
            u = y[w] / (v[a] * p[b])
            x = t[w]
            z = g(x, 18).T @ u + (a == b)
            print(
                a,
                b,
                "total",
                round(u.sum(), 4),
                "cap",
                round(u[x >= 0.499999].sum(), 3),
                "mom",
                np.round(z[:12], 3),
            )
            if n < 6:
                print(np.c_[x[u > 0.10], u[u > 0.10]].round(3).T)


for f in sys.argv[1:]:
    check(f)
