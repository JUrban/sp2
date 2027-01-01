"""Estimate the dimension needed with dimension-four comparison bounds."""

from ldeg import *
from turn import dim


def series(r, N, q):
    f = frames(r, N)
    p, t = r.marginal(q)
    i, j, col, W, X = f
    valid = col >= r.m + r.kt
    i, j, X = i[valid], j[valid], X[:, valid]
    v = np.r_[p, t, q][col[valid]] * W[valid] / np.sqrt(p[i] * p[j])
    s = (X**2).sum(axis=0)
    z = abs(X[0] * X[3] - X[1] * X[2])
    d = 1 - s + z**2
    g = s - 2 * z**2 + 2 * z * np.sqrt(d)
    m = r.m
    row = np.zeros((4, m, m))

    def add(k, u):
        np.add.at(row[k], (i, j), v * u)
        row[k] = (row[k] + row[k].T) * 0.5

    add(0, np.where(s == 0.0, 0.0, d**-3 / np.sqrt(np.maximum(g, 1e-10))))
    add(1, s == 0.0)
    add(2, d**-6)
    add(3, d**-3)
    print(
        "disjoint determinant",
        min(d),
        "eigenvalues",
        [round(np.linalg.eigvalsh(V)[-1], 4) for V in row],
        flush=True,
    )
    return row


def test(R, p, q, zero=0):
    d = p + q + 12
    S = (d + 1) * (d + 2) * (d + 3) // 6
    v = R[0] * np.sqrt((2 / np.pi) * (d + 3)) + R[1] * (d / 2 + 1)
    return np.sqrt(S / (91.0 * dim(p, q))) * np.linalg.eigvalsh(v)[-1]


def report_tail(path, tol):
    r, N, q = import_file(path)
    R = series(r, N, q)
    total = 0
    kin = {}
    for b in range(90):
        v = b
        while test(R, v, b) > tol:
            v += 1
        if b < 12 or b % 5 == 0:
            print(b, v - 1, end=" | ")
        for p in range(b, v):
            total += (p - b + 1) ** 2
            kin[b] = kin.get(b, 0) + (p - b + 1) ** 2
    print()
    print(
        "entries", total, "per pair, total", round(total * 3 * r.kq / 1e9, 3), "billion", flush=True
    )


if __name__ == "__main__":
    report_tail(sys.argv[1], float(sys.argv[2]))
