from opt import *
from pulses import load
from scipy.special import eval_gegenbauer as GP
from math import comb
from itertools import product


def matrix(p, k):
    t, u, v = p
    return np.stack([GP(j, 7, p) / GP(j, 7, 1) for j in range(k)])


def dim(j):
    return comb(j + 15, 15) - (comb(j + 13, 15) if j >= 2 else 0)


def cutoff(n, i, k=0):
    q = np.array([0, 347, 154, 73, 62, 120, 118, 118, 120])
    return n / dim(i) + q[i] * k


def target(B, i, j, n):
    t, u, v = B[i]
    r, s, w = B[j]
    return (n - 2) * (u * w + v * s) / 2 + t + r - (n / dim(i) * t if i == j else 0.0)


def frame(X, scale):
    n, p, w = load()
    H = matrix(p, 6)
    Hx = matrix(X.T, 6)
    Hx = np.stack([np.roll(Hx, h, axis=1) for h in range(3)], axis=2)
    cols = []
    names = []
    for r in [16, 64]:
        bins = np.arange(-r, r // 2 + 1)
        A = np.maximum(0, 1 - np.abs(r * p[0, None] - bins[:, None]))
        A = A * w
        W = A.sum(1)
        for i, j in product(range(5), range(1, 6)):
            if j < i:
                continue
            R = target(H, i, j, n)
            F = A @ R / (W + 1e-8)
            G = np.interp(r * Hx[1, 0], bins, F)
            L = cutoff(n, i, scale) * cutoff(n, j, scale)
            D = Hx[i, 0] * Hx[j, 0] + (1 - (n / dim(i) if i == j else 0)) / (n - 1)
            C = target(Hx, i, j, n)
            for ratio in [1.0, 0.2]:
                K = G * ratio
                diff = D + (K * K - 2 * K * C) / L
                cols.append(diff.mean(axis=0))
                names.append((i, j, r, ratio))
    return np.column_stack(cols), names


def plot(X, Y, n, rate):
    Hx = matrix(X.T, 7)
    cols = []
    names = []
    for i in range(1, 6):
        E = n / dim(i)
        L = cutoff(n, i, rate)
        p2 = (Hx[i] ** 2).mean(axis=0)
        p3 = np.prod(Hx[i], axis=0)
        u = 1 + (n - 1) * p2
        v = 1 + 3 * (n - 1) * p2 + (n - 1) * (n - 2) * p3
        cols.append(((2 * E + L) * (u - E) + E**2 - v) / ((n - 1) * E))
        names.append((i, i, "C"))
    return np.column_stack(cols), names


def detrow(x, n, a, r, b):
    p, c = (0.62, 59) if b == 0.295 else (0.6, 63)
    t = np.maximum(0, 1 - np.abs(r * x - r * a))
    penalty = 64 * np.minimum((0.5 - x) ** 2, (0.5 - b - x) ** 2)
    return (
        (np.roll(t, 1, 1) * np.roll(t, -1, 1) * penalty - p * t / (n - 2)).mean(1)
        + p * c / (n - 1) / (n - 2)
    ) / (8 * b) ** 2


def centroidrow(x, n, a, r):
    t = np.maximum(0, 1 - np.abs(r * x - r * a))
    return (
        t * (1 - x * x) / (n - 2)
        + np.roll(t, 1, 1) * np.roll(t, -1, 1) * (x - np.roll(x, 1, 1) * np.roll(x, -1, 1))
    ).mean(1)


def tests(file, kind, scale, step=0.22, cap=1.0):
    obj, x, d = read(file)
    x = np.vstack((x, d["z"]))
    x = x[np.sort(np.unique(x.round(6), axis=0, return_index=True)[1])]
    trans0 = trans(obj, 12)
    size = obj.size
    changes = [g * (step * (0.00012 * size) ** 0.5 / size) for g in trans0]
    bs, fr = rates(obj, step)
    raw, wt, pair, fees, gg = obj.linear(x, changes, True)
    rhs = raw * wt
    a = np.column_stack([pair * bs, fees * fr, *gg]) * wt[:, None]
    T = np.r_[obj.b, obj.fees]
    L = np.r_[bs, fr]
    l = 520
    p, t, y, m = select_cut(a, rhs, x, T, L, l, iterations=8)
    print("base", len(x), round(t, 5), round(m, 5), "norm %.5f" % (p @ p), flush=True)
    cats = []
    if "d" in kind:
        cc = [(50, 1, r, b) for r in [48, 64, 96, 128] for b in [0.2945, 0.295, 0.297, 0.3]]
        cats.append((np.column_stack([detrow(x, size, -0.625, r, b) for i, j, r, b in cc]), cc))
    if "z" in kind:
        cc = [
            (50, 2, r, b)
            for r in [16, 32, 48, 64, 96, 128]
            for b in [-0.625, -0.405, -0.21, -0.0625, 0.2, 0.5]
        ]
        cats.append((np.column_stack([centroidrow(x, size, b, r) for i, j, r, b in cc]), cc))
    if "a" in kind:
        v, nam = frame(x, scale)
        cats.append((v, nam))
    if "c" in kind:
        cats.append(plot(x, y, size, scale))
    M = np.column_stack([mm for mm, nn in cats])
    names = sum([nn for mm, nn in cats], [])
    h = M * wt[:, None]
    r = np.array([(bs[min(36, j + i) - 1] if i != 50 else 0.001) for i, j, *a in names]) * cap
    vals = y @ h * r
    print("deriv", [(names[j], round(vals[j], 3)) for j in vals.argsort()[:6]], flush=True)
    # prepend columns
    p1, t1, y1, m1 = select_cut(
        np.column_stack([h * r, a]),
        rhs,
        x,
        np.r_[np.zeros(len(r)), T],
        np.r_[r, L],
        l,
        iterations=10,
    )
    print(
        "test",
        len(x),
        round(t1, 5),
        round(m1, 5),
        "norm %.5f drop %.6f gain %.6f" % (p1 @ p1, t - t1, t - t1 + (p @ p - p1 @ p1) / 2),
        flush=True,
    )
    print(
        "prices",
        [
            (names[j], round(p1[j] * r[j] * 1e6, 3), round(p1[j], 6))
            for j in np.argsort(-p1[: len(r)])[:8]
        ],
        flush=True,
    )


if __name__ == "__main__":
    tests(sys.argv[1], sys.argv[2], *map(float, sys.argv[3:]))
