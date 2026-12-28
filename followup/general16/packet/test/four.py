from theta import *
from scipy.optimize import linprog
from scipy import sparse
from itertools import combinations_with_replacement


def data(d=103, raw=0, lim=100, merge=0.04):
    z = np.load(f"s{d}-{raw}.npz")
    r, w = z["r"], z["w"]
    cut = r < lim
    rad = [0]
    mass = [1.0]
    for x, y in zip(r[cut], np.exp(w[cut])):
        if x - rad[-1] < merge:
            rad[-1] = (x * y + rad[-1] * mass[-1]) / (y + mass[-1])
            mass[-1] += y
        else:
            rad.append(x)
            mass.append(y)
    return np.array(rad), np.array(mass)


def quartets(r):
    # diagonally opposite pairs 0,1 and 2,3
    x, y = np.triu_indices(len(r))
    s = r[x] + r[y]
    a, b = np.triu_indices(len(s))
    ok = np.abs(s[a] - s[b]) <= 8.00000001
    a, b = a[ok], b[ok]
    q = np.stack((x[a], y[a], x[b], y[b]), axis=1)
    # given m=(x+x')/2-(y+y')/2,
    # r00=|m-u/2+v/2|^2, r11=|m+u/2-v/2|^2
    # r01=|m-u/2-v/2|^2,r10=|m+u/2+v/2|^2
    a, b, c, d = r[q].T
    t = (c + d - a - b) / 8
    m = (a + b + c + d) / 4 - 2
    u = (b - a) / 2
    v = (d - c) / 2
    ok = (
        (m >= -1e-8)
        & (m * (1 - t) * 8 >= u * u - 1e-7)
        & (m * (1 + t) * 8 >= v * v - 1e-7)
        & (8 * m * (1 - t * t) >= (1 + t) * u * u + (1 - t) * v * v - 1e-7)
    )
    return q[ok], t[ok]


def mat(r, m, q):
    # B rows normalize by the minimum mass
    a = m[q].min(1)
    wt = a[:, None] / m[q]
    B = sparse.csr_matrix((wt.ravel(), (np.arange(q.size) // 4, q.ravel())), shape=(len(q), len(r)))
    return a, B


def phase(r, m, q, t, b=0.742, a=0.105, pr=True):
    # maximize mean loss given marginals proportional to m
    scale, B = mat(r, m, q)
    g = np.exp(-np.pi * a * r)
    ratio = 1 - np.cos(8 * np.pi * b * t)
    N = m @ g
    C = (B @ (g * m / N)) * ratio
    res = linprog(np.ones(len(r)), A_ub=-B, b_ub=-C, bounds=(None, None))
    print("q", len(q), "n", len(r), "b", b, "a", a, "loss", round(res.fun, 7), flush=True)
    if pr:
        print("cost/mu", np.round(res.x / (m * g / N), 3))
        print("fraction", np.round(res.x, 4))
    return res


if __name__ == "__main__":
    for raw in [0, 1]:
        r, m = data(raw=raw, lim=88, merge=0.22)
        q, t = quartets(r)
        print(r.round(3))
        for a, b in [(0.10, 0.742), (0.105, 0.742), (0.11, 0.742), (0.15, 0.756), (0.2, 0.756)]:
            phase(r, m, q, t, b, a, pr=a == 0.105)
