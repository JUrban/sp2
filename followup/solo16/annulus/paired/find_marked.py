import numpy as np
from itertools import product, combinations_with_replacement
from time import time
import cvxpy as cp
import json


def Y(C, n, j):
    k = n + 5
    M = np.zeros((len(C), k))
    # flagged values -1 through -5 correspond to regulars 0 through 4
    bad = C >= 0
    regular = np.rint(-C[~bad] - 1).astype(int)
    M[~bad, :5] = np.eye(5)[regular]
    z = C[bad]
    M[bad, 5:] = np.polynomial.chebyshev.chebvander(2 * z * z - 1, n - 1) * (
        z[:, None] if j % 2 else 1.0
    )
    return M[:, (j % 2) :]


def mat(g, n, d):
    a, b, u = np.array(g, float).T
    x = np.where(a < 0, -1 - a, a)
    y = np.where(b < 0, -1 - b, b)
    t = u / 4 - x * y / 32
    z = (1 - x**2 / 32) * (1 - y**2 / 32)
    P = [np.ones_like(t), t]
    for j in range(1, d):
        P.append(((2 * j + 13) * t * P[-1] - j * z * P[-2]) / (j + 13))
    M = []
    for j in range(d + 1):
        m = P[j][:, None, None] * Y(a, n, j)[:, :, None] * Y(b, n, j)[:, None, :]
        M.append(m.reshape(len(t), -1))
    return M, Y(a, n, 0)


def grid(step):
    pp = np.r_[-5, -4, -3, -2, -1, np.linspace(0, 1, step + 1)]
    pairs = []
    for a, b in combinations_with_replacement(pp, 2):
        x, y = np.where(np.array([a, b]) < 0, -1 - np.array([a, b]), [a, b])
        for z in range(-2, 3):
            if (8 * z - x * y) ** 2 > (32 - x * x) * (32 - y * y) + 1.0e-7:
                continue
            if a == -4 and b >= 0 and abs(z) == 2:
                continue
            if a == -5 and b >= 0 and z:
                continue
            pairs.append((a, b, z))
    single = [(u, u, 4) for u in pp]
    return np.array(pairs), np.array(single)


def search(n=3, d=6, step=12, price=0.01, target=2161.0, reg=1.0e-6, out=None):
    a0 = time()
    p, s = grid(step)
    A, v = mat(p, n, d)
    B, y = mat(s, n, d)
    W = []
    C = []

    Z = cp.Variable((n + 6, n + 6), symmetric=True)
    wt = 2160
    slack = 0.08
    C.append(Z >> reg * slack * np.eye(n + 6))
    W.append(Z[1:, 1:] / wt)
    c = Z[0, 1:]
    for j in range(1, d + 1):
        k = n + 5 - j % 2
        m = cp.Variable((k, k), symmetric=True)
        C.append(m >> reg * slack * np.eye(k))
        W.append(m)
    P = sum(a @ cp.vec(w, order="C") for a, w in zip(A, W))
    Q = sum(b @ cp.vec(w, order="C") for b, w in zip(B, W))
    C.append(P <= -1.0e-7 * slack)
    C.append(Q + 2 * y @ c <= -(1 + price * (s[:, 0] >= 0)) - 1.0e-4 * slack)

    pb = cp.Problem(cp.Minimize(Z[0, 0]), C)
    pb.solve(
        solver="SDPA",
        epsilonStar=1.0e-12,
        epsilonDash=1.0e-12,
        lambdaStar=8.0,
        numThreads=1,
        maxIteration=130,
        mpfPrecision=128,
    )
    if Z.value is None:
        print("fail", n, d, price, target, pb.status)
        return
    res = [v.value for v in W]
    print(
        n,
        d,
        step,
        price,
        target,
        Z.value[0, 0] * wt,
        pb.status,
        "nrm",
        max(abs(v).max() for v in res),
        "size",
        len(p),
        time() - a0,
        flush=True,
    )
    if out:
        assert Z.value[0, 0] * wt < target
        R = 10**14
        ans = {
            "d": d,
            "n": n,
            "price": round(10**5 * price),
            "target": round(10**5 * target),
            "denom": R,
            "V": np.rint(c.value * R).astype(int).tolist(),
            "M": [np.rint(z * R).astype(int).tolist() for z in res],
        }
        open(out + ".json", "w").write(json.dumps(ans) + "\n")
    p0, s0 = grid(110)
    for X, table in [("p", p0), ("s", s0)]:
        M, U = mat(table, n, d)
        arr = sum(m @ v.ravel() for m, v in zip(M, res))
        if X == "s":
            arr += 2 * U @ c.value + 1 + price * (table[:, 0] >= 0)
        i = arr.argmax()
        print(X, arr[i], table[i], flush=True)
    return Z.value[0, 0] * wt


if __name__ == "__main__":
    search(3, 6, 6, price=0.01, target=2161.24, out="marked")
