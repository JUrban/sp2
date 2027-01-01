"""Fit link moments simultaneously for both diagonals in the packing."""

from collections import Counter
import os, sys
from itertools import combinations_with_replacement, product
import numpy as np
from scipy.special import eval_gegenbauer
import cvxpy as cp
from linecheck import read


def z(n, h, x):
    return float(eval_gegenbauer(h, (n - 2) / 2, x) / eval_gegenbauer(h, (n - 2) / 2, 1.0))


def givens(data, n):
    N, B, t, Q = data
    p = Counter()
    u = Counter()
    v = Counter()
    for (a, b, c, d, e, f), w in Q.items():
        p[a] += w
        if b == c == 4:
            u[a] += w
            if d == e == 4:
                v[a, f] += w
    H = {t: 2 * (n - 2) * u[t] / p[t] for t in p}
    W = {(t, f): 4 * (n - 2) * (n - 3) * v[t, f] / p[t] for t in p for f in p}
    return p, H, W


def build(data, n, D=14):
    p, H, W = givens(data, n)
    vals = [4, 2, 1, 0, -1, -2, -4]
    eq = []
    cone = []
    diag = {}
    triple = {}

    def new(pos):
        x = cp.Variable()
        if pos:
            eq.append(x >= 0)
        return x

    # a diagonal in the packing through two contacts occurs with weight p[t].
    for t in vals[1:]:
        al = [i for i in vals if i + t >= 0]
        u = {i: (2 * i + t - 8) / (8 + t) for i in al}
        for i in al:
            if i == 4:
                diag[t, i] = H[t]
            elif (i, t) in diag:
                diag[t, i] = p[i] / p[t] * diag[i, t]
            else:
                diag[t, i] = new(True)
        eq.append(diag[t, -t] <= 1)
        if t == 0 and os.getenv("RIGHT"):
            from right import allrows

            X = allrows()
            vx = cp.Variable(len(X), nonneg=True)
            mat = X / X[:, 0, None]
            eq.append(vx @ mat == np.array([1.0, H[t], sum(W[t, k] for k in al), W[t, 1], W[t, 2]]))
        for i, j, k in combinations_with_replacement(al, 3):
            a, b, c = u[i], u[j], u[k]
            d = 1 + 2 * a * b * c - a * a - b * b - c * c
            key = t, tuple(sorted([i, j, k]))
            if d < -1e-8:
                triple[key] = 0.0
                if i == j == 4:
                    assert W[t, k] == 0.0
            elif i == j == 4:
                triple[key] = W[t, k]
            else:
                triple[key] = new(True)

        def tri(i, j, k):
            return triple[t, tuple(sorted([i, j, k]))]

        # Each anchor has a link in dimension 14.
        V = al[:-1]
        A = cp.bmat(
            [[1.0] + [diag[t, i] for i in al]]
            + [
                [diag[t, i]]
                + [sum(tri(i, j, k) for k in al) + (diag[t, i] if i == j else 0) for j in al]
                for i in al
            ]
        )
        cone.append((t, "var", A))
        for h in range(1, D + 1):
            eq.append(1 + sum(diag[t, i] * z(15, h, u[i]) for i in al) >= 0)
            if not V:
                continue
            R = []
            for i in V:
                L = []
                for j in V:
                    a, b = u[i], u[j]
                    M = diag[t, i] if i == j else 0
                    for k in al:
                        c = u[k]
                        if abs(c - a * b) ** 2 > (1 - a * a) * (1 - b * b) + 1.0e-9:
                            continue
                        M = M + tri(i, j, k) * z(
                            14, h, (c - a * b) / np.sqrt((1 - a * a) * (1 - b * b))
                        )
                    L.append(M)
                R.append(L)
            cone.append((t, h, cp.bmat(R)))
    return eq, cone, diag, triple


def solve(data, n):
    eq, cone, diag, triple = build(data, n)
    eta = cp.Variable()
    c = [e for e in eq if not isinstance(e, bool)]
    assert all(e for e in eq if isinstance(e, bool))
    c.extend([x - eta * np.eye(x.shape[0]) >> 0 for t, h, x in cone])
    prob = cp.Problem(cp.Maximize(eta), c)
    print("solving", len(prob.variables()), len(c), flush=True)
    opt = prob.solve(solver="CLARABEL", max_threads=1)
    print(n, prob.status, opt, flush=True)
    if eta.value is None:
        return
    for t in [2, 1, 0, -1, -2, -4]:
        print(
            t,
            "mean",
            [
                (k, round(float(x if isinstance(x, float) else x.value), 4))
                for (u, k), x in diag.items()
                if u == t
            ],
        )
    for (t, h, x), cc in zip(cone, c[-len(cone) :]):
        if np.linalg.norm(cc.dual_value) > 1.0e-4:
            print(t, h, "dual", np.linalg.norm(cc.dual_value))


if __name__ == "__main__":
    data = read(sys.argv[1])
    for n in map(int, sys.argv[2:]):
        solve(data, n)
