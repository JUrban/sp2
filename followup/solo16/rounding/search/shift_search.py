from even_probe import lag
from scipy.optimize import linprog
import numpy as np
from math import *
import os, time, sys


# Shift f and radial g. g(s)>=|f(s)-w(s)/2| for s>=4.
# max f(0)+g(0)-max_D 1/D hatg(0) s.t. hatf(x)<=0 on |x|²>=S etc.
def model(
    S=0.65,
    full=1.2,
    d=39,
    scale=4.0,
    steps=13,
    verbose=False,
    n=2100,
    D=15.95,
    D1=16.0,
    h=0.19,
    q=1,
    save=None,
    strat=0,
):
    a = scale
    b = 4 * pi**2 / a
    sig = (-1.0) ** np.arange(d + 1)
    limit = d * 4 + 115
    F = (2 * pi / a) ** 8 * sig

    def C(x):
        y = lag(16, d, x)
        v = abs(y).max(axis=1)
        return y / v[:, None], v

    def z(x):
        y, v = C(x)
        w = np.maximum(0.0, 1 - (x / (4 * a) - 1.0) / h) ** q
        if strat == 0:
            rhs = np.zeros(len(x))
            mask = w > 0
            rhs[mask] = w[mask] * np.exp(x[mask] * 0.5) * 0.5 / v[mask]
        else:
            rhs = w
        return y, rhs

    def grid(l):
        return np.r_[np.linspace((l) ** 0.5, limit**0.5, 6 * d) ** 2, np.geomspace(limit, 5000, 43)]

    X = [grid(S * b), grid(full * b), np.r_[grid(4 * a), np.linspace(4 * a, 4 * a * (1 + h), 88)]]
    obj = np.r_[-np.ones(2 * d + 2), 1.0]

    def mat(X):
        l = C(X[0])[0] * sig
        g = C(X[1])[0] * sig
        p, w = z(X[2])
        A = np.vstack([np.c_[l, l * 0], np.c_[g * 0, g], np.c_[p, -p], np.c_[-p, -p]])
        B = np.r_[np.zeros(len(l) + len(g)), w, -w]
        a1 = np.r_[sig * 0, F, -D]
        a2 = np.r_[sig * 0, F, -D1]
        return np.vstack([np.c_[A, np.zeros(len(A))], a1, a2]), np.r_[B, 0.0, 0.0]

    def refine(values, l):
        Y = np.linspace(l**0.5, limit**0.5, 80 * d)
        delta = Y[1] - Y[0]
        f = values(Y**2)
        U = Y[1:-1][(f[1:-1] >= f[:-2]) & (f[1:-1] >= f[2:])]
        for j in range(7):
            a, b, c = values(np.r_[U - delta, U, U + delta] ** 2).reshape(3, -1)
            U += delta * np.clip(0.5 * (a - c) / np.minimum(a + c - 2 * b, -1.0e-30), -1.0, 1.0)
            delta *= 0.24
        return U[values(U**2) > -5.0e-6] ** 2

    for it in range(steps):
        A, B = mat(X)
        res = linprog(
            obj,
            A_ub=A,
            b_ub=B - 2e-5,
            bounds=(None, None),
            method="highs-ipm",
            options={
                "primal_feasibility_tolerance": 1e-10,
                "dual_feasibility_tolerance": 1e-10,
                "ipm_optimality_tolerance": 1e-11,
            },
        )
        if not res.success:
            print("fail", it, res.message, flush=True)
            return
        f = res.x[: d + 1]
        g = res.x[d + 1 : -1]
        if verbose:
            print("it", it, n - res.fun)
        new = [
            refine(lambda y: C(y)[0] @ (f * sig), S * b),
            refine(lambda y: C(y)[0] @ (g * sig), full * b),
            np.r_[
                refine(lambda y: z(y)[0] @ (f - g) - z(y)[1], 4 * a),
                refine(lambda y: z(y)[0] @ (-f - g) + z(y)[1], 4 * a),
            ],
        ]
        if sum(map(len, new)) == 0:
            break
        X = [np.r_[x, a] for x, a in zip(X, new)]
    print(
        S,
        full,
        d,
        h,
        q,
        "E",
        round(n - res.fun, 4),
        it,
        "f0",
        round(f.sum(), 3),
        "g0",
        round(g.sum(), 3),
        "ghat/D",
        round(res.x[-1], 3),
        flush=True,
    )
    if save:
        np.savez(save, f=f, g=g, mu=res.x[-1], S=S, full=full, h=h, q=q, d=d, a=a)
    return f, g


if __name__ == "__main__":
    r = float(sys.argv[1])
    d = int(sys.argv[2])
    for s in [0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.9, 1.0, 1.1, 1.3]:
        model(s, r, d, save="sh%s_%d_%d.npz" % (r, d, round(100 * s)))
