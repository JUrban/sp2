"""LP for the binary quadratic Gauss sum of an even lattice."""

import numpy as np
from even_probe import lag
from scipy.optimize import linprog
from partner_search import peaks
from math import *
import os, time, sys


def model(d, s, k, margin=2.0e-8, steps=15, root=0.0, zero=0.0):
    # z for G, w for F.
    sig = (-1.0) ** np.arange(d + 1)
    n = d + 1
    limit = 4 * d + 115

    def pos(t):
        # t=2m, in actual squared-length coordinates.
        m = np.rint(t / 2).astype(int)
        B = lag(16, d, s * t)
        u = 4 * t * s
        M = np.zeros_like(B)
        ok = u <= 3000
        M[ok] = lag(16, d, u[ok]) * np.exp(-0.375 * u[ok, None])
        return np.hstack((B, M - (-1.0) ** m[:, None] * B / k))

    def freq(x):
        return lag(16, d, x) * sig

    def rows(X):
        posx = np.arange(4, 3000 / s + 1, 2)
        B = pos(posx)
        A = freq(X)
        Z = np.zeros_like(A)
        # f must have nonpositive tail.
        r = lag(16, d, np.geomspace(2900, 4700, 15))
        return np.vstack(
            [B, np.hstack([-A, Z]), np.hstack([Z, -A]), np.hstack([np.zeros_like(r), r])]
        )

    def normalize(A):
        return A / np.max(abs(A), axis=1)[:, None]

    X = np.unique(np.r_[np.linspace(0, np.sqrt(limit), d * 6) ** 2, np.geomspace(limit, 5000, 68)])
    Y = np.linspace(0, np.sqrt(limit), d * 70) ** 2
    v = normalize(freq(Y))
    for j in range(steps):
        A = normalize(rows(X))
        c = (s / (2 * pi)) ** 8 * np.r_[np.ones(n), np.full(n, 1 - 1 / k)]
        if root:
            c += root * np.exp(-s) * (s / (2 * pi)) ** 8 * pos(np.array([2.0]))[0]
        e = np.r_[sig, sig * zero / 256]
        sol = linprog(
            c,
            A_ub=A,
            b_ub=np.full(len(A), -margin),
            A_eq=e[None, :],
            b_eq=[1.0],
            bounds=(None, None),
            method="highs-ipm",
            options=dict(
                primal_feasibility_tolerance=1.0e-10,
                dual_feasibility_tolerance=1.0e-10,
                ipm_optimality_tolerance=1.0e-11,
            ),
        )
        if not sol.success:
            print("error", sol.message)
            return
        z, w = sol.x.reshape((2, n))
        add = []
        errors = []
        for t in (z, w):

            def fn(x):
                a = freq(x)
                return -(a @ t) / np.max(abs(a), axis=1)

            pts, _ = peaks(Y, fn)
            err = fn(pts)
            add.extend(pts[err >= -margin * 0.5])
            errors.append(err.max())
        print(
            j,
            d,
            s,
            k,
            1 / sol.fun,
            np.max(abs(w)),
            sum(w),
            w @ sig,
            "err",
            max(errors),
            len(add),
            flush=True,
        )
        if not len(add):
            break
        X = np.unique(np.r_[X, add])
    return dict(
        z=z,
        w=w,
        d=d,
        s=s,
        k=k,
        ratio=1 / sol.fun,
        w0=sum(w),
        wn=w @ sig,
        errs=errors,
        roots=int(root),
        a=int(zero * 256),
    )


if __name__ == "__main__":
    d, s, k, name = sys.argv[1:5]
    r = model(
        int(d),
        float(s),
        float(k),
        float(os.getenv("MARG", "2e-8")),
        int(os.getenv("IT", "14")),
        root=float(os.getenv("ROOTS", "0")),
        zero=float(os.getenv("ZERO", "0")),
    )
    if r:
        np.savez(name, **r)
