"""Numerical variation of supports using derivatives of four-point tests."""

from blocks import Array, grids, reduce, off
from search import Test, unvec
from custom import Normal
from supports import g, dg
import os, json, sys
import numpy as np
from scipy.optimize import minimize


def derivatives(a, z):
    # Derivative of the fitted slack if the set of valid tetrahedra is fixed.
    r = a.r
    R = r.tri
    t = r.t
    N = a.N
    m = len(t)
    h = a.nvar + len(a.h)
    b = {}
    for key, n, M, f, s, c in a.blocks:
        y = z[h : h + len(f)] * c
        b[key] = unvec(y, n) if n else y
        h += len(f)
    P, T = a.x[:m], a.x[m : m + r.kt]
    d = b["pair",] @ dg(t, R.d) * P * (N - 1)
    dn = np.dot(b["pair",], R.Y @ P)
    grad = np.zeros(len(R.u))
    p = T[R.idx] / 3
    for v in range(R.e + 1):
        col = b["tri", v][R.j, R.k] * p
        dn += np.dot(col, R.H[v])
        if v:
            grad += col * dg(R.u, v, 15)[-1] * (N - 2)
    x = t[R.j]
    y = t[R.k]
    d += np.bincount(R.i, grad / R.r, minlength=m)
    d += np.bincount(R.j, grad * (x * R.u / (1 - x * x) - y / R.r), minlength=m)
    d += np.bincount(R.k, grad * (y * R.u / (1 - y * y) - x / R.r), minlength=m)
    bound = max([key[3] for key in b if key[0] == "anc"], default=-1)
    p = a.q[r.loc] * r.w
    u = r.up
    B = g(u, bound, 14)
    dB = dg(u, bound, 14) if bound > 0 else []
    grad = np.zeros(len(u))
    for k in range(m) if bound >= 0 else []:
        S = np.flatnonzero(r.v[:, 0] == k)
        i, j, l, o = r.v[S, 1:5].T
        for sign in [1, -1]:
            x, y = np.nonzero(np.triu(r.I[k] >= 0, k=int(sign < 0)))
            rows = np.full_like(r.I[k], -1)
            rows[x, y] = rows[y, x] = np.arange(len(x))
            c = rows[i, j]
            f = rows[l, o]
            jj = (c >= 0) & (f >= 0)
            q = p[S] * off(i, j) * off(l, o)
            if sign < 0:
                q *= np.where((i > j) ^ (l > o), -1, 1)
            J = S[jj]
            for v in range(bound + 1):
                y0 = b["anc", k, sign, v][c[jj], f[jj]] * q[jj]
                dn += np.dot(y0, B[v, J])
                if v:
                    grad[J] += (N - 3) * y0 * dB[v - 1, J]
    dot = t[r.v.T].astype(complex)
    for k in range(6):
        dot[k] += 1.0e-24j
        dv = np.imag(reduce(*dot)) / 1.0e-24
        dot[k] -= 1.0e-24j
        d += np.bincount(r.v[:, k], grad * dv, minlength=m)
    if ("global", 0, 0) in b:
        from slope import derivative

        da, dt = derivative(r, N, a.x, b)
        d += da
        dn += dt
    return d, dn


def fit(t, N, h):
    r = Array(t, cut=float(os.getenv("CUT", ".9999")))
    a = Test(r, N)
    if h >= 0:
        a.anchored(h)
    if os.getenv("EXTRA"):
        from extra import apply

        apply(a, os.environ["EXTRA"])
    u = Normal(a)
    u.solve()
    d, dn = derivatives(a, u.z)
    print(
        "value",
        u.x[-1],
        "d",
        d.round(8),
        "N slope",
        dn,
        "guess",
        N - u.x[-1] / dn,
        "products",
        t.round(9).tolist(),
        flush=True,
    )
    return u.x[-1], d, dn, u


def optimize(t, N, h, span=0.045):
    state = [0, -1.0e8, None]

    def f(x):
        v = np.r_[t[0], x]
        g, d, dn, u = fit(v, N, h)
        state[0] += 1
        if g > state[1]:
            state[1:] = g, v
            print("record", state[0], g, v.round(9).tolist(), flush=True)
            if name := os.getenv("SAVE"):
                r = u.test.r
                np.savez(name, t=v, q=u.test.q, N=N, rep=r.rep, x=u.x, z=u.z)
        return -100 * g, -100 * d[1:]

    bounds = [(max(-0.99, x - span), min(0.5, x + span)) for x in t[1:]]
    m = minimize(
        f,
        t[1:],
        jac=True,
        method="L-BFGS-B",
        bounds=bounds,
        options={"maxiter": int(os.getenv("IT", "40")), "ftol": 1.0e-9, "maxls": 9, "maxcor": 6},
    )
    print(m.message, "result", state[0], state[1], state[2].round(9).tolist(), flush=True)


if __name__ == "__main__":
    k, N, h = map(int, sys.argv[1:4])
    t = np.array(grids[k])
    if len(sys.argv) > 4:
        t = np.array(json.loads(sys.argv[4]))
    optimize(t, N, h, span=float(os.getenv("SPAN", ".045")))
