"""Explore the signed touching-degree comparison for unequal radii."""

from itertools import combinations_with_replacement
from math import comb
import sys, time
import numpy as np
import cvxpy as cp

import json
from pathlib import Path

m, D, k = 3, 4, 7
coef = np.array([232 / 891, 27 / 11, 1105 / 81, 119 / 3, 1139 / 13, 3230 / 33, 148580 / 3861])


def g(x):
    return (1 + x / 2) ** m


def qv(x):
    return 1 - x * (1.06 - x * (0.64 - x * 0.36))


def v(x):
    return np.stack([comb(D - 1, a) * x**a * (1 - x) ** (D - 1 - a) for a in range(D)], axis=-1)


def F(x, y, d, A=None):
    dot = 1 + (x + y) / 4 - d / 8
    B = (1 + x / 2) * (1 + y / 2)
    p = [0 * dot + 1, dot]
    for j in range(1, k):
        p.append(((2 * j + 14) * dot * p[-1] - j * B * p[-2]) / (14 + j))
    U = np.stack(p[1:], axis=-1) * coef
    V, W = v(x), v(y)
    if A is not None:
        return np.einsum("ni,nj,bij,nb->n", V, W, A, U)
    return (U[:, :, None, None] * V[:, None, :, None] * W[:, None, None, :]).reshape(len(x), -1)


def diag(x, A=None):
    c = F(x, x, 0, A)
    h = g(x) ** 2
    return (c / h if A is not None else c / h[:, None], 280, x)


def triple(t, s, u, A=None):
    x = 1 - t
    y = 1 - t * s
    z = 1 - t * s * u
    c = (
        g(x)
        * g(y)
        * t**2
        * u
        * (qv(y) * qv(z) + s**3 * qv(z) * qv(x) + s**3 * u**3 * qv(x) * qv(y))
    )
    r = s * s * u * u * g(x) / g(z)
    v = u * u * g(y) / g(z)
    f = lambda i, j, l: F(i, j, 4 + 2 * l, A)
    a = lambda b: b if A is not None else b[:, None]
    return (f(x, y, z) + a(r) * f(y, z, x) + a(v) * f(z, x, y), -c, x + y + z * (1 - z))


rp = 4


def price(d):
    t = 1 - d / 8
    return (2 / 27) * t * (1 + t) ** 2 * (16 * t * t - 1) * (2 * t + 1) * (46 * t - 25)


rn = 6


def long(x, y, u, l, A=None):
    if l < 3:
        d = 6 + 2 * l + 2 * u
    else:
        d = 12 + u * (4 + 4 * (x + y))
    w = (1 - x) * (1 - y)
    r = rp if l % 2 == 0 else rn
    cost = g(x) * g(y) * w ** (r - 2) * price(d)
    return (F(x, y, d, A), cost, x + y)


def sample(n):
    v = (1 - np.cos(np.linspace(0, np.pi, n + 1))) / 2
    t, s, u = np.meshgrid(v, v, v, indexing="ij")
    xyz = np.array([t.flatten(), s.flatten(), u.flatten()])
    return [v, xyz] + [xyz[:, xyz[0] <= xyz[1]]] * 4


def funcs():
    return [
        diag,
        triple,
        lambda x, y, u, A=None: long(x, y, u, 0, A),
        lambda x, y, u, A=None: long(x, y, u, 1, A),
        lambda x, y, u, A=None: long(x, y, u, 2, A),
        lambda x, y, u, A=None: long(x, y, u, 3, A),
    ]


def fit(N):
    G = [cp.Variable((D, D), symmetric=True) for j in range(k)]
    z = cp.Variable()
    c = [z <= 0.1, z >= -200]
    A = cp.hstack([cp.reshape(a, (D * D,), order="C") for a in G])
    for a in G:
        c.extend([a[0, 0] == 1, a >> 0.0001 * np.eye(D), cp.trace(a) <= 40])
    for i, (V, fn) in enumerate(zip(N, funcs())):
        f, d, e = fn(V) if i == 0 else fn(*V)
        mask = e > 1e-10
        c.append((f @ A - d)[mask] + z * e[mask] * (50 if i == 0 else 1) <= 0)
    prob = cp.Problem(cp.Maximize(z - 1.0e-7 * sum(cp.trace(a) for a in G)), c)
    start = time.monotonic()
    prob.solve(
        solver="CLARABEL", max_threads=1, max_iter=150, tol_gap_abs=1.0e-8, tol_gap_rel=1.0e-8
    )
    print("fit", D, m, prob.status, "margin", z.value, "time", time.monotonic() - start, flush=True)
    if z.value is None:
        return
    return np.array([a.value for a in G])


def local(A, i, r):
    fn = funcs()[i]

    def val(W):
        f, d, w = fn(W[0], A) if i == 0 else fn(*W, A=A)
        return np.where(
            w > 1.0e-10, (f - d) / (np.maximum(w, 1.0e-10) * (50 if i == 0 else 1)), -1.0e8
        )

    if i == 0:
        r = r[None, :]
    if r.size:
        h = 0.035
        for step in range(10):
            for j in range(len(r)):
                a = r.copy()
                c = r.copy()
                a[j] = np.maximum(r[j] - h, 0)
                c[j] = np.minimum(r[j] + h, 1)
                w = np.hstack([a, r, c])
                t, y, u = val(w).reshape(3, -1)
                q = r.copy()
                q[j] = np.clip(
                    r[j]
                    + h * np.clip(0.5 * (u - t) / np.maximum(1.0e-20, 2 * y - t - u), -1.0, 1.0),
                    0,
                    1,
                )
                w = np.hstack([w, q])
                v = val(q)
                r = w[:, np.argmax(np.stack((t, y, u, v)), axis=0) * len(y) + np.arange(len(y))]
            h *= 0.43
    y = val(r)
    if i >= 2:
        r[:2] = np.sort(r[:2], axis=0)
    return r, y


def test2(A, n=24):
    grid = sample(n)
    out = []
    for i, (V, fn) in enumerate(zip(grid, funcs())):
        r, d, w = fn(V, A) if i == 0 else fn(*V, A=A)
        s = (r - d) / np.maximum(1.0e-9, w) / (50 if i == 0 else 1)
        s[w < 1e-10] = -1e9
        best = []
        for j in np.argsort(-s)[:3500]:
            if len(best) > 110:
                break
            if (
                len(best) > 0
                and min(
                    np.sum((V[..., j, None] - V[..., best]) ** 2, axis=0)
                    if i
                    else (V[..., j, None] - V[..., best]) ** 2
                )
                < 0.09**2
            ):
                continue
            best.append(j)
        cut, y = local(A, i, V[..., best])
        ind = []
        for j in np.argsort(-y):
            if y[j] < -0.00005:
                break
            if ind and np.min(np.linalg.norm(cut[:, j, None] - cut[:, ind], axis=0)) < 0.0008:
                continue
            ind.append(j)
        print(i, round(s.max(), 7), round(y.max(), 7), np.round(cut[:, y.argmax()], 4), len(ind))
        out.append(cut[0, ind] if i == 0 else cut[:, ind])
    return out


def run(path):
    N = sample(7)
    for it in range(8):
        A = fit(N)
        if A is None:
            raise ArithmeticError("fit failed")
        extra = test2(A)
        if all(a.size == 0 for a in extra):
            break
        for i, E in enumerate(extra):
            N[i] = np.concatenate([N[i], E], axis=-1)
    scale = 10**11
    doc = dict(
        scale=scale,
        m=m,
        G=[
            [
                scale if i == j == 0 else round(float(a[i, j]) * scale)
                for i, j in combinations_with_replacement(range(4), 2)
            ]
            for a in A
        ],
    )
    Path(path).write_text(json.dumps(doc) + "\n")


if __name__ == "__main__":
    run(sys.argv[1])
