"""Numerical search for the response tables. See README for the argument order."""

from math import comb, pi
from itertools import combinations_with_replacement
import numpy as np
from scipy.special import comb as binom
import cvxpy as cp, sys, time

name = sys.argv[1]
mode = sys.argv[7] if len(sys.argv) > 7 else "density"
direction = {"density": 0, "upper": 1, "lower": -1, "triangles": 0, "pairs": -1}[mode]
bound = float(sys.argv[2])
n, m, d, k = map(int, sys.argv[3:7])
sig = (-1.0) ** np.arange(n + 1)
alpha = 4
scale = 5000.0
unit = 0.005
margin = 2.0e-8


def lag(t):
    a = np.ones(len(t))
    b = 1 - t / 8
    L = [a, b]
    for j in range(1, n):
        L.append(((2 * j + 8 - t) * L[-1] - j * L[-2]) / (j + 8))
    return np.stack(L, axis=1)


def rays(t):
    R = lag(abs(t))
    R[t < 0] *= -sig
    return R / np.maximum(np.max(abs(R), axis=1, keepdims=True), 1)


def D0(x):
    return lag(alpha * (4 + 2 * x)) * (scale * np.exp(-alpha * (4 + 2 * x) / 2))[:, None]


def v(x):
    j = np.arange(d)
    return binom(d - 1, j) * x[:, None] ** j * (1 - x[:, None]) ** (d - 1 - j)


def g(x):
    return (1 + x / 2) ** k


def w(x):
    return (1 - x) / g(x)


def q(x):
    return (1 - x) * (1 - 1.06 * x + 0.64 * x**2 - 0.36 * x**3)


def F(x, y, z, A=None):
    t = 1 + (x + y) / 4 - z / 8
    R = (1 + x / 2) * (1 + y / 2)
    P = [np.ones_like(t), t]
    for i in range(1, m):
        P.append(((14 + 2 * i) * t * P[-1] - i * R * P[-2]) / (14 + i))
    U = np.stack(P, axis=1)
    V = v(x)
    W = v(y)
    if A is not None:
        return (U * np.einsum("ni,kij,nj->nk", V, A, W)).sum(1)
    B = U[:, :, None, None] * V[:, None, :, None] * W[:, None, None, :]
    return B.reshape(len(x), -1)


def cyclic(x, y, z, A=None):
    # sorted x<=y<=z, cancel w(x)w(y)
    a = (1 - z) / (1 - x) * g(x) / g(z)
    b = (1 - z) / (1 - y) * g(y) / g(z)
    u = (q(x) * q(y) * (1 - z) ** 4 + q(y) * q(z) * (1 - x) ** 4 + q(z) * q(x) * (1 - y) ** 4) / (
        w(x) * w(y)
    )
    if A is None:
        a = a[:, None]
        b = b[:, None]
    return F(x, y, 4 + 2 * z, A) + a * F(y, z, 4 + 2 * x, A) + b * F(z, x, 4 + 2 * y, A), u


def rows(s, h, r):
    x = (1 - np.cos(np.pi * np.arange(s + 1) / s)) / 2
    a, b = np.array(list(combinations_with_replacement(x, 2))).T
    G = np.vstack((a.repeat(h + 1), b.repeat(h + 1), np.tile(np.arange(h + 1) / h, len(a))))
    a, b, c = np.array(list(combinations_with_replacement(x, 3))).T
    S = np.stack((a, b, c))[:, b < 1]
    u = 4 * n + 100
    tr = np.r_[
        -1.0e-9 - u * np.linspace(0, 1, r) ** 2,
        24 + (u - 24) * np.linspace(0, 1, r),
        np.geomspace(u, 5000, 41),
        -np.geomspace(u, 5000, 41),
    ]
    return [tr, np.linspace(0, 1, s * 8 + 1), S, G]


def far(x, y, t, A=None):
    return F(x, y, 6 + t * (10 + 4 * (x + y)), A)


def solve(N):
    X = cp.Variable(n + 1)
    if mode == "pairs":
        t, x, _, _ = N
        c = [rays(t) @ X <= -margin, D0(x) @ X <= (1 - x) ** 4 - 2e-6]
        prob = cp.Problem(cp.Maximize((pi / 2) ** 8 / 16 * sig @ X - cp.sum(X)), c)
        prob.solve(
            solver="CLARABEL", max_threads=1, max_iter=150, tol_gap_abs=1.0e-9, tol_gap_rel=1.0e-9
        )
        if X.value is None:
            raise ValueError(prob.status)
        print(name, prob.status, "pmin", prob.value * scale, "J", sig @ X.value, flush=True)
        return X.value, None, None, None, None
    A = [cp.Variable((d, d), symmetric=True) for i in range(m + 1)]
    top = cp.Variable()
    B = cp.Variable(d)
    T = cp.Variable(nonneg=True)
    E = cp.bmat(
        [
            [cp.reshape(top, (1, 1), order="C"), cp.reshape(B, (1, d), order="C")],
            [cp.reshape(B, (d, 1), order="C"), A[0]],
        ]
    )
    c = [E >> np.eye(d + 1) * 1.0e-7] + [a >> np.eye(d) * 1e-7 for a in A[1:]]
    matrices = cp.hstack([cp.reshape(a, (d * d,), order="C") for a in A])
    t, x, S, G = N
    if mode == "density":
        c.insert(0, sig @ X == 1)
    if mode == "triangles":
        c.insert(0, T == 1)
    if mode == "upper":
        c.insert(0, X == 0)
    else:
        c.append(rays(t) @ X <= -margin)
    W = w(x)
    c.append(
        D0(x) @ X
        + (W**2)[:, None].ravel() * 0
        + cp.multiply(W**2, F(x, x, 0) @ matrices) * unit
        - 2 * ((W[:, None] * v(x)) @ B) * np.sqrt(unit * scale)
        + T * (unit * bound * (1 - x) ** 4)
        + direction * (1 - x) ** 4
        <= -2.0e-5 * ((1 - x) if mode == "upper" else 1)
    )
    f, y = cyclic(*S)
    c.append(f @ matrices <= T * y - 0.00002)
    c.append(far(*G) @ matrices <= -0.00002)
    prob = cp.Problem(
        cp.Minimize(cp.sum(X) + top - (0 if mode == "density" else (pi / 2) ** 8 / 16 * sig @ X)), c
    )
    t0 = time.time()
    prob.solve(
        solver="CLARABEL", max_threads=1, max_iter=150, tol_gap_abs=1.0e-8, tol_gap_rel=1.0e-8
    )
    if X.value is None:
        raise ValueError(prob.status)
    R = [
        X.value,
        np.array([a.value for a in A]) * unit,
        B.value * np.sqrt(unit * scale),
        T.value * unit,
        top.value * scale,
    ]
    print(
        name,
        prob.status,
        "objective",
        prob.value * (16 * (2 / pi) ** 8 if mode == "density" else 5000),
        "eta %.7f head %.5f" % (R[3], R[4]),
        "time",
        round(time.time() - t0, 3),
        flush=True,
    )
    return R


def add(N, R):
    X, A, B, T, t = R
    M = rows(8, 5, n * 65) if mode == "pairs" else rows(32, 155, n * 65)
    M[1] = np.linspace(0, 0.999999 if mode == "upper" else 1, 1001)
    x = M[1]
    if mode == "pairs":
        V = [rays(M[0]) @ X, D0(x) @ X - (1 - x) ** 4]
    else:
        f, y = cyclic(*M[2], A)
        y1 = (
            D0(x) @ X
            + F(x, x, 0, A) * w(x) ** 2
            - 2 * w(x) * (v(x) @ B)
            + (direction + T * bound) * (1 - x) ** 4
        )
        V = [rays(M[0]) @ X, y1, (f - y * T) / unit, far(*M[3], A) / unit]
        if mode == "upper":
            V[1] /= 1 - x

    def ev(i, r):
        if i == 0:
            return rays(r) @ X
        if i == 1 and mode == "pairs":
            return D0(r) @ X - (1 - r) ** 4
        if i == 1 and mode == "upper":
            return (
                F(r, r, 0, A) * w(r) / g(r)
                - 2 * (v(r) @ B) / g(r)
                + (direction + T * bound) * (1 - r) ** 3
            )
        if i == 1:
            return (
                D0(r) @ X
                + F(r, r, 0, A) * w(r) ** 2
                - 2 * w(r) * (v(r) @ B)
                + (direction + T * bound) * (1 - r) ** 4
            )
        if i == 2:
            r = np.sort(r, axis=0)
            r[0:2] = np.minimum(r[0:2], 1.0 - 1.0e-7)
            f, y = cyclic(*r, A)
            return (f - y * T) / unit
        return far(*r, A) / unit

    info = []
    for i, (l, vv) in enumerate(zip([5.0e-9, 1.0e-5, 1.35e-5, 1.35e-5], V)):
        if mode == "upper" and i == 0:
            continue
        if mode == "pairs" and i == 1:
            l = 1.0e-6
        cuts = []
        if i == 0:
            ids = (
                np.flatnonzero((vv[1:-1] >= vv[:-2]) & (vv[1:-1] >= vv[2:]) & (vv[1:-1] > -0.005))
                + 1
            )
            r = M[i][ids]
            h = (
                np.minimum(abs(r) * 0.2, np.maximum(abs(r - M[i][ids - 1]), abs(M[i][ids + 1] - r)))
                * 1.01
            )
            for step in range(10):
                z = np.r_[r - h, r, r + h]
                z = np.where((z > 0) & (z < 24), 24, z)
                t, y, u = (rays(z) @ X).reshape(3, -1)
                r = r + h * np.clip(0.5 * (u - t) / np.maximum(1.0e-20, 2 * y - (t + u)), -1.0, 1.0)
                r = np.where((r > 0) & (r < 24), 24, r)
                h *= 0.28
            y = ev(i, r)
            cut = r[y > -l]
            high = max(vv.max(), max(y, default=-1))
        else:
            for j in np.argsort(-vv):
                if vv[j] < -l * 30 and len(cuts) > 12:
                    break
                val = M[i][..., j]
                if (
                    not cuts
                    or min(np.linalg.norm(val - u) for u in cuts) > [0.12, 0.025, 0.085, 0.09][i]
                ):
                    cuts.append(val)
                if len(cuts) >= [70, 8, 35, 46][i]:
                    break
            r = np.array(cuts).T
            if i == 1:
                r = r[None, :]

            def val(r):
                return ev(i, r[0] if i == 1 else r)

            h = 0.035 if i != 3 else 0.018
            for step in range(11):
                for j in range(len(r)):
                    a = r.copy()
                    c = r.copy()
                    a[j] = np.maximum(r[j] - h, 0)
                    c[j] = np.minimum(r[j] + h, 1)
                    z = np.hstack([a, r, c])
                    t, y, u = val(z).reshape(3, -1)
                    q = r.copy()
                    q[j] = (
                        r[j]
                        + h * np.clip(0.5 * (u - t) / np.maximum(1.0e-20, 2 * y - t - u), -1.0, 1.0)
                    ).clip(0, 1)
                    z = np.hstack([z, q])
                    w0 = val(q)
                    r = z[
                        :, np.argmax(np.stack((t, y, u, w0)), axis=0) * len(y) + np.arange(len(y))
                    ]
                h *= 0.5
            if i == 2:
                r = np.sort(r, axis=0)
                r[:2] = np.minimum(1 - 1.0e-7, r[:2])
            tmp = val(r)
            high = max(vv.max(), tmp.max())
            cut = r[:, tmp > -l]
            if i == 1:
                cut = cut[0]
        info.append((cut.shape[-1], float("%.5g" % high)))
        if cut.size:
            N[i] = np.concatenate([N[i], cut], axis=-1)
    print(info, flush=True)
    return sum(t[0] for t in info)


if __name__ == "__main__":
    N = rows(6, 23, n * 7)
    for it in range(32 if mode == "triangles" else 22):
        R = solve(N)
        if mode == "pairs":
            np.savez(name, X=R[0], mode=mode)
        else:
            np.savez(
                name,
                mode=mode,
                X=R[0],
                A=R[1],
                B=R[2],
                eta=R[3],
                top=R[4],
                bound=bound,
                k=k,
                direction=direction,
            )
        if not add(N, R):
            break
