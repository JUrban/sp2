"""Numerical joint shell certificate with rational affine projection."""

from flint import fmpq as Q, fmpq_mat as Mat, fmpq_poly as P
from math import sqrt, pi
import scipy.linalg as la
import cvxpy as cp
import numpy as np
import json

X = P([0, 1])


def zb(i, k):
    a = [4, 1, 6][i]
    b = 24 if i == 1 else 1
    # polynomials Z_j(t/sqrt(ab)), multiplied by sqrt(24) in odd degree for the cross block
    Z = [P([1]), X / a]
    for j in range(1, k):
        Z.append(((2 * j + 14) * X * Z[-1] / (a * (b if j % 2 else 1)) - j * Z[-2]) / (j + 14))
    return Z


def grids(deg, i):
    # row scaling for the positive matrix cones
    a = [0.006, 0.09, 0.6, 2.0, 5.0, 12.0, 11.0, 0.7, 0.05, 0.02, 0.005, 0.5] + [0.0005] * (
        deg - 11
    )
    b = [
        1.6e-6,
        1.9e-5,
        0.0001,
        0.00038,
        0.001,
        0.002,
        0.0036,
        0.0048,
        0.005,
        0.004,
        0.0023,
        0.00072,
    ] + [5.0e-5] * (deg - 11)
    for j in [13, 15, 17, 19, 21, 23, 25, 27, 29, 31]:
        if j <= deg:
            a[j] = 0.12 if j in [13, 15, 17] else 0.02
    return np.array(
        [a, [sqrt(u * v / (24 if j % 2 else 1)) for j, (u, v) in enumerate(zip(a, b))], b][i]
    )


def residue(k, lc=23, denom=100000):
    m = k + 1
    B = [zb(i, k) for i in range(3)]

    def val(i, z, der=0):
        r = [Q(0)] * (3 * m)
        r[m * i : m * (i + 1)] = [p.derivative()(z) if der else p(z) for p in B[i]]
        return r

    rows = []

    def add(i, t, result=0, der=False):
        rows.append(val(i, t) + [Q(result)])
        if der:
            rows.append(val(i, t, 1) + [Q(0)])

    ell = Q(lc, denom)
    kap = (480 * ell - 1) / 72
    for t in [-2, -1, 0, 2]:
        add(0, t)
    add(0, 1, kap)
    for t in range(-3, 2):
        add(1, t, der=t < -1)
    add(1, 2, -ell / 2)
    add(1, 3, -kap / 2)
    for t in [-6, -4, -3, -2, -1, 0, 1, 2, 3]:
        add(2, t, der=(-4 <= t <= -1))
    add(2, 4, ell)
    r = [-t for t in val(2, 6)]
    r[m] += 8640
    r[2 * m] += 122880
    rows.append(r + [Q(1)])
    scale = np.concatenate([grids(k, i) for i in range(3)])
    A = np.array(rows, float)[:, :-1] * scale
    pivot = la.qr((A.T / np.linalg.norm(A, axis=1)).T, pivoting=True)[2]
    h = len(rows)
    basic = pivot[:h]
    free = pivot[h:]
    S = Mat([[r[j] for j in basic] for r in rows])
    T = Mat([[r[-1]] + [-r[j] for j in free] for r in rows])
    W = (S.inv() * T).tolist()
    V = [[Q(0)] * (len(free) + 1) for _ in range(3 * m)]
    for j, l in zip(basic, W):
        V[j] = l
    for a, j in enumerate(free, 1):
        V[j][a] = Q(1)
    cols = []
    for col in zip(*V):
        cols.append(
            [
                sum((z * p for z, p in zip(col[i * m : (i + 1) * m], bl)), P([0]))
                for i, bl in enumerate(B)
            ]
        )
    # Exact constant formulas, avoid cancellation in optimization.
    p0 = [r[0](-4) for r in cols]
    q0 = [2 * (4320 * u + 61440 * v) - r[0](4) - p for u, v, r, p in zip(V[0], V[m], cols, p0)]
    sl = [
        4320 * (r[0](4) + p - 4320 * u - 61440 * v) + 61440 * (r[2](6) - 4320 * v - 61440 * w)
        for u, v, w, r, p in zip(V[0], V[m], V[2 * m], cols, p0)
    ]
    return free, scale, V, cols, p0, q0, sl


def parts(cols, cut=175, rate=Q(1, 4)):
    c = Q(3) + Q(cut, 1000)
    # We want these five quotients positive.
    part = [(-Q(4899, 1000), Q(-1)), (Q(-6), Q(0)), (Q(-3), Q(-2)), (Q(-4), -c), (-c, Q(-3))]
    for a, b in part:
        out = []
        for f, g, h in cols:
            if a == part[0][0]:
                U = -g
                D = -(X + 1) * (X + 2) ** 2 * (X + 3) ** 2
            elif a == part[1][0]:
                U = -h
                D = (-X) * (X + 1) ** 2 * (X + 2) ** 2 * (X + 3) ** 2 * (X + 4) ** 2 * (X + 6)
            elif a == Q(-3):
                U = -f
                D = -X - 2
            elif a == -c:
                U = f(-4) * rate * (-X - 3) - f
                D = P([1])
            else:
                U = f(-4) * (-X - 3) - f
                D = X + 4
            q, r = divmod(U, D)
            assert not r
            out.append(q(X * (b - a) / 2 + (a + b) / 2))
        yield out


def interp(polys):
    n = max(q.degree() for q in polys)
    return np.array([[float(q[j]) for q in polys] for j in range(n + 1)])


def build(
    k=22,
    lc=23,
    cut=175,
    target=40.0,
    grid=202,
    eps=1.0e-5,
    backend="CLARABEL",
    denom=100000,
    rate=Q(1, 3),
    pen=Q(7, 20),
):
    m = k + 1
    free, scale, V, cols, p0, q0, sl = residue(k, lc, denom)
    # QR of normalized affine subspace, choose the minimum norm center.
    A = np.asarray(V, float) / scale[:, None]
    Y, R = np.linalg.qr(A[:, 1:])
    center = A[:, 0] - Y @ (Y.T @ A[:, 0])
    B = np.eye(len(free) + 1)
    B[1:, 1:] = la.inv(R)
    B[1:, 0] = -B[1:, 1:] @ (Y.T @ A[:, 0])
    C = []
    y = cp.Variable(len(free))
    t = cp.Variable()
    D = cp.hstack((1.0, y))
    F = cp.reshape(Y @ y + center, (3, m), order="C")

    def form(q):
        return (np.array(q, float) @ B) @ D

    q, s, p = map(form, [q0, sl, p0])
    C.extend(
        [
            q + s - 5 * float(1 - pen * rate) * p + 4 * t <= target,
            q + s / 2 + 4 * t <= target,
            p >= 0.8,
            s >= 0,
            t <= 1,
        ]
    )
    for j in range(m):
        a, b, c = F[:, j]
        C.append(cp.SOC(a + c - 2 * eps * t, cp.hstack([a - c, 2 * b])))
    matrices = []
    for i, group in enumerate(parts(cols, cut, rate)):
        A = interp(group) @ B
        matrices.append(A)
        z = np.cos(np.linspace(0, pi, grid + 1))
        M = np.polynomial.polynomial.polyval(z, A).T
        beta = np.linalg.norm(M, axis=1)
        C.append((M / beta[:, None]) @ D >= 2e-5 * t)
    prob = cp.Problem(cp.Maximize(t), C)
    prob.solve(
        solver=backend, tol_gap_abs=1.0e-9, tol_feas=1.0e-10, tol_gap_rel=1.0e-9, max_iter=400
    )

    for _ in range(10):
        if y.value is None:
            break
        added = False
        for A in matrices:
            row = A @ D.value
            der = np.polynomial.polynomial.polyroots(np.polynomial.polynomial.polyder(row))
            loc = [float(u.real) for u in der if abs(u.imag) < 1.0e-6 and abs(u.real) < 1]
            if not loc:
                continue
            M = np.polynomial.polynomial.polyval(np.array(loc), A).T
            M = M / np.linalg.norm(M, axis=1)[:, None]
            if np.min(M @ D.value) < 1.9e-5 * t.value:
                C.append(M @ D >= 2.0e-5 * t)
                added = True
        if not added:
            break
        prob = cp.Problem(cp.Maximize(t), C)
        prob.solve(
            solver=backend, tol_gap_abs=1.0e-9, tol_feas=1.0e-10, tol_gap_rel=1.0e-9, max_iter=400
        )

    if y.value is None:
        print("fail", prob.status, k, lc, cut, flush=True)
        return
    freevec = B @ D.value
    K = 10**10
    a = [Q(1)] + [Q(round(v * K), K) for v in freevec[1:]]

    def dot(l):
        return sum(u * v for u, v in zip(a, l))

    q1, s1, p1 = map(dot, (q0, sl, p0))
    Vx = [dot(r) for r in V]
    print(
        "model",
        k,
        lc,
        cut,
        "margin",
        float(t.value),
        "goal1",
        float(q1 + s1 - 5 * (1 - pen * rate) * p1),
        "goal2",
        float(q1 + s1 / 2),
        "qsp",
        list(map(float, [q1, s1, p1])),
        prob.status,
        flush=True,
    )
    stats = []
    for j in range(m):
        r, s, t0 = Vx[j], Vx[j + m], Vx[j + 2 * m]
        w = r * t0 - s * s * (24 if j % 2 else 1)
        if min(r, t0, w) < 0:
            print("NEGATIVE", j, float(r), float(t0), float(w), flush=True)
        stats.append(float(w) / (scale[j] * scale[j + 2 * m]))
    # Only the free coefficients need to be recorded.
    ans = [[None] * 3 for j in range(m)]
    for idx in free:
        z = K * Vx[idx]
        assert z.denom() == 1
        ans[int(idx % m)][int(idx // m)] = int(z)
    return ans


if __name__ == "__main__":
    print(json.dumps(build()))
