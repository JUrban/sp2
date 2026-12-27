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
        add(1, t, der=t < 0)
    add(1, 2, -ell / 2)
    add(1, 3, -kap / 2)
    for t in [-6, -4, -3, -2, -1, 0, 1, 2, 3]:
        add(2, t, der=(-4 <= t <= 0))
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


def parts(cols):
    group = []
    a, b = Q(-6), Q(1)
    for f, g, h in cols:
        U = -h
        D = (1 - X) * (X + 6) * X**2 * (X + 1) ** 2 * (X + 2) ** 2 * (X + 3) ** 2 * (X + 4) ** 2
        q, r = divmod(U, D)
        assert not r
        group.append(q(X * (b - a) / 2 + (a + b) / 2))
    yield group
    group = []
    a, b = Q(-4899, 1000), Q(0)
    for f, g, h in cols:
        U = -g
        D = -X * (X + 1) ** 2 * (X + 2) ** 2 * (X + 3) ** 2
        q, r = divmod(U, D)
        assert not r
        group.append(q(X * (b - a) / 2 + (a + b) / 2))
    yield group


def interp(polys):
    n = max(q.degree() for q in polys)
    return np.array([[float(q[j]) for q in polys] for j in range(n + 1)])


def build(
    k=22,
    shift=0.006,
    lc=27,
    grid=202,
    eps=2.0e-5,
    backend="CLARABEL",
    denom=100000,
    u=7,
    rho=6,
    dlt=5,
    h=3.0,
    M=20,
    printit=True,
    tgt=0.03,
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
    q3 = cp.Variable()
    charge = cp.Variable(nonneg=True)
    for left, right, bad in [(1.0, 2.0, True), (2.0, h, False)]:
        z = np.linspace(left, right, 151)
        cols1 = [f(-X) for f, g, h0 in cols]
        if bad:
            U = np.array([(z * z - 1) * (z * z - 4) * z * z / 360])
            W = np.polynomial.polynomial.polyval(z, interp(cols1) @ B).T
            C.append(W @ D - cp.multiply(q3, U[0]) <= charge - 1.0e-6 * t)
        else:
            pol = []
            for f in cols1:
                # Must account for value kappa at 1 via the residual. Divide only common root at 2.
                f2, r2 = divmod(f, X - 2)
                assert not r2
                pol.append(f2)
            W = np.polynomial.polynomial.polyval(z, interp(pol) @ B).T
            U = (z * z - 1) * (z + 2) * z * z / 360
            C.append(W @ D - cp.multiply(q3, U) <= -1.0e-6 * t)
    C.extend([t == tgt, cp.abs(q3) <= 4])
    objective = q + s / dlt - u * p + rho * u * q3 + charge * u * M
    for j in range(m):
        a, b, c = F[:, j]
        if j == 0:
            a = a + shift / 0.006
        C.append(cp.SOC(a + c - 2 * eps * t, cp.hstack([a - c, 2 * b])))
    matrices = []
    for i, group in enumerate(parts(cols)):
        A = interp(group) @ B
        matrices.append(A)
        z = np.cos(np.linspace(0, pi, grid + 1))
        M = np.polynomial.polynomial.polyval(z, A).T
        rowscale = np.linalg.norm(M, axis=1)
        C.append((M / rowscale[:, None]) @ D >= 2e-5 * t)
    prob = cp.Problem(cp.Minimize(objective), C)
    prob.solve(
        solver=backend,
        tol_gap_abs=1.0e-9,
        tol_feas=1.0e-10,
        tol_gap_rel=1.0e-9,
        max_iter=400,
        max_threads=1,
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
        prob = cp.Problem(cp.Minimize(objective), C)
        prob.solve(
            solver=backend,
            tol_gap_abs=1.0e-9,
            tol_feas=1.0e-10,
            tol_gap_rel=1.0e-9,
            max_iter=400,
            max_threads=1,
        )

    if y.value is None:
        print("fail", prob.status, k, lc, flush=True)
        return
    freevec = B @ D.value
    K = 10**13
    a = [Q(1)] + [Q(round(v * K), K) for v in freevec[1:]]

    def dot(l):
        return sum(u * v for u, v in zip(a, l))

    q1, s1, p1 = map(dot, (q0, sl, p0))
    Vx = [dot(r) for r in V]
    if printit:
        print(
            u,
            rho,
            dlt,
            h,
            lc,
            "obj",
            objective.value + shift * dlt,
            "q3",
            q3.value,
            "bad",
            charge.value,
            "degree",
            k,
            "margin",
            float(t.value),
            "q, s, p",
            *[float(z) for z in [q1, s1, p1]],
            prob.status,
            flush=True,
        )
    assert t.value > 0
    ans = [[None] * 3 for _ in range(m)]
    for idx in free:
        z = K * Vx[idx]
        assert z.denom() == 1
        ans[int(idx % m)][int(idx // m)] = int(z)
    return ans, [
        float(z) for z in [objective.value + shift * dlt, q1, s1, p1, q3.value, charge.value]
    ]


if __name__ == "__main__":
    from pathlib import Path

    tasks = [
        (11.25, 6.70, 5, 3.2),
        (12, 6.9, 24, 3.32),
        (14, 7.13, 110, 3.47),
        (14, 7.32, 240, 3.6),
        (11, 8.0, 420, 4.0),
    ]
    for a, b, c, d in tasks:
        z, v = build(u=a, rho=b, dlt=c, h=d, M=32)
        Path(f"cert{round(d * 100)}.json").write_text(json.dumps(z) + "\n")
