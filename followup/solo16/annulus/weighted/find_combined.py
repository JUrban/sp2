"""Numerical discovery for the combined comparison. No optimization is needed for checking."""

from math import pi
import sys, json
from pathlib import Path
import numpy as np
import scipy.linalg as la
import cvxpy as cp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "defects"))
from find_joint import Q, X, parts, interp, residue


def gang(t, k):
    z = [np.ones_like(t), t]
    for i in range(1, k):
        z.append(((2 * i + 14) * t * z[-1] - i * z[-2]) / (i + 14))
    return np.stack(z, axis=-1)


def build(
    k=22,
    shift=0.006,
    lc=27,
    grid=202,
    eps=2.0e-5,
    backend="CLARABEL",
    denom=100000,
    u=3900 / 420,
    rho=3480 / 540,
    dlt=420,
    h=4,
    M=500,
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
    t0 = cp.Variable(nonneg=True)
    coef = cp.Variable(7, nonneg=True)
    z = np.unique(
        np.r_[np.linspace(1, min(2, h), 501), np.linspace(2, h, 401), 1 + 1 / 2.6, 2 - 1 / 5.30]
    )

    def evalp(z):
        Wp = [f(-X) for f, g, h0 in cols]
        W1 = np.polynomial.polynomial.polyval(z, interp(Wp) @ B).T
        O = z * (z * z - 1) * (z * z - 4)
        A = (z * z - 1) * (z * z - 4) * (0.25 - z * z / 20 + 11 * z / 80)
        R0 = -(3 / 172) * (3 - z) * (40 - z) * O
        H0 = z * O / 360
        Z = gang(-z / 4, 7)[:, 1:]
        return (
            W1,
            H0,
            Z,
            0.62 / 4320 * R0 - 0.0002135 * A,
            np.maximum(0, np.minimum(np.minimum(2.6 * (z - 1), 5.30 * (2 - z)), 1)),
        )

    w, u0, g, h0, e0 = evalp(z)
    p1 = gang(np.r_[0.0, 0.25, 0.5], 7)[:, 1:]
    C.extend(
        [
            p1 @ coef / 100 <= t0 * 0.0001 - 1e-8 * t,
            w @ D - q3 * u0 + g @ coef / 100 + h0 <= t0 * 0.0001 + e0 * charge - 1e-7 * t,
        ]
    )
    # Fix the signed moment to cancel the angular term.
    C.extend([t == tgt, cp.abs(q3) <= 4])
    C.extend([charge == 0, q3 == -0.375])
    cost0 = cp.sum(coef) / 100 + t0 * 0.0001 * (u * dlt - 1)
    objective = q + s / dlt - u * p + abs(rho) * u * q3 + charge * u * M + u * cost0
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
            "coef",
            np.round(np.r_[t0.value / 10000, coef.value / 100], 9),
            "cost0",
            cost0.value,
            flush=True,
        )
    assert t.value > 0
    ans = [[None] * 3 for _ in range(m)]
    for idx in free:
        z = K * Vx[idx]
        assert z.denom() == 1
        ans[int(idx % m)][int(idx // m)] = int(z)
    return (
        ans,
        [float(z) for z in [objective.value + shift * dlt, q1, s1, p1, q3.value, charge.value]],
        np.r_[t0.value / 10000, coef.value / 100].tolist(),
    )


if __name__ == "__main__":
    tab, _, v = build()
    # Display the extra polynomial rounded to the units used in the verification.
    z = np.rint(np.array(v) * 10**8).astype(int).tolist()
    z[0] = 6100
    print(z)
    Path("combined.json").write_text(json.dumps(tab) + "\n")
