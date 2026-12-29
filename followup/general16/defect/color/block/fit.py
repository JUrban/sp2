"""Numerical fitting. Print eight rows of candidate data to stdout. Only check.py certifies them."""

import sys, json
from pathlib import Path

CROSS = Path(__file__).resolve().parents[1] / "cross"
sys.path.insert(0, str(CROSS))
import search as s
import numpy as np
import scipy.special as sf
import scipy.optimize as so

pi = np.pi
base = 1.28
model = s.Model()
T = np.array(
    [0.78, 0.85, 0.95, 1.065, 1.18, 1.29, 1.41, 1.55, 1.72, 1.92, 2.2, 2.56, 2.98, 3.54, 4.27, 5.1]
)


def fc(n, T=T, a=base):
    u, w = sf.roots_legendre(64)
    u = 0.5 * (u + 1)
    w = w * 0.5
    J = s.J(n, a - 1j * u)
    L = (J @ (w * np.exp(-pi * 1j * u))).real
    # terms p=-sin(pi s) e^{-t pi s}, which means E=pi s(s-1)e^{-pi ts}
    A = np.c_[(J @ w).real + L, L, -s.J(n, T - 1j).imag]
    h, w = s.panels(np.array([0.0, 0.5, 1.5, 3.5, 7.5, 15.0, 30.0, 60.0, 120.0, 240.0]), 24)
    A = np.c_[A, pi * s.J(n, a + h - 1j).imag @ (w * np.exp(-pi * h * 0.2))]
    return A


def C(y, T=T, a=base):
    return np.c_[
        np.exp(-pi * y * a)[:, None] * np.c_[np.ones(len(y)), y],
        (pi * y * (y - 1))[:, None] * np.exp(-pi * y[:, None] * T),
        -(pi * y * (y - 1)) * np.exp(-pi * y * a) / (y + 0.2),
    ]


def JA(n, U):
    J = s.J(n, U)
    return np.c_[J, J * (8 / pi / U - n[:, None] / U**2)]


def JB(y, U):
    J = np.exp(-pi * y[:, None] * U)
    return np.c_[J, J * y[:, None]]


def solve(
    U=np.geomspace(0.58, 2.1, 10),
    t=T,
    a=base,
    ds=None,
    R=4.0,
    cut=1.0e-5,
    ztest=lambda y: s.floorU(y, 0, 80),
    cap=100,
    dens=1,
    cf=2.0e-6,
    margin=3.0e-6,
    iters=24,
):
    if ds is None:
        ds = U[0]
    n = np.r_[
        np.arange(R, 10, 0.03 / dens),
        np.arange(10, 30, 0.09 / dens),
        np.arange(30, 100, 0.27 / dens),
    ]
    if R > 4:
        n = np.r_[4.0, n]
    v = np.r_[
        np.arange(4, 8, 0.02 / dens), np.arange(8, 21, 0.04 / dens), np.arange(21, 62, 0.32 / dens)
    ]
    y = np.r_[
        np.arange(0, 3, 0.012 / dens),
        np.arange(3, 8, 0.045 / dens),
        np.geomspace(8, 45, int(95 * dens)),
    ]
    z = ztest(y)
    G = C(y, t, a)
    A = fc(n, t, a)
    S = A / np.exp(0.35 * (4 - n))[:, None] / 1e-5 / (4 / n[:, None]) ** 5
    I = JA(v, U)
    F = JB(y, U)
    H = JA(np.array([0]), U)[0]
    Sscale = np.maximum(1, abs(S).max(axis=1) / 30)
    Xi = I / I.max(axis=1)[:, None] * 1e1
    scale = np.exp(-pi * ds * y)
    D = G / np.sqrt(z * scale)[:, None]
    L = F / scale[:, None]
    nb = I.shape[1]
    nx = S.shape[1]
    # put x then b.
    Aeq = np.zeros((len(n) + len(v), nx + nb))
    Aeq[: len(n), :nx] = S / Sscale[:, None]
    Aeq[len(n) :, nx:] = Xi
    price = np.r_[-2, np.zeros(nx - 1), 16 * H]
    bounds = [(0, 1.5)] + [(-cap, cap)] * (nx - 2) + [(1.0e-7, 1.0)] + [(-cap, cap)] * nb
    bounds[nx + nb // 2] = (1e-8, cap)
    bounds[-1] = (1e-8, cap)
    rows = [Aeq]
    rhs = [np.r_[-cf / Sscale, np.full(len(v), -cut)]]

    def tangent(q, ids):
        rows.append(np.c_[2 * q[ids, None] * D[ids], -L[ids]])
        rhs.append(q[ids] ** 2 - margin)

    ix = np.arange(len(y))
    for w in [0, 0.02, -0.02, 0.1, -0.1, 0.3, -0.3, 0.6, -0.6]:
        tangent(np.full(len(y), w), ix[:: 2 if w else 1])
    for k in range(iters):
        V = np.concatenate(rows)
        B = np.concatenate(rhs)
        z = so.linprog(
            price,
            A_ub=V,
            b_ub=B,
            bounds=bounds,
            method="highs-ds",
            options=dict(
                threads=1,
                primal_feasibility_tolerance=2.0e-9,
                dual_feasibility_tolerance=2.0e-9,
                time_limit=60,
            ),
        )
        if not z.success:
            raise ArithmeticError(k, z.message)
        x = z.x[:nx]
        b = z.x[nx:]
        q = D @ x
        l = L @ b
        slack = l - q**2
        ids = np.flatnonzero(slack < margin * 0.9)
        if len(ids) == 0:
            break
        tangent(q, ids)
    print("score", -z.fun, "minimum scaled slack", slack.min(), file=sys.stderr, flush=True)
    return {k: np.rint(a * 1e14).astype(np.int64).tolist() for k, a in [("x", x), ("b", b)]}


if __name__ == "__main__":
    data = json.loads((CROSS / "data.json").read_text())
    U = np.array([0.58, 0.65, 0.74, 0.85, 0.985, 1.14, 1.33, 1.57, 1.88, 2.25])
    rows = []
    for k in range(8):

        def spectrum(y):
            if k < 3:
                return s.floorU(y, k / 2, 80)
            return model.spec(y) @ np.r_[1, np.array(data[k - 3]["p"]) / 1e13]

        rows.append(solve(U, cap=100, dens=1.6, ztest=spectrum, cut=4e-4, cf=3e-5, margin=1.4e-6))
    print(json.dumps(rows, indent=2))
