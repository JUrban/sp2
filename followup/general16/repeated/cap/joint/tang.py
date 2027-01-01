from itertools import combinations_with_replacement, permutations
import numpy as np
import cvxpy as cp
from scipy.sparse import coo_matrix
from supports import g as zonal
import sys
import os


def go(Z, D=7, cap=6, N=0):
    Z = np.array(Z)
    bw = np.load("bw.npz")
    pos = np.searchsorted(Z, bw["Z"])
    assert np.all(Z[pos] == bw["Z"])
    m = len(Z)
    V = np.array(list(combinations_with_replacement(range(m), 3)))
    x = Z / 4
    a, b, c = x[V].T
    V = V[(1 - a * a - b * b - c * c + 2 * a * b * c >= -1e-10)]
    r, i, j, k = np.array([(r, *v) for r, tri in enumerate(V) for v in set(permutations(tri))]).T
    t0 = np.zeros((m, m, m))
    t0[np.ix_(pos, pos, pos)] = bw["T"]
    L = np.zeros(m)
    L[pos] = bw["L"]
    B = t0[tuple(V.T)]
    scale = np.interp(Z, [-4, -3, -2, -1, 0, 1, 2], [1, 3, 200, 900, 1700, 800, 280])
    scaleY = np.maximum(1, np.prod(scale[V], axis=1) / 700)
    scaleY[V[:, 0] == 0] = scale[V[V[:, 0] == 0, 1]]
    Evar = cp.Variable(m)
    E = cp.multiply(scale, Evar)
    Yvar = cp.Variable(len(V))
    Y = cp.multiply(scaleY, Yvar)
    C = [Yvar[B == 0] >= 0, Evar[L == 0] >= 0, E[0] == -1]
    P = zonal(x, 16)
    C.append(P[np.abs(P @ L + 1) < 1e-6] @ E >= 0)

    def map(v, sel=True):
        return coo_matrix(
            (np.broadcast_to(v, r.shape), (m * i + j, r)), shape=(m * m, len(V))
        ).tocsc()

    def mat(A):
        return cp.reshape(A @ Y, (m, m), order="C")

    def spoke(q):
        return mat(map(q))

    T = spoke(1.0)
    un = E - T[0, :] - cp.multiply(Z == -4, E)
    mask = (Z > 0) & (Z < 1)
    C.extend([un >= 0, cp.sum(un) <= 5000])
    if N:
        C.append(cp.sum(T, axis=1) == (N - 2) * un + 4318 * T[0, :] + L * cp.sum(E))
    ds = scale**-0.5
    M = T + cp.diag(E) - cp.outer(E, L) - cp.outer(L, E)
    # Variance for counts across marks, conditioned on absence of opposite.
    M = cp.multiply(M, ds[:, None] * ds[None, :])
    C.append(M >> 0)
    u = (x[k] - x[i] * x[j]) / np.sqrt(
        np.where((i * j) > 0, (1 - x[i] * x[i]) * (1 - x[j] * x[j]), 1)
    )
    for d, h in enumerate(zonal(u, D, 15)):
        if d == 0:
            continue
        A = map(h)
        V0 = (A @ B).reshape(m, m) + np.diag(L)
        W = V0[1:, 1:] * np.outer(ds[1:], ds[1:])
        s, U = np.linalg.eigh(W)
        Q = U[:, s < 1.0e-7] * ds[1:, None]
        M = mat(A) + cp.diag(E)
        C.append(Q.T @ M[1:, 1:] @ Q >> 0)
    long = Z <= -3
    c = np.sqrt(8 + 8 / cap)
    J = lambda t: t * (t * t - 1) * (t * t - 4)
    gamma = 103 / 13
    beta = (2880 - cap * c * J(c)) / (720 * (16 - gamma) - cap * (c * c - gamma) * J(c))
    C.append(cp.sum(un[long]) <= cap)
    C.append((-Z[long] - 2.64) @ un[long] <= cap * (c - 2.64))
    for pa in [0, beta]:
        F = lambda t: J(t) * (t + (t * t - gamma) * pa)
        f = np.where(long, F(Z) / F(-4), 0)
        C.extend([f @ E <= 0, (T + cp.diag(E)) @ f <= E])
    C.extend([(T + cp.diag(E)) @ (long * (Z > -4)) <= cap * un])
    # Opposite-chord payments
    theta = Z[mask]
    f = (j == m - 1) & (k == m - 1)
    H = coo_matrix((np.ones_like(k[f]), (i[f], r[f])), shape=(m, len(V))).tocsc()
    U = 6 * E[mask] + (H @ Y)[mask]
    A = (
        theta
        * J(theta)
        * np.maximum(10.9, 23.3 * np.exp(np.minimum(2.1 * (theta - 0.9), 2 * (theta - 0.9))))
        * 3
        / 4
    )
    pay = cp.Variable(len(A), nonneg=True)
    b = ((2 + theta / 2) ** 2 / 15 + (1 - theta / 2) * (2 - theta / 2)) / 2
    alpha = theta / (4 + theta)
    q = (1 + alpha) / (1 + 15 * alpha)
    M = (1 - alpha) * (1 + q) ** 2 / ((2 * q - alpha) / 15 - q * q * alpha)
    C.append(pay >= cp.multiply(1 / M, E[mask]))
    for l, v in enumerate(b):
        C.append(
            cp.SOC(
                100 * pay[l] + U[l] / 100,
                cp.hstack([100 * pay[l] - U[l] / 100, 2 * np.sqrt(v) * E[mask][l]]),
            )
        )
    if "RATE" in os.environ:
        C.append(A @ pay >= 30)
    optim = cp.sum(E) - A @ pay * float(os.getenv("FACTOR", "1."))
    print("start", D, cap, m, len(B), flush=True)
    p = cp.Problem(cp.Maximize(optim), C)
    val = p.solve(
        solver="CLARABEL",
        max_iter=120,
        tol_gap_abs=1e-7,
        tol_gap_rel=1e-8,
        tol_feas=1e-9,
        verbose=bool(os.getenv("V")),
    )
    print("sol", D, cap, m, "frule", N, p.status, val, flush=True)
    if E.value is not None:
        print("pair", np.round(E.value, 2), "un", np.round(un.value, 2))
        print(
            "tau",
            np.round(U.value / E.value[mask] - 6, 3),
            "pay",
            A @ pay.value,
            "size",
            np.sum(E.value),
        )
        print("worst", max(max(np.atleast_1d(h.violation())) for h in C))


if __name__ == "__main__":
    h = int(sys.argv[1])
    d = int(sys.argv[2])
    z = list(map(float, sys.argv[3].split(","))) + list(
        map(float, os.getenv("GRID", "-2,-1,0,.75,.88,.94,1,2").split(","))
    )
    go(z, d, h)
