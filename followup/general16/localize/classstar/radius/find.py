"""Recover a single invariant Gram factor from a numerical semidefinite dual."""

from modes import *
from model import setvar, relation
import cvxpy as cp


def recover():
    v, dens, W = setvar()
    W = W[:-1]
    mass = np.array([1.0, 2.0])
    cost = mass[i] * mass[b] * mult
    pr = cp.Problem(cp.Maximize(cost @ v / 1080.0), [*W, mass @ dens == 1])
    val = pr.solve(solver="CLARABEL", tol_gap_abs=1.0e-9, tol_gap_rel=1.0e-9, tol_feas=1.0e-9)
    print("score", val * 1080, pr.status, "totals", dens.value * val * 1080, flush=True)
    t = np.zeros(R)
    for (U, L), C in zip(relation(), W):
        t += np.einsum("ij,ijk->k", C.dual_value, U) * np.sqrt(n[i] * n[b]) * 1080 / mult
    t = (t + t[adj]) / 2
    print("diag", (t[diag] + mass**2) / mass, "off", max((t * mult / cost)[sq >= 4]), flush=True)
    return t


def root(t):
    M = []
    H = []
    for U, L in relation():
        T = U @ t
        ev, w = np.linalg.eigh((T + T.T) / 2)
        H.append(((w * np.sqrt(np.maximum(ev, 0))) @ w.T).ravel())
        M.append(U.reshape(-1, R))
    q = np.linalg.solve(np.vstack(M), np.concatenate(H))
    return (q + q[adj]) / 2


def check(q):
    J = np.zeros(R)
    for r, u, v, a in obs():
        J[r] = q[u] @ a @ q[v]
    return J


def output(q):
    with open("cert.txt", "w") as f:
        print(len(G), file=f)
        np.savetxt(f, G.reshape(-1, 16), fmt="%d")
        for g in range(len(n)):
            print(*V[g], off[g + 1] - off[g], file=f)
            for j in range(off[g], off[g + 1]):
                print(*Z[p[j]], int(q[j]), file=f)


if __name__ == "__main__":
    t = recover()
    q = root(t)
    print("recovery", max(abs(t - check(q))))
    m = np.array([1.0, 2.0])
    scale = 30_000_000
    Q = np.rint(q * scale * np.sqrt(1.00004)).astype(np.int64)
    J = check(Q / scale)
    print("diag", (J[diag] + m**2) / m, "off", max((J / m[i] / m[b])[sq >= 4]), flush=True)
    output(Q)
