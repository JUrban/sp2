from modes import *
from model import setvar
import cvxpy as cp


def constraints(v):
    J = Z @ o.T == 12
    vv = []
    for j in range(len(n)):
        red = sp.coo_matrix((np.ones(N, int), (np.arange(N), c[j])), shape=(N, R))
        M = sp.csr_matrix(J.T) @ red
        H = n[j] * (M @ v - 8 * v[diag[j]])
        vv.append(H <= 0)
    return vv


def opt(a=1, mode=0, out=None):
    v, dens, W = setvar()
    if mode > 0:
        W += constraints(v)
    mass = np.array([a, 2.0])
    W.append(mass @ dens == 1)
    cost = mass[i] * mass[b] * mult
    prob = cp.Problem(cp.Maximize(cost @ v / 1080.0), W)
    val = prob.solve(solver="CLARABEL", tol_gap_abs=1.0e-9, tol_gap_rel=1.0e-9, tol_feas=1.0e-9)
    print(
        "mode",
        mode,
        "score",
        round(val * 1080, 6),
        prob.status,
        "scaled totals",
        np.round(dens.value * val * 1080, 4),
    )
    if out:
        np.savez(out, c=v.value, val=val, mode=mode)


if __name__ == "__main__":
    for j in [0, 1]:
        opt(mode=j, out="n%d" % j)
