from modes import *
from model import setvar
import cvxpy as cp


def tensors():
    J = Z @ o.T == 12
    D = np.where(J.T)
    M = Z[D[1]].reshape(len(o), 400, 16)
    Q = 2 * M.astype(int) * 2 - 3 * o[:, None, :]  # eight times residual
    P = D[1].reshape(len(o), 400)
    aa = []
    for g in range(2):
        for j in range(len(o)):
            u = np.zeros((17, R))
            np.add.at(u[0], c[g, P[j]], -1)
            u[0, diag[g]] += 8
            for l in range(16):
                np.add.at(u[l + 1], c[g, P[j]], Q[j, :, l])
            aa.append(n[g] * u)
    return np.stack(aa)


def run():
    v, dens, W = setvar()
    mass = np.array([1.0, 2.0])
    W.append(mass @ dens == 1)
    cost = mass[i] * mass[b] * mult
    T = tensors()
    E = T[:, 0]
    M = sp.csr_matrix(T[:, 1:].reshape(-1, R))
    W.append(cp.norm(cp.reshape(M @ v, (len(T), 16), order="C"), axis=1) <= np.sqrt(112) * E @ v)
    pr = cp.Problem(cp.Maximize(cost @ v / 1080.0), W)
    val = pr.solve(solver="CLARABEL", tol_gap_abs=1.0e-9, tol_gap_rel=1.0e-9, tol_feas=1.0e-9)
    print("score", val * 1080, pr.status, "totals", dens.value * val * 1080, flush=True)
    np.savez("tight", c=v.value, val=val)


if __name__ == "__main__":
    run()
