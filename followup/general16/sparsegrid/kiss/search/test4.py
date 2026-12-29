from globalmodel import *
from fullp import quick

FG = np.load("fourG.npz")
F = FG["F"]
lookup = quick()
delta = lookup(V[i] - Z[p])
R0 = lookup(V)
assert np.all(delta[adj] == delta)
assert np.all(delta[closed] == R0[b[rot[closed]]])


def setup(mode=2, loc=True, comp=False):
    # occupancy
    k = len(F)
    u = cp.Variable(k, nonneg=True)
    val = F[0] @ u / 2**24
    W = [
        u <= 1,
        u[0] == 1,
        u[FG["sel"][1:3]] == 0,
        cp.multiply(1 / np.maximum(np.max(abs(F), axis=1) * 0.0001, 1.0), F @ u) >= 0,
    ]
    W.append(n[:2] @ u[R0[:2]] / 4320 <= 1)
    if not loc:
        return val, u, None, W
    y, dens, P = setvar()
    W += P + capvar(y, dens, mode)
    W.append(dens == cp.multiply(n / 4320, u[R0]))
    part = np.flatnonzero(rot > np.arange(R))
    W.append(cp.multiply(30 * np.sqrt(mult[part]), y[part] - y[rot[part]]) == 0)
    W.append(cp.multiply(100 * np.sqrt(mult), y - u[delta] / 4320) <= 0)
    # second moments about the orbit means
    Q = []
    for j in range(3):
        Q.append(cp.hstack([((mult * ((i == j) & (b == l))) / 4320) @ y for l in range(3)]))
    W.append(
        cp.bmat(
            [
                [cp.Constant(np.ones((1, 1))), cp.reshape(dens, (1, 3), order="C")],
                [cp.reshape(dens, (3, 1), order="C"), cp.vstack(Q)],
            ]
        )
        >> 0
    )
    if comp:
        for U, L in relation():
            dim = len(L)
            A = U.reshape(dim * dim, -1)
            V0 = sp.csr_matrix(A)
            V0.data[abs(V0.data) < 1.0e-9] = 0
            V0.eliminate_zeros()
            scale = max(np.max(abs(A)) * 0.0003, 1.0)
            W.append(cp.reshape((V0 @ (u[delta] - 4320 * y)) / scale, (dim, dim), order="C") >> 0)
    return val, u, y, W


def run(m, local=True, comp=False):
    obj, u, y, C = setup(m, local, comp)
    P = cp.Problem(cp.Maximize(obj), C)
    v = P.solve(solver="CLARABEL", tol_gap_abs=1.0e-8, tol_gap_rel=1.0e-8, tol_feas=1.0e-8)
    print(m, local, comp, P.status, v, "pop", u.value[R0] * n, flush=True)
    print(
        "spec",
        [
            (int(z), round((F @ u.value)[z], 6))
            for z in np.flatnonzero((F @ u.value) * FG["r"] > 1.0e6)
        ],
        flush=True,
    )
    np.savez(
        "per" + str(m) + str(int(local)) + str(int(comp)),
        u=u.value,
        y=None if y is None else y.value,
    )


if __name__ == "__main__":
    run(0, False, False)
    run(1, True, False)
    run(2, True, True)
    run(3, True, True)
