from model import *


def rotate():
    ok = (sq == 4) | (sq == 5)
    y = (V[i] - Z[p]) @ code
    key = Z @ code
    perm = key.argsort()
    t = perm[np.searchsorted(key[perm], y[ok])]
    assert np.all(Z[t] == V[i[ok]] - Z[p[ok]])
    m = np.arange(R)
    m[ok] = c[i[ok], t]
    assert np.all(m[m] == np.arange(R)) and np.all(mult[m] == mult)
    return m, ok


rot, closed = rotate()


def solveG(alpha, mode=2, out=None, trade=0):
    y, dens, W = setvar()
    mass = np.array([1.0, 1.0, alpha])
    W += capvar(y, dens, mode)
    W.append(dens @ mass == 1)
    cost = mult * mass[i] * mass[b]
    obj = cost @ y
    part = (
        np.where((rot > np.arange(R)) & (adj >= np.arange(R)))[0]
        if False
        else np.flatnonzero(rot > np.arange(R))
    )
    W.append(cp.multiply(np.sqrt(mult[part]), y[part] - y[rot[part]]) == 0)
    if trade == 1:
        W.append(dens[2] >= 1.0e-3)
    prob = cp.Problem(cp.Maximize(obj / 4320.0), W)
    val = prob.solve(solver="CLARABEL", tol_gap_abs=1.0e-9, tol_gap_rel=1.0e-9, tol_feas=1.0e-9)
    print("alpha", alpha, "mode", mode, "score", val * 4320, prob.status, dens.value, flush=True)
    if out:
        np.savez(out, c=y.value, val=val)


if __name__ == "__main__":
    for j in [0, 1, 2, 3]:
        solveG(1 / 12, j, "G%d" % j)
