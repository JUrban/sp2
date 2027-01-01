"""Explore the effect of marked cap constraints on a three-shell weighted count."""

from modes import *
from model import setvar, capvar
import cvxpy as cp


def rows(tag=0):
    # Table rows from one fixed insertion, counted around every p
    near = np.where(b == 0)[0]
    E = []
    for j in near:
        a = i[j]
        r = p[j]

        def row(off0, nj):
            return np.bincount(c[a, off0 + nj], minlength=R)

        d = np.zeros(R)
        d[j] = 1
        e = np.zeros(R)
        e[diag[a]] = 1
        P0 = row(start[2], np.where(P @ A[r] == 8)[0])
        Y0 = row(start[3], np.where(Y @ A[r] == 8)[0])
        X0 = row(start[1], idx[r])
        assert (P0.sum(), Y0.sum(), X0.sum()) == (30, 1920, 960)
        E.extend([n[a] * (d + P0 / 2 + Y0 / 16 - e), n[a] * (d + X0 / 8 - e)])
    for a in range(4):
        e = np.zeros(R)
        e[diag[a]] = 1
        E.extend([n[a] * ((i == a) * (b == j) * s / D - e) for j, D in zip([2, 3], [32, 512])])
    return np.array(E)


def solve(t=1, mode=1, out=None):
    y, dens, W = setvar()
    mass = np.array([t, t, 135 - 120 * t, 135 / 16])
    if mode >= 1:
        W.append(rows() @ y <= 0)
    if mode >= 2:
        W += capvar(y, dens, 2)
    if mode >= 3:
        # Products of nonnegative moment slack
        W += slackvar(y)
    W.append(mass @ dens == 1)
    cost = mult * mass[i] * mass[b]
    prob = cp.Problem(cp.Maximize(cost @ y / 4320.0), W)
    val = prob.solve(solver="CLARABEL", tol_gap_abs=1.0e-9, tol_gap_rel=1.0e-9, tol_feas=1.0e-9)
    M = np.zeros((4, 4))
    np.add.at(M, (i, b), y.value * mult)
    print(
        "t",
        t,
        "mode",
        mode,
        "score",
        round(val * 4320, 6),
        prob.status,
        "scaled totals",
        np.round(dens.value * val * 4320, 4),
    )
    print("conditional counts")
    print(np.round(M / dens.value[:, None], 3), flush=True)
    if out:
        np.savez(out, c=y.value, val=val, t=t, mode=mode)


if __name__ == "__main__":
    for t in (1, 0.5):
        for mode in [0, 1, 2]:
            solve(t, mode, "m_%s_%s" % (t, mode))
