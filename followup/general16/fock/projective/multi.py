"""Numerical joint-scale comparison. Finite support and frequency samples."""

from data import measures, np, os
from probe import scatter
import sys, time
import cvxpy as cp
from scipy.special import hyp0f1


def data(name):
    x, m, rho = measures(name, int(os.getenv("CUT", "96")), int(os.getenv("GK", "3")))
    if name in ["tier", "tapered"]:
        rho *= float(os.getenv("FACTOR", ".99980"))
        x, m = scatter(x, m, float(os.getenv("QUANT", ".15")))
    if name == "all":
        x, m = scatter(x, m, 0.05)
    use = (x > 0) & (m > 0) & (x <= float(os.getenv("CUT", "96")))
    return np.r_[0.0, x[use]], np.sqrt(np.r_[1.0, m[use]]), rho


def fit(name):
    t0 = time.time()
    x, root, rho = data(name)
    a = np.r_[0.0, list(map(float, os.getenv("SCALES", ".33,.425,.5,.575,.65").split(",")))]
    k = len(a)
    M = len(x)
    p = a**8 / rho
    lagorder = int(os.getenv("DEG", "4"))
    assert max(p) < 1
    W = [cp.Variable((k, k), symmetric=True) for i in range(M)]
    v = cp.vstack([cp.vec(Q, order="F") for Q in W])
    cons = [Q >> 0 for Q in W] + [v[:, 0] == 1, W[0][0, 1:] == np.sqrt(p[1:])]
    dif = []
    for j in range(1, k):
        mu = v[:, (k + 1) * j]
        t = np.pi * a[j] * x
        cons.extend([cp.sum(mu) == 1, t @ mu == 8, mu[0] >= p[j]])
        if int(os.getenv("FRAME", "1")):
            s = np.r_[
                np.geomspace(0.01, 0.5, 6), np.arange(0.6, 8.0, 0.22), np.arange(8.0, 18.0, 0.55)
            ]
            F = (1 - hyp0f1(8, -np.outer(s, t))) / s[:, None]
            cons.append(F @ mu <= -np.expm1(-s) / s)
        for i in range(j):
            L = np.pi * (a[j] - a[i]) * x
            eta = np.exp(-L / 2)
            cell = v[:, k * j + i]
            if i == 0:
                eta = eta * root * np.sqrt(p[j])
            else:
                eta /= np.sqrt(p[i] / p[j])
            dif.append(eta @ cell - 1)
            lo, hi = np.ones_like(L), 1 - L / 8
            for z in range(1, lagorder + 1):
                f = (hi * eta) @ cell
                cons += [f >= 0, f <= 1]
                lo, hi = hi, ((2 * z + 8 - L) * hi - z * lo) / (z + 8)
    prob = cp.Problem(cp.Minimize(cp.norm(cp.hstack(dif), "inf")), cons)
    print(name, len(x), rho, a, p, lagorder, flush=True)
    opt = dict(tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-9, max_iter=150, max_threads=1)
    val = prob.solve(solver="CLARABEL", verbose=bool(int(os.getenv("VERBOSE", "0"))), **opt)
    print(name, prob.status, val, "time", time.time() - t0, flush=True)
    if val is not None and np.isfinite(val):
        print("max violation", max(np.max(q.violation()) for q in cons))
        print("diagonal", v.value[0, :: k + 1])
        print("differences", np.round([q.value for q in dif], 9))
        save = os.getenv("SAVE")
        if save:
            np.savez(save + name, x=x, a=a, p=p, F=v.value, s=root)


if __name__ == "__main__":
    for name in sys.argv[1:]:
        fit(name)
