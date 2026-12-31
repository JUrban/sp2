from lp import g
import numpy as np
from scipy import sparse
import os, sys, time
import clarabel as cl
from pathlib import Path

C = 8000.0


def matrix(v, r, c, sh):
    return sparse.csc_matrix((np.broadcast_to(v, len(r)), (r, c)), shape=sh)


def vec(r, n):
    return matrix(np.ones(len(r)), np.arange(len(r)), r, (len(r), n))


def tri(i, j):
    return j * (j + 1) // 2 + i


def base(H, d=16, grid=121, pow=4, angles=None):
    p = (1 - H / 2) ** pow
    n = len(p)
    m = n * (n + 1) // 2
    i, j = np.triu_indices(n)
    tmax = (4 + H[i] + H[j]) / (2 * np.sqrt((4 + H[i]) * (4 + H[j])))
    t = np.concatenate(
        [
            np.linspace(-1, tmax, grid),
            np.maximum(
                -1,
                np.minimum(
                    tmax,
                    np.array(
                        [
                            -0.8,
                            -0.6,
                            -0.5,
                            -0.4,
                            -1 / 3,
                            -0.25,
                            -0.2,
                            0.0,
                            0.125,
                            0.25,
                            1 / 3,
                            0.4,
                            0.45,
                            0.5,
                            0.525,
                            0.55,
                        ]
                    )[:, None],
                ),
            ),
        ]
    )
    if angles is not None:
        t = np.minimum(angles[:, None], tmax[None, :])
    t = t.T.ravel()
    i = np.repeat(i, len(t) // m)
    j = np.repeat(j, len(t) // m)
    k = np.r_[
        True, (np.diff(t) > 1e-13) | (i[1:] != i[:-1]) | (j[1:] != j[:-1]) | (np.diff(t) < -1e-13)
    ]
    t = t[k]
    i = i[k]
    j = j[k]
    a = np.where(i == j, 1.0, np.sqrt(2.0))
    b = np.where(i == j, 1.0, 2.0)
    s = n + len(t)
    k = np.arange(n, s)
    B = np.arange(n)
    diag = matrix(p, tri(B, B), B, (m, s))
    Z = matrix(a, tri(i, j), k, (m, s))
    Y = matrix(a * a, i, k, (n, s))
    L = vec(B, s)

    def row(J):
        q = matrix(J * b / 2, i, k, (n, s)) + matrix(J * b / 2, j, k, (n, s))
        return q

    def left(L, R):
        return matrix(L * b / 2, i, k, (n, s)) + matrix(R * b / 2, j, k, (n, s))

    G = g(t, d)
    mm = diag + C * Z
    ms = [mm]
    for q in G.T:
        ms.append(diag + C * Z.multiply(np.r_[np.zeros(n), q]))
    cost = np.r_[p / C, b]
    psd = [
        A / q
        for A, q in zip(ms, [C] + [max(1, C / np.sqrt(15.0) ** (1.0 + l * 0.6)) for l in range(d)])
    ]
    return locals()


def solve(data, extra, verbose=False):
    st = time.time()
    n = data["n"]
    s = data["s"]
    c = data["cost"]
    comp = [sparse.csc_matrix(np.r_[np.ones(n), np.zeros(s - n)][None, :])]
    comp.extend(extra)
    comp.extend([-A for A in data["psd"]])
    dual = sparse.vstack(comp).tocsc()
    dual.eliminate_zeros()
    q = dual.shape[0]
    lin = q - 1 - sum(A.shape[0] for A in data["psd"])
    # min y[0] s.t. unit*y0+nonnegative linear and PSD multipliers >= cost
    A = sparse.vstack([-dual.T, -sparse.eye(q, format="csc")[1:]])
    b = np.r_[-c, np.zeros(q - 1)]
    cones = [cl.NonnegativeConeT(s + lin)] + [cl.PSDTriangleConeT(n) for _ in data["psd"]]
    par = cl.DefaultSettings()
    par.verbose = verbose
    par.max_threads = 1
    par.tol_gap_abs = par.tol_gap_rel = par.tol_feas = float(os.getenv("TOL", 1.0e-8))
    par.max_iter = 200
    par.max_step_fraction = 0.99
    par.static_regularization_constant = 1.0e-9
    par.chordal_decomposition_enable = False
    solver = cl.DefaultSolver(
        sparse.csc_matrix((q, q)), np.r_[1.0, np.zeros(q - 1)], A.tocsc(), b, cones, par
    )
    res = solver.solve()
    z = np.array(res.z[:s])
    print(
        "result",
        res.status,
        round(C * res.obj_val, 4),
        round(C * res.obj_val_dual, 4),
        n,
        s,
        lin,
        res.iterations,
        round(time.time() - st, 2),
        flush=True,
    )
    print("H", data["H"], "fractions", z[:n].round(5), flush=True)
    return z, res


def extra(data, opts):
    H, p, i, j, n, s, k, t, left, L = [
        data[z] for z in ("H", "p", "i", "j", "n", "s", "k", "t", "left", "L")
    ]
    a = []

    def count(r, b):
        return left(r[j], r[i]) + sparse.diags((p * r - b) / C) @ L

    if "a" in opts:
        for h, b in [(0.125, 7040), (0.15, 7045), (0.2, 7070)]:
            a.append(count(np.maximum(0.0, 1 - H / h) / p, b))
    if "b" in opts:
        for h, b in [(4 / 15, 7070), (0.3, 7090), (1 / 3, 7170)]:
            a.append(count(np.maximum(0.0, 1 - H / h) / p, b))
    if "c" in opts:
        for k, r in enumerate(H):
            if r > 0.75:
                break
            # optimistic point totals if all sites are pushed to this radius
            a.append(count((H <= r) / p, 7000 * np.exp(1.72 * r)))
    if "d" in opts:
        for sign in [1, -1]:
            for h, b in [(1 / 3, 576)]:
                r = np.maximum(0.0, 1 - H / h) / p
                j0 = sign * t >= 0.5
                a.append(left(j0 * r[j], j0 * r[i]) - b / C * L)
    if "e" in opts:
        for sign in [1, -1]:
            for h, b in [
                (0.26666666666666666, 1),
                (0.3333333333333333, 1.023),
                (0.4, 1.06),
                (0.5, 1.493),
            ]:
                r = np.maximum(0.0, 1 - H / h) / p
                j0 = np.maximum(2 * np.maximum(sign * t, 0.0) ** 2 - 1, 0.0)
                a.append(
                    left(j0 * r[j], j0 * r[i]) + sparse.diags(((sign == 1) * r * p - b) / C) @ L
                )
    return a


if __name__ == "__main__":
    H = np.array([float(z) for z in os.getenv("H", "0,.05,.1,.15,.2,.3,.4,.5,.7,1").split(",")])
    data = base(H, int(os.getenv("DEG", 16)), int(os.getenv("GRID", 101)))
    for opts in sys.argv[1:]:
        print("Starting", opts, flush=True)
        s, q = solve(data, extra(data, opts), bool(os.getenv("VERBOSE")))
        if os.getenv("SAVE"):
            np.savez(
                os.getenv("SAVE") + opts,
                s=s,
                x=q.x,
                **{v: data[v] for v in ["i", "j", "t", "H", "p"]},
            )
