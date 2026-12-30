"""Optional numerical discovery of mixed certificates. See README for the exact checks.

The matrix of unknowns is g[k,i] = binom(n,k) * c[k,i]. Signs are sampled
after division by a positive maximum row entry. Start with a moving grid,
then estimate negative minima from eigenvalues of multiplication by x modulo
each derivative. Iterate small LPs using local coordinates for the coefficients.
The last round penalizes changing coefficients much more than objective value.
Nothing here certifies an inequality. Check the final text file with verify.py.
"""

import argparse
import warnings
from math import comb

import numpy as np
from scipy.optimize import OptimizeWarning, linprog
from scipy.signal import find_peaks
from scipy.special import eval_genlaguerre

warnings.filterwarnings(
    "ignore", message="Unrecognized options detected.*", category=OptimizeWarning
)


def prep(D0, d=2, K=4, h=0.18, eps=1e-8, fn="o", extra=0, steps=7):
    hmin = np.r_[4 - np.arange(K), np.zeros(17 - d)].clip(0)
    n = 16 - d
    D = D0 + 1

    def H(k, l):
        return sum((-1) ** i * comb(l, i) * comb(n - l, k - i) for i in range(k + 1))

    coef = np.r_[
        -np.eye(K),
        np.array([[H(k, l) / comb(n, k) for k in range(K)] for l in range(n + 1)]) * 2 ** (d / 2),
    ]
    sign = np.ones((len(coef), D))
    sign[K:] = (-1) ** np.arange(D)

    def row(y):
        x = np.pi * y[..., None] ** 2
        a = eval_genlaguerre(np.arange(D), d / 2 - 1, x)
        return a / abs(a).max(axis=-1, keepdims=True)

    opt = np.zeros((K, D))
    opt[0] = row(np.array(0.0)) * 32
    eq = (coef[K, :, None] * sign[K, None, :] * row(np.array(0.0))).reshape(1, -1)
    rng = 1.5 * np.sqrt(D) + 2
    pts = [
        list(
            np.r_[
                np.sqrt(a) + np.arange(0, rng, h),
                np.sqrt(np.arange(a, 16)),
                rng * 1.5,
                rng * 3,
                rng * 10,
                1000,
            ]
        )
        for a in hmin
    ]
    grids = np.array(
        sorted(
            set(
                np.r_[
                    np.arange(0, rng, 0.003),
                    np.sqrt(np.arange(int(rng**2) + 1)),
                    np.geomspace(rng, 1000, num=300),
                ]
            )
        )
    )
    bgr = row(grids)
    for it in range(steps):
        pts = [np.unique(q) for q in pts]
        inds = np.repeat(np.arange(len(pts)), list(map(len, pts)))
        z = sign[inds] * row(np.concatenate(pts))
        L = (coef[inds, :, None] * z[:, None, :]).reshape(len(z), -1)
        norm0 = np.array([50, 10, 1, 1] + [1] * (K - 4))[:K]
        scale0 = np.repeat(norm0, D)
        div = 20000
        o = linprog(
            (opt.ravel() / scale0) * 20,
            A_ub=-L / scale0[None, :],
            b_ub=np.full(len(z), -eps * div),
            A_eq=eq / scale0[None, :],
            b_eq=[div],
            bounds=[(None, None)] * len(scale0),
            method="highs-ipm",
            options={
                "threads": 1,
                "ipm_optimality_tolerance": 1e-12,
                "primal_feasibility_tolerance": 5e-9,
                "dual_feasibility_tolerance": 5e-9,
            },
        )
        if not o.success:
            print(it, o.message, flush=True)
            return
        g = (o.x / scale0 / div).reshape(K, -1)
        A = (coef @ g) * sign
        bad = 0
        worst = 0
        # Sample normalized rows and add derivative roots in two dimensions.
        for i, r in enumerate(A):
            p = pts[i]
            val = bgr @ r
            val[grids**2 < hmin[i] - 1e-12] = np.inf
            iv = find_peaks(-val)[0]
            cand = list(grids[iv[val[iv] < max(2e-6, 10 * eps)]])
            roots = (
                np.polynomial.laguerre.lagroots(np.polynomial.laguerre.lagder(r)) if d == 2 else []
            )
            cand += [
                np.sqrt(f.real / np.pi)
                for f in roots
                if abs(f.imag) < 1e-9 and f.real >= np.pi * hmin[i]
            ]
            if not cand:
                continue
            u = np.array(cand)
            vals = row(u) @ r
            cand = u[vals < 0.95 * eps]
            worst = min(worst, vals.min())
            bad += len(cand)
            if len(cand):
                pts[i] = np.r_[p, cand]
        print(it, len(inds), f"{np.sum(g * opt):.14g}", bad, "%8.2g" % worst, flush=True)
        np.savez(fn, coef=g, weights=A, n=n, d=d, degree=D0, eps=eps)
        if bad == 0:
            break
        if it % 3 == 2:
            mask = L @ g.ravel() < max(2e-7, 10 * eps)
            for i, p in enumerate(pts):
                prevlen = (inds == i).sum()
                pts[i] = np.r_[
                    p[:prevlen][mask[inds == i]],
                    p[prevlen:],
                    np.sqrt(hmin[i]),
                    1000,
                    np.arange(np.sqrt(hmin[i]), rng, 0.27),
                ]


def matrices(d, K, D):
    cutoff = np.r_[4 - np.arange(K), np.zeros(17 - d)].clip(0)
    n = 16 - d

    def H(k, l):
        return sum((-1) ** i * comb(l, i) * comb(n - l, k - i) for i in range(k + 1))

    coef = np.r_[
        -np.eye(K),
        np.array([[H(k, l) / comb(n, k) for k in range(K)] for l in range(n + 1)]) * 2 ** (d / 2),
    ]
    sign = np.ones((len(coef), D))
    sign[K:] = (-1) ** np.arange(D)
    return cutoff, coef, sign


def row(d, D, x):
    r = eval_genlaguerre(np.arange(D), d / 2 - 1, np.asarray(x)[..., None])
    return r / abs(r).max(axis=-1, keepdims=True)


def minima(d, r, cut):
    # eigenvalues of multiplication by x mod derivative polynomial in L_j^alpha
    alp = d / 2 - 1
    der = -np.cumsum(r[::-1])[::-1][1:]
    while len(der) and abs(der[-1]) < 1e-50:
        der = der[:-1]
    l = len(der) - 1
    roots = []
    if l > 0:
        i = np.arange(l, dtype=float)
        a = np.diag(2 * i + 1 + alp) - np.diag(i[1:] + alp, 1) - np.diag(i[1:], -1)
        a[:, -1] += l * der[:-1] / der[-1]
        roots = np.linalg.eigvals(a)
    return [cut * np.pi, 1e6] + [
        z.real for z in roots if abs(z.imag) < 1e-6 and z.real >= np.pi * cut
    ]


def reduce_ratio(
    g,
    d,
    out,
    eps=1e-11,
    steps=40,
):
    K, D = g.shape
    cut, H, sign = matrices(d, K, D)
    base = row(d, D, [0])[0]
    cost = np.zeros_like(g)
    cost[0] = base * 32
    equality = H[K, :, None] * sign[K, None, :] * base[None, :]
    pts = [list(np.r_[np.sqrt(a * np.pi) + np.arange(0, np.sqrt(D) * 2.3, 0.44)] ** 2) for a in cut]
    for it in range(steps):
        C = (H @ g) * sign
        bad = 0
        worst = 0
        for i, r in enumerate(C):
            a = minima(d, r, cut[i])
            x = row(d, D, a)
            vals = x @ r
            v = vals.min()
            worst = min(worst, v)
            bad += (vals < eps * 0.75).sum()
            pts[i].extend(a)
        ratio = (g * cost).sum() / (g * equality).sum()
        print(it, "%.15g" % ratio, bad, "%.4g" % worst, flush=True)
        if bad == 0:
            store(g, d, out)
            return
        inds = np.repeat(np.arange(len(pts)), list(map(len, pts)))
        z = sign[inds] * row(d, D, np.concatenate(pts))
        L = (H[inds, :, None] * z[:, None, :]).reshape(len(z), -1)
        mult = 1 / max(abs(worst), eps)
        # min absolute perturbation projected to objective
        rhs = (L @ g.ravel() - eps) * mult
        rmax = max(1e-5, abs(worst) * 200) * mult
        scale = abs(L).max(axis=1)
        for rm in [rmax, 1e-2 * mult, max(1, rmax) * 1e3]:
            # bound max change as well
            mask = rhs < rm * D * K * scale
            scaling = np.repeat(np.r_[50, 10, np.ones(K - 2)], D)
            o = linprog(
                cost.ravel() / scaling,
                A_ub=-L[mask] / scaling,
                b_ub=rhs[mask],
                A_eq=equality.reshape(1, -1) / scaling,
                b_eq=[0],
                bounds=[(-rm, rm)] * g.size,
                method="highs-ds",
                options={
                    "threads": 1,
                    "primal_feasibility_tolerance": 5e-8,
                    "dual_feasibility_tolerance": 5e-8,
                },
            )
            if o.success:
                break
        if not o.success:
            print(o.message)
            return
        g = g + (o.x / scaling / mult).reshape(g.shape)
        if it % 3 == 2:
            vv = L @ g.ravel()
            for i, a in enumerate(pts):
                active = np.array(a)[vv[inds == i] < max(1e-7, 1e-2 * abs(worst))]
                pts[i] = list(
                    np.unique(
                        np.r_[
                            active,
                            (np.sqrt(cut[i] * np.pi) + np.arange(0, np.sqrt(D) * 2.35, 0.42)) ** 2,
                        ]
                    )
                )
        if it % 4 == 0 or it == steps - 1:
            store(g, d, out)


def fix(g, d, out, eps=1e-11, steps=40, tolerance=12.0):
    K, D = g.shape
    cut, H, sign = matrices(d, K, D)
    base = row(d, D, [0])[0]
    cost = np.zeros_like(g)
    cost[0] = base * 32
    equality = H[K, :, None] * sign[K, None, :] * base[None, :]
    pts = [list(np.r_[np.sqrt(a * np.pi) + np.arange(0, np.sqrt(D) * 2.3, 0.44)] ** 2) for a in cut]
    for it in range(steps):
        C = (H @ g) * sign
        bad = 0
        worst = 0
        for i, r in enumerate(C):
            a = minima(d, r, cut[i])
            x = row(d, D, a)
            vals = x @ r
            v = vals.min()
            worst = min(worst, v)
            bad += (vals < eps * 0.75).sum()
            pts[i].extend(a)
        ratio = (g * cost).sum() / (g * equality).sum()
        print(it, "%.15g" % ratio, bad, "%.4g" % worst, flush=True)
        if bad == 0:
            store(g, d, out)
            return
        inds = np.repeat(np.arange(len(pts)), list(map(len, pts)))
        z = sign[inds] * row(d, D, np.concatenate(pts))
        L = (H[inds, :, None] * z[:, None, :]).reshape(len(z), -1)
        mult = 1 / max(abs(worst), eps)
        rhs = (L @ g.ravel() - eps) * mult
        # minimize objective change plus a bound on local movements
        from scipy.sparse import csr_matrix, eye, hstack, vstack

        scale = abs(L).max(axis=1)
        mask = rhs < 1e6 * scale
        residual = L[mask]
        b = rhs[mask]
        scaling = np.repeat(np.r_[2.0, 1.0, np.ones(K - 2)], D)
        size = g.size
        vv = (cost - equality * ratio).ravel() / scaling
        vscale = 1.0 / max(1e-8, max(abs(vv)))
        A = vstack(
            [
                hstack([-csr_matrix(residual / scaling), np.zeros((sum(mask), 1))]),
                hstack([vstack([eye(size), -eye(size)]), -np.ones((2 * size, 1))]),
            ]
        )
        b = np.r_[b, np.zeros(2 * size)]
        o = linprog(
            np.r_[vv * vscale, tolerance],
            A_ub=A,
            b_ub=b,
            A_eq=np.r_[equality.ravel() / scaling, 0].reshape(1, -1),
            b_eq=[0],
            bounds=[(None, None)] * size + [(0, 10000)],
            method="highs-ds",
            options={
                "threads": 1,
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not o.success:
            print(o.message)
            return
        g = g + (o.x[:-1] / scaling / mult).reshape(g.shape)
        if it % 3 == 2:
            vv = L @ g.ravel()
            for i, a in enumerate(pts):
                active = np.array(a)[vv[inds == i] < max(1e-7, 1e-2 * abs(worst))]
                pts[i] = list(
                    np.unique(
                        np.r_[
                            active,
                            (np.sqrt(cut[i] * np.pi) + np.arange(0, np.sqrt(D) * 2.35, 0.42)) ** 2,
                        ]
                    )
                )
        if it % 4 == 0 or it == steps - 1:
            store(g, d, out)


def store(g, d, out):
    np.savez(out, coef=g, d=d)
    with open(out + ".txt", "w") as f:
        print(d, file=f)
        for k, r in enumerate(g):
            print(*(round(x * 1e21 / comb(16 - d, k)) for x in r), file=f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=["grid", "reduce", "repair"])
    parser.add_argument("output", help="basename without extension")
    parser.add_argument("--start", help="input basename without .npz for reduce and repair")
    parser.add_argument("--d", type=int, default=3)
    parser.add_argument("--degree", type=int, default=27)
    parser.add_argument("--rows", type=int)
    parser.add_argument("--steps", type=int)
    parser.add_argument("--eps", type=float)
    parser.add_argument("--penalty", type=float, default=12.0)
    args = parser.parse_args()
    if args.method == "grid":
        assert 1 <= args.d <= 13 and args.degree >= 3 and args.degree % 2
        k = args.rows or (4 if args.d == 2 else 17 - args.d)
        assert 4 <= k <= 17 - args.d
        prep(args.degree, args.d, k, eps=args.eps or 1e-10, fn=args.output, steps=args.steps or 7)
    else:
        if not args.start:
            parser.error("--start is needed")
        data = np.load(args.start + ".npz")
        f = reduce_ratio if args.method == "reduce" else fix
        f(
            data["coef"],
            int(data["d"]),
            args.output,
            args.eps or 1e-11,
            args.steps or 20,
            **({"tolerance": args.penalty} if args.method == "repair" else {}),
        )
