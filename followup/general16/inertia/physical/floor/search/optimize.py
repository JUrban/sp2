"""Sampled LP that produced the seed. Numerical only."""

from pathlib import Path
import sys
import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[2] / "thick/pair/search"))
from search import K, nodes, Va, Vb, Q as sites, rho

from scipy.special import roots_legendre
from scipy.linalg import svd
from scipy.optimize import linprog
from time import time


def solve(
    n=73,
    step=0.005,
    limit=2.6,
    outer=3.75,
    delta=0.003,
    slack=0.016,
    qs=None,
    contact=6998,
    cub=True,
    power=None,
    record=None,
    relation=0,
    offset=0.0001,
    kgap=2.0,
    verbose=False,
    zstep=None,
    ystep=None,
    spectral=None,
    cuts=None,
    extend=None,
):
    if qs is None:
        qs = sites
    tic = time()
    x, w = nodes(n)
    u = Va**0.5 * np.sqrt(w)
    v = Vb**0.5 * np.sqrt(w)
    M = K(x, x) * np.outer(u, v)
    za = np.arange(1.0, limit + 0.00001, step) if ystep is None else ystep
    zb = np.arange(1.0 + step, limit + 0.00001, step) if zstep is None else zstep
    e = np.r_[np.arange(1.0, 1.18, 0.5 * delta), np.arange(1.18, outer, delta)]
    # scale factor main spectrum
    t = np.r_[np.sqrt(qs / 9.5), zb] if spectral is None else spectral
    a = 2.0e4 * za**10
    b = rho * 1.0e7 * t**10
    ka = len(a)
    kb = len(b)
    D = np.block(
        [
            [np.eye(n), M, np.zeros((n, ka)), K(x, t) * np.outer(u, b), u[:, None] * offset],
            [M, np.eye(n), K(x, za) * np.outer(v, a), np.zeros((n, kb + 1))],
        ]
    )
    j = np.r_[-u * rho, -v]

    def physical(e):
        return np.c_[
            np.zeros((len(e), n)),
            K(e, x) * v / rho,
            np.zeros((len(e), ka)),
            K(e, t) * b / rho,
            np.full(len(e), offset / rho),
        ]

    def spectral(e):
        return np.c_[K(e, x) * u, np.zeros((len(e), n)), K(e, za) * a, np.zeros((len(e), kb + 1))]

    T = np.r_[physical(e), spectral(e)]
    shift = np.full(len(T), 1 - slack)
    norms = np.r_[np.full(2 * n, 1e4), np.ones(ka + kb + 1)]
    D *= norms
    U, s, V = svd(D, full_matrices=False)
    h = U.T @ j / s
    print(
        "cond %.3g" % (s[0] / s[-1]), "sizes", len(e), ka, kb, "elapsed", time() - tic, flush=True
    )

    def rule(width, kk):
        grid, wt = roots_legendre(44)
        r = 1 + (grid + 1) * (width / 8.0)
        wt *= width * Va * rho * r**7

        def taper(ss):
            y = (ss - 1) * (4.0 / width)
            if kk == "cub":
                return np.maximum(0.0, 1 - y) * (1 + 4 * y / 9 - y * y / 63)
            return np.maximum(0.0, 1 - y) ** kk

        row = (wt * taper(r)) @ physical(np.sqrt(r))
        row[2 * n : 2 * n + ka] += a * taper(za**2)
        return row, (wt @ taper(r))

    rr = [(0.125, 7040), (0.15, 7045), (0.2, 7070)]
    choices = [(h1, "cub" if cub else 1, stop) for h1, stop in rr]
    if power:
        choices.extend(power)
    extra = []
    for h1, p, n0 in choices:
        u0, f = rule(h1, p)
        extra.append((u0.copy(), f, n0))
        if relation > 0:
            u0[-1] -= offset * n0 / relation
            n0 *= rho / relation
        T = np.vstack([T, -u0 / 40])
        shift = np.r_[shift, (n0 - kgap - f) / 40]
    if cuts is not None:
        T, shift = cuts(T, shift, extra, physical, za, a, n, relation, offset)
    T *= norms
    g = T @ V.T
    shift += g @ h
    T -= g @ V
    bd = [(-2400, 2400)] * (2 * n) + [(0, 20)] * (ka + kb) + [(-50, 100)]
    bd[2 * n] = (0.0, float(contact) / a[0])
    if relation > 0:
        h0 = np.zeros_like(V[0])
        h0[2 * n] = a[0] / 6800
        h0[-1] = -offset * 6998 / 6800 / relation
        T = np.vstack([T, -h0])
        shift = np.r_[shift, 6998 * rho / relation / 6800]
    c = -np.eye(1, len(bd), len(bd) - 1).ravel()
    if extend is not None:
        c, T, shift, V, bd = extend(T, shift, V, bd, za, a, n, relation, offset)
    sol = linprog(
        c,
        A_eq=V,
        b_eq=h,
        A_ub=-T,
        b_ub=shift,
        bounds=bd,
        method="highs-ipm",
        options=dict(
            primal_feasibility_tolerance=1.0e-8,
            dual_feasibility_tolerance=1.0e-8,
            disp=verbose,
            threads=1,
            run_crossover="on",
        ),
    )
    print(sol.message, "elapsed", round(time() - tic, 3), flush=True)
    if not sol.success:
        return
    q = sol.x
    if extend is not None:
        print("auxiliary weights", q[len(norms) :].sum())
    z = q[: len(norms)] * norms
    A = z[2 * n : 2 * n + ka] * a
    B = z[2 * n + ka : -1] * b
    density = rho + offset * z[-1]
    eps = shift + T @ q
    counts = [u0 @ z + f for u0, f, _ in extra]
    print(
        "density",
        density,
        "contact",
        A[0],
        "quads",
        np.round(counts, 4),
        "n",
        sum(A > 1e-5),
        sum(B > 1e-6),
        "norm",
        np.linalg.norm(z[:n]),
        "masses",
        np.array([np.sum(B[abs(t * t * 9.5 - j) < 0.18]) for j in sites[::2]]),
        "max",
        max(abs(z[: 2 * n])),
    )
    print(
        "error",
        np.linalg.norm(V @ q - h),
        "slack",
        min(eps),
        "first",
        [
            (round(float(t[i] ** 2 * 9.5), 7), round(float(B[i]), 2))
            for i in np.flatnonzero(B > 1e-6)[:8]
        ],
        flush=True,
    )
    if record:
        np.savez(
            record,
            x=x,
            w=w,
            u=z[:n],
            v=z[n : 2 * n],
            A=A,
            B=B,
            za=za,
            t=t,
            rho=density,
            counts=counts,
            eps=eps,
            **({"auxiliary": q[len(norms) :]} if extend is not None else {}),
        )
    return density


if __name__ == "__main__":
    grid = np.load(here / "seed.npz")
    solve(
        n=75,
        slack=0.012,
        record=sys.argv[1] if len(sys.argv) > 1 else None,
        power=[(2, 4, 7150), (1.8, 4, 7100)],
        offset=0.003,
        kgap=0.6,
        relation=0.09488,
        contact=8500,
        ystep=grid["za"],
        spectral=grid["t"],
    )
