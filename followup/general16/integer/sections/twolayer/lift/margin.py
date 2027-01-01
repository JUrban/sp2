"""Maximize simultaneous margins on the forced twelve-point face."""

from critical import setup, samples, axis, linprog, sys, os, np
from tor import grid


def run(R, n, mode=0, steps=100, wd="test", level=4):
    C, q, a, b, row, E, F, A, bounds, labs = setup(R, level)
    X = samples(n)[::-1] if n > 0 else grid(-n)
    L, q1, C1, I = axis(X)
    assert C == C1
    gap = np.minimum(((1 - X * X / 4) * 0.25).sum(axis=1), (X * X / 4).sum(axis=1))[I % len(X)]
    N = len(a)
    E = np.column_stack([E, np.zeros(len(E))])
    s = np.ones(len(A))
    if mode == 1:
        s[:56] = 0.0
    if mode == 2:
        s[56:] = 0.0
    if mode == 3:
        s[:] = 0.0
    if mode == 4:
        s[56:] = 0.1
    A = np.column_stack([-A, s])
    bounds.append((None, 1.0))
    for k in range(steps):
        sol = linprog(
            np.r_[np.zeros(N), -1.0],
            A,
            np.zeros(len(A)),
            E,
            F,
            bounds=bounds,
            method="highs-ds",
            options={"primal_feasibility_tolerance": 1.0e-9, "dual_feasibility_tolerance": 1.0e-9},
        )
        if not sol.success:
            print(sol.message)
            return
        M = np.zeros((len(C), len(C)))
        M[a, b] = sol.x[:-1]
        M = 0.5 * (M + M.T)
        Z = L @ M @ L.T
        factor = 1.0 if mode != 4 else 0.1
        Z += sol.fun * factor * (gap[:, None] + gap[None, :])
        print(k, -sol.fun, np.min(Z), "nz", (abs(M) > 1.0e-9).sum(), flush=True)
        np.savez(wd, M=M, X=X, x=sol.x, a=a, b=b)
        if np.min(Z) >= -1.0e-8:
            break
        ix = np.argsort(Z.min(axis=1))[:40]
        iy = np.argmin(Z[ix], axis=1)
        ix = ix[Z[ix, iy] < -1.0e-8]
        iy = iy[: len(ix)]
        A = np.vstack([A, np.column_stack([-row(L[ix], L[iy]), factor * (gap[ix] + gap[iy])])])
    print(
        "active price",
        [
            (int(i), round(float(sol.ineqlin.marginals[i]), 4))
            for i in np.flatnonzero(sol.ineqlin.marginals < -1.0e-8)[:25]
        ],
    )
    return sol


if __name__ == "__main__":
    run(*map(int, sys.argv[1:]), wd=os.getenv("WD", "test"))
