"""Reproduce the published proposal list, or search for a new one with SciPy.

Search outputs are conjectural. Both exact checks should be run on any result.
"""

import json, argparse
from pathlib import Path
import numpy as np
from table import rows

here = Path(__file__).resolve().parent
cases = {s[0]: tuple(map(int, s[1:])) for s in map(str.split, rows)}


def encode(name, Z):
    n, r, a, ch, p, start, b, deg, target = cases[name]
    scale = 10 ** (13 if name.startswith("r") else 12)
    return dict(
        n=n,
        r=r,
        a=a,
        chi=ch,
        split=p,
        start=start,
        roots=b,
        both=0,
        Z=[[round(float(x) * scale) for x in v] for v in Z],
    )


def replay():
    with np.load(here / "trials.npz") as data:
        for name in cases:
            if encode(name, data[name]) != json.loads((here / (name + ".json")).read_text()):
                raise ValueError(name)
    print("All", len(cases), "rounded proposals match the published data.")


def lag(n, d, s):
    A = [np.ones(len(s)), 1 - s / (n / 2)]
    for j in range(1, d):
        A.append(((2 * j + n / 2 - s) * A[-1] - j * A[-2]) / (j + n / 2))
    return np.stack(A, axis=-1)


def peaks(x, fun):
    e = fun(x)
    pk = np.flatnonzero((e[1:-1] >= e[:-2]) & (e[1:-1] >= e[2:])) + 1
    if not len(pk):
        return x[[e.argmax()]], e[[e.argmax()]]
    y = x[pk]
    step = abs(x[pk + 1] - x[pk])
    for _ in range(6):
        lo, mid, hi = fun(np.r_[y - step, y, y + step]).reshape(3, -1)
        y += step * np.clip(0.5 * (lo - hi) / np.minimum(lo + hi - 2 * mid, -1.0e-60), -1.0, 1.0)
        step *= 0.15
    vals = np.r_[x[[e.argmax()]], y]
    return vals, fun(vals)


def solve(name, margin, steps, degree):
    from scipy.optimize import linprog
    from scipy.sparse import block_diag, csr_matrix, vstack

    n, r, a, ch, p, start, b, d, target = cases[name]
    if degree:
        d = degree
    if not margin:
        margin = 2e-6 if not ch else 1.5e-4
    sig = (-1.0) ** np.arange(d + 1)
    limit = 4 * d + 115
    h = 1 if not p else (4 if p == 2 else 3 ** (abs(ch) - 1))
    v = int(bool(p))
    weights = [(2, np.array([1.0, -1.0]) / 2 ** ((n + r) // 2), a)]
    if ch:
        T = np.array([0.0, -1.0, 1.0]) if abs(ch) == 2 else np.array([-2.0, 1.0, 1.0])
        for i in range(3):
            weights.append((3, np.roll(T, i) * np.sign(ch) / 3 ** (8 + abs(ch) // 2), 3 * (i == 0)))
    q = 1 + v + len(weights)

    def pos(t):
        # t=norm in M. Negative input denotes the extra cosets of H.
        m = np.rint(t / 2).astype(int)
        main = (t >= 0)[:, None]
        t = abs(t)
        B = lag(n, d, 3 * t)
        out = [(main.astype(float) - 1 / h) * B, B / h] if p else [B]
        for ell, c, a0 in weights:
            u = ell**2 * t * 3
            M = np.zeros_like(B)
            ok = u <= 3000
            M[ok] = lag(n, d, u[ok]) * np.exp(-0.5 * (u[ok] - 3 * t[ok]))[:, None]
            out.append(
                M * (1 if p == ell else main) - main * c[m % ell, None] * B * (h if p == ell else 1)
            )
        return np.hstack(out)

    def freq(x):
        return lag(n, d, x) * sig

    def normalize(A):
        return A / np.max(abs(A), axis=1)[:, None]

    X = [
        np.unique(np.r_[np.linspace(0, np.sqrt(limit), d * 6) ** 2, np.geomspace(limit, 5000, 68)])
        for _ in range(q)
    ]
    Y = np.linspace(0, np.sqrt(limit), d * 70) ** 2
    pts = np.arange(4, 901 if p else 1001, 2)
    if p:
        pts = np.r_[pts, -np.arange(abs(start) / 3.0, 901, 2 / 3 if start < 0 else 2)]
    P = normalize(pos(pts))
    T = normalize(lag(n, d, np.geomspace(2900, 4700, 15)))

    def constraints():
        blocks = []
        for i, x in enumerate(X):
            W = normalize(-freq(x))
            if i > v:
                W = np.vstack((W, T))
            blocks.append(csr_matrix(W))
        return vstack((csr_matrix(P), block_diag(blocks)), format="csc")

    cost = pos(np.array([0.0]))[0] + b * np.exp(-3) * pos(np.array([2.0]))[0]
    cost *= (3 / (2 * np.pi)) ** (n / 2)
    e = np.hstack(
        ([np.zeros(d + 1)] if p else [])
        + [sig]
        + [sig * gain * (h if p == ell else 1) / ell**n for ell, _, gain in weights]
    )
    for j in range(steps):
        A = constraints()
        # The threshold option is passed by SciPy to HiGHS.
        sol = linprog(
            cost,
            A_ub=A * 256,
            b_ub=np.full(A.shape[0], -margin * 256),
            A_eq=e[None, :],
            b_eq=[1.0],
            bounds=(None, None),
            method="highs-ipm",
            options=dict(
                small_matrix_value=1.0e-12,
                primal_feasibility_tolerance=1.0e-10,
                dual_feasibility_tolerance=1.0e-10,
                ipm_optimality_tolerance=1.0e-11,
            ),
        )
        if not sol.success:
            raise ValueError(sol.message)
        Z = sol.x.reshape((q, d + 1))
        add = 0
        errors = []
        for i, t in enumerate(Z):

            def fn(x):
                B = freq(x)
                return -(B @ t) / np.max(abs(B), axis=1)

            pts, err = peaks(Y, fn)
            new = pts[(err >= -margin * 0.5) & (pts >= 0)]
            add += len(new)
            X[i] = np.unique(np.r_[X[i], new])
            errors.append(err.max())
        print(
            j,
            "estimate",
            1 / sol.fun**2,
            "target",
            target,
            "error",
            max(errors),
            "cuts",
            add,
            flush=True,
        )
        if not add:
            break
    return Z


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--case", choices=cases)
    ap.add_argument("--degree", type=int)
    ap.add_argument("--steps", type=int, default=16)
    ap.add_argument("--margin", type=float)
    ap.add_argument("--output", type=Path, default=Path("proposal.json"))
    opt = ap.parse_args()
    if not opt.case:
        replay()
    else:
        z = solve(opt.case, opt.margin, opt.steps, opt.degree)
        opt.output.write_text(json.dumps(encode(opt.case, z), indent=1) + "\n")
