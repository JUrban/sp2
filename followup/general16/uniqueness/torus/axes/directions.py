"""Numerical LP with one oriented midpoint for every contact. See plan.md."""

import argparse
from time import perf_counter
import numpy as np
from scipy.optimize import linprog


def G(x, d, dim=16):
    x = np.asarray(x)
    g = [np.ones_like(x), x]
    for k in range(1, d):
        g.append(((2 * k + dim - 2) * x * g[-1] - k * g[-2]) / (k + dim - 2))
    return np.stack(g[: d + 1], axis=-1)


def lag(x, d, dim=16):
    x = np.asarray(x)
    v = dim / 2
    p = [np.ones_like(x), 1 - x / v]
    for k in range(1, d):
        p.append(((2 * k + v - x) * p[-1] - k * p[-2]) / (k + v))
    return np.stack(p[: d + 1], axis=-1)


def seq(a, b, n):
    return np.linspace(a, b, n + 1)


def scale(m):
    return m / np.max(abs(m), axis=1)[:, None]


def grids(d, l, a, mult):
    # x=2*a*|x|^2, or 2*pi^2/a*|h|^2
    top = 5 * d + 60
    n = max(3 * d, 48) * mult
    f = seq(0, top, n)
    g = seq(-1, 0.5, max(64, 5 * d) * mult)
    ct = seq(0, 1, (0 if l == 0 else max(4, l)) * mult)
    s = seq(0, 1, n)
    # variable radial lower edge
    x0 = 4 * a * (1 + ct[:, None])
    x = (1 - s) * x0 + top * s
    return f, g, x, ct


def spectral(d, l, f):
    u = -scale(lag(f, d)) * (-1.0) ** np.arange(d + 1)
    return np.kron(np.eye(l // 2 + 1), u)


def distinct(d, l, x, ct):
    g = G(ct, l)[:, ::2]
    h = lag(x, d)
    return scale(np.einsum("ij,ikm->ikjm", g, h).reshape((x.size, -1)))


def shared(d, l, a, q, g):
    x = 4 * a * (1 - g)
    h = lag(x, d) * np.exp(-0.5 * x[:, None])
    u = G(g, l)[:, ::2]
    return scale(
        np.column_stack((np.einsum("ij,ik->ijk", u, h).reshape((len(g), -1)), G(g, q)))
    )


def base(d, l, a, q, mult):
    f, g, x, ct = grids(d, l, a, mult)
    gg = np.vstack((spectral(d, l, f), distinct(d, l, x, ct)))
    return np.vstack((np.pad(gg, ((0, 0), (0, q + 1))), shared(d, l, a, q, g)))


def cuts(d, l, a, q, mult, v):
    # use a denser grid, return a selection of violated rows
    f, g, x, ct = grids(d, l, a, mult)
    rows = []
    top = 0

    def add(mat, sol=v):
        nonlocal top
        r = mat @ sol
        top = max(top, r.max())
        idx = np.where(r > max(1e-10, 1e-4 * r.max()))[0]
        if len(idx):
            rows.append(
                np.pad(
                    mat[idx[np.argsort(-r[idx])[: max(6, len(v) // 3)]]],
                    ((0, 0), (0, len(v) - len(sol))),
                )
            )

    add(spectral(d, l, f), v[: -q - 1])
    add(shared(d, l, a, q, g))
    # avoid dense arrays for the angular scan
    uv = v[: -q - 1].reshape(l // 2 + 1, d + 1)
    angular = G(ct, l)[:, ::2]
    keep = []
    for i0 in range(0, len(ct), 16):
        ind = slice(i0, i0 + 16)
        p = lag(x[ind], d)
        score = np.einsum("ijk,ik->ij", p, angular[ind] @ uv) / abs(p).max(axis=-1)
        top = max(top, score.max())
        i, j = np.where(score > max(1e-10, score.max() * 1e-4))
        idx = np.argsort(-score[i, j])[: max(6, len(v) // 3)]
        keep.extend(zip(score[i, j][idx], i[idx] + i0, j[idx]))
    if keep:
        keep.sort(reverse=True)
        _, i, j = map(np.array, zip(*keep[: max(12, len(v) // 2)]))
        add(distinct(d, l, x[i, j, None], ct[i]), v[: -q - 1])
    return np.vstack(rows) if rows else None, top


def run(
    d=15, l=4, a=6.0, q=16, rat=1.0, steps=5, mult=1, save="", verbose=False, pure=False
):
    beg = perf_counter()
    n = (l // 2 + 1) * (d + 1)
    c = np.r_[np.full(n, 0.5), np.ones(q + 1)]
    b = np.zeros_like(c)
    b[: d + 1] = (rat / 64) * (np.pi / a) ** 8 * (-1.0) ** np.arange(d + 1)
    b[n] = 1.0
    mat = base(d, l, a, q, mult)
    # use variables in units 10^4
    for i in range(steps):
        sol = linprog(
            c,
            mat,
            np.zeros(len(mat)),
            [10000 * b],
            [1.0],
            bounds=[(None, None)] * n
            + [(0.0, 0.0 if pure else None)]
            + [(0.0, None)] * q,
            method="highs-ds",
            options={
                "dual_feasibility_tolerance": 2e-9,
                "primal_feasibility_tolerance": 2e-9,
                "threads": 1,
            },
        )
        if not sol.success:
            print("failed", d, l, a, q, rat, i, sol.message, flush=True)
            return
        v = sol.x
        more, err = cuts(d, l, a, q, mult * 2 ** min(5, i + 1), v)
        if verbose:
            print(
                "step", i, len(mat), round(sol.fun * 1e4, 5), err, v.max(), flush=True
            )
        if more is None or err < 2e-9 or i == steps - 1:
            break
        # retain old cuts to avoid oscillations

        mat = np.vstack([mat, more])
    print(
        "grid",
        d,
        l,
        a,
        q,
        rat,
        i,
        len(mat),
        "obj %.6f dc %.6f max %.4g resid %.2g sec %.2f"
        % (sol.fun * 1e4, 1 - 1e4 * v[n], abs(v).max(), err, perf_counter() - beg),
        flush=True,
    )
    if save:
        np.savez(save, d=d, l=l, a=a, q=q, rat=rat, v=v)
    return v


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for arg, x in dict(
        d=15, l=4, a=6.0, q=16, rat=1.0, steps=5, mult=1, save=""
    ).items():
        p.add_argument("--" + arg, type=type(x), default=x)
    p.add_argument("--verbose", action="store_true")
    p.add_argument("--pure", action="store_true")
    run(**vars(p.parse_args()))
