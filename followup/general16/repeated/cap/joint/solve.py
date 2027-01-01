"""Sampled dual search. Expects the integer BW support from bw.py."""

import os, time
import cvxopt as cv
import numpy as np
from model import Model, grid, bw


def unvec(n):
    k = n * (n + 1) // 2
    id = np.zeros((n, n), int)
    i, j = np.triu_indices(n)
    id[i, j] = id[j, i] = np.arange(k)
    return id


def default_grid(n):
    def lob(a, b, k):
        return a + (b - a) * 0.5 * (1 - np.cos(np.pi * np.arange(k + 1) / k))

    return grid(
        np.round(
            np.r_[
                bw,
                lob(-4, -3, n),
                -3.05505,
                -3.05,
                -3.8,
                lob(-2, -1, n),
                lob(0, 1, n),
                0.6,
                0.7,
                0.8,
                0.874,
                0.91,
                0.94,
            ],
            10,
        )
    )


def fixed(M, t, T, opt=True):
    eq, A, obj = M.entries(t, T)
    # Extra constraints on harmonics and cap multipliers
    npos = M.names["c"].start
    A = np.r_[A, -np.eye(npos, M.n + 1)]
    scales = np.ones(M.n)
    scales[:npos] = [1, 100, 10, 700, 10, 1200, 400, 5, 10, 1800]
    scales[M.names["c"]] = 0.005
    blocks = []
    for d, h in enumerate(M.sizes):
        s = M.names[d]
        a = np.full(h, 0.009 * 1.73**d)
        a[: M.B[1] + 1 + (d == 0) * M.B[3]] = 0.6 * 1.33**d
        if d < 4:
            a[-1] *= 6
        scales[s] = (a[:, None] * a[None, :])[np.triu_indices(h)]
        blocks.append(unvec(h) + s.start)
    y0 = np.zeros_like(scales)
    y0[:npos] = 0.75 * np.array(
        [
            1840 / 429 * 0.0838,
            1020 / 11,
            1120 / 39 * 0.0838,
            2720 / 3,
            0,
            20672 / 11,
            826880 / 143 * 0.0838,
            0,
            0,
            720 * (4 - (16 - 103 / 13) * 0.0838),
        ]
    )
    scales[:npos] = [0.02, 10, 0.2, 45, 1, 100, 60, 0.2, 1, 150]
    if path := os.getenv("WARM"):
        old = np.load(path)["x"][:-1]
        scales[:npos] = np.maximum(abs(old[:npos] - y0[:npos]), scales[:npos] * 0.05)
        for tag, i in enumerate(blocks):
            d = np.diag(old[i])
            sc = np.maximum(d, scales[np.diag(i)] * 0.0001) ** 0.5
            scales[M.names[tag]] = np.outer(sc, sc)[np.triu_indices(len(sc))]
        scales[M.names["c"]] = np.maximum(0.001, abs(old[M.names["c"]]))
    z = np.r_[scales, 1.0]
    for F0 in [eq, A, obj]:
        F0[..., -1] += F0[..., :-1] @ y0
        F0[..., -1] = np.where(abs(F0[..., -1]) < 2.0e-11, 0.0, F0[..., -1])
    if M.closed and (target := os.getenv("TARGET")):
        constraint = obj.copy()
        constraint[-1] -= float(target)
        eq = np.r_[eq, constraint[None, :]]
        obj *= 0
    eq *= z
    A *= z
    obj *= z
    eq /= np.linalg.norm(eq, axis=1)[:, None]
    v = np.sqrt((A * A).sum(1))
    assert min(v) > 1.0e-20
    A /= v[:, None]
    # Reduce relative scale on inequalities that only approach equality
    # because the product is close to an integer.
    A[:, -1] += float(os.getenv("NORM", "0"))
    n = len(obj) - 1
    k = len(A)
    eye = np.eye(n)
    G = np.asfortranarray(np.vstack([A[:, :n]] + [-eye[id.ravel()] for id in blocks]))
    h = np.r_[-A[:, n], np.zeros(len(G) - k)]
    if shift := float(os.getenv("SHIFT", "0")):
        q = k
        for ns in M.sizes:
            h[q : q + ns * ns : ns + 1] -= shift
            q += ns * ns
    c = -obj[:n]
    C = np.linalg.norm(c) or 1
    c /= C
    print("dims", n, eq.shape, k, M.sizes, "scaling", v.min(), v.max(), C, flush=True)
    t0 = time.perf_counter()
    cv.solvers.options["maxiters"] = int(os.getenv("IT", "60"))
    cv.solvers.options["refinement"] = int(os.getenv("REF", "1"))
    for name in ["abstol", "reltol", "feastol"]:
        cv.solvers.options[name] = float(os.getenv("TOL", "1e-8"))
    reg = float(os.getenv("REG", "0"))
    if reg:
        cv.solvers.options["kktreg"] = reg
    args = {"l": k, "s": M.sizes, "q": []}
    r = cv.solvers.conelp(
        cv.matrix(c),
        cv.matrix(G),
        cv.matrix(h),
        args,
        cv.matrix(eq[:, :n]),
        cv.matrix(-eq[:, n]),
        kktsolver=os.getenv("KKT", "chol"),
    )
    print(
        "sol",
        round(time.perf_counter() - t0, 3),
        r["status"],
        r["iterations"],
        r["primal objective"] * C if r["x"] is not None else "-",
        flush=True,
    )
    if r["x"] is not None:
        x = np.r_[np.array(r["x"]).ravel(), 1.0]
        print("scaled", np.linalg.norm(x), np.max(abs(eq @ x)), np.max(A @ x))
        print("obj", x[-2], "raw", max(v * (A @ x)))
        a = x * z
        a[:-1] += y0
        print("params", a[:npos], np.round(a[M.names["c"]], 6))
        for p in blocks:
            b = a[p]
            print(
                "block",
                len(p),
                "norm",
                np.linalg.norm(b),
                "eigs",
                np.round(np.linalg.eigvalsh(b), 10),
            )
        u = np.asarray(r["z"]).ravel()[:k] * C / v
        w = np.asarray(r["y"]).ravel()
        if path := os.getenv("SAVE"):
            np.savez(path, x=a, B=M.B, D=M.D, cond=M.cond, t=t, T=T, dual=u, mult=w)
        return a


if __name__ == "__main__":
    import sys

    B = tuple(map(int, sys.argv[1].split(",")))
    M = Model(B, int(sys.argv[2]))
    t, T = default_grid(int(sys.argv[3]))
    fixed(M, t, T)
