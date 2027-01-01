"""Explore the signed-weight relaxation over all angle products."""

import os
import sys
import time

import numpy as np

from implicit import Dense, Program, Rank
from moments import tests
from symmetric import coordinates, factors, selectors, univariate


def build(d, N, d1=None, x=None, mark=True, full=True):
    if x is None:
        x = coordinates(d)
    if d1 is None:
        d1 = d
    E, lengths = factors(x, d // 2)
    for deg, key, g in selectors(x, d, full):
        k = (d - deg) // 2
        # These rescalings are for the solver only.
        if key.startswith("face") and os.getenv("NOFACE"):
            continue
        if key == "tet" and os.getenv("NOTET"):
            continue
        g = g / np.max(abs(g))
        for rep, B in E.items():
            n = lengths[rep][k]
            if n:
                yield Rank((key, rep), B[:, :n, :], g / B.shape[2])
    del E
    if not os.getenv("NOLOCAL"):
        # Make the univariate interval test exact by enforcing its two
        # Lukacs blocks without a degree loss in the invariant generators.
        t = univariate(x, d // 2).transpose(1, 2, 0)
        yield Dense(("univar", 0), t.swapaxes(1, 2) @ t / 6.0)
        v = t[:, :, :-1]
        yield Dense(("univar", 1), v.swapaxes(1, 2) @ (((1 + x) * (0.5 - x))[:, :, None] * v) / 6.0)
    for label, A in tests(x, N, d1, d, mark):
        if label[0] == "pairs":
            _, p, q = label
            size = 1.0 + N * (0.35 ** (p + q))
            A = A / size
            if (p, q) == (0, 0):
                A[:, 0, :] /= N**0.5
                A[:, :, 0] /= N**0.5
        elif label[0] == "triple":
            size = 1.0 + np.sqrt(N) * (0.5 ** label[1])
            A = A / size
            if label[1] == 0:
                A[:, 0, :] /= N**0.25
                A[:, :, 0] /= N**0.25
        yield Dense(label, A)


def diagnostic(z):
    x = z.x
    loss = {}
    dual = np.zeros_like(x)
    for c, u in zip(z.blocks, z.dual):
        lab = c.label
        h = lab[0]
        if h not in ("edge", "triple", "pairs"):
            h = "sos"
        e = np.linalg.eigvalsh(c.forward(x[:-1]))[0] / c.penalty
        f = np.linalg.eigvalsh(u)[0]
        w = c.vm(u)
        dual += w
        loss.setdefault(h, []).append((float(e), float(f), float(w[-1]), lab))
    print(
        "control",
        np.sum(x[:-1]),
        np.linalg.norm(x[:-1]),
        x[-1],
        np.average(dual[:-1]),
        np.ptp(dual[:-1]),
        dual[-1],
        flush=True,
    )
    for h, v in loss.items():
        w = max(v, key=lambda e: e[2])
        print(
            h,
            "pr",
            round(min(v)[0], 10),
            min(v)[3],
            "du",
            round(min(t[1] for t in v), 12),
            "mass",
            round(sum(t[2] for t in v), 9),
            w[3],
            round(w[2], 8),
            flush=True,
        )


def fit(d, N, d1, mark=True, full=True):
    tic = time.perf_counter()
    x = coordinates(d)
    z = Program(list(build(d, N, d1, x, mark, full)))
    print(
        "case",
        d,
        N,
        d1,
        mark,
        full,
        z.n,
        z.size,
        len(z.blocks),
        max(z.sizes),
        round(time.perf_counter() - tic, 2),
        flush=True,
    )
    z.solve()
    if hasattr(z, "x"):
        diagnostic(z)
        if path := os.getenv("SAVE"):
            np.savez(
                path,
                d=d,
                N=N,
                d1=d1,
                mark=mark,
                full=full,
                t=x,
                x=z.x,
                **{f"ds{j}": B for j, B in enumerate(z.dual)},
            )
    return z


if __name__ == "__main__":
    d, N = map(int, sys.argv[1:3])
    d1 = int(sys.argv[3]) if len(sys.argv) > 3 else d
    fit(d, N, d1, not os.getenv("NOMARK"), not os.getenv("SIMPLE"))
