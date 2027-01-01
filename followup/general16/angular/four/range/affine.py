"""Explore corrections that leave the square of every pair sum nonnegative."""

from functools import cache
from fractions import Fraction as Q
import os, sys
from math import prod
import numpy as np

from mobius import E, wick, uniform, triple_terms, triangle_indices, act, partitions, build
from upper import coefficients
from law import Law, orbits
from squares import columns, parts, generators
from implicit import Program, Dense


def raw(t, d, h, T, tri):
    y = np.zeros(2 + d - h + len(T))
    y[0] = float(sum((uniform(k) * x for k, x in wick(t).items()), Q(0)))
    if sum(t) >= h:
        deg = [0] * 4
        for (i, j), r in zip(E, t):
            deg[i] += r
            deg[j] += r
        for i, j in E:
            if min(deg[i], deg[j]) >= h:
                a = tuple(t[v] for v in act[i, j])
                for k, s in wick(a).items():
                    if k >= h:
                        y[1 : 2 + k - h] += float(s) * np.array(co(k)[h:], float)
    if T:
        for u, w in triple_terms(t, h if tri == 1 else -d):
            y[2 + d - h + T.index(u)] += float(w)
    return y


@cache
def co(k):
    return coefficients({k: 1})


def table(N, d, h, n, tri=True):
    T = triangle_indices(d, h if tri == 1 else -d) if tri else []
    S = orbits(d, n)
    k = n * (n - 1) // 2
    reps = [O[0] + (0,) * (6 - k) for O in S]
    idx = {t + (0,) * (6 - k): i for i, O in enumerate(S) for t in O}
    R = np.array([raw(a, d, h, T, tri) for a in reps])
    M = np.zeros_like(R)
    for i, t in enumerate(reps):
        for r, c, F in partitions():
            a = tuple(sum(t[j] for j in v) for v in F)
            M[i] += c * N**r * R[idx[a]]
    M /= prod(N - r for r in range(4))
    M[:, 1 : d - h + 2] /= N
    M[:, d - h + 2 :] *= 1.0e-8
    # last column is an unrestricted independent moment for whitening
    return np.column_stack((M, R[:, 0])), T


def blocks(N, d=16, h=9, nmax=3, tri=True):
    L = Law.__new__(Law)
    L.d = d
    L.vars = [(d + 1) ** i for i in range(6)]
    L.base = d + 1
    V, _T = table(N, d, h, nmax, tri)
    width = V.shape[1] - 1
    idx = {L.index(t): i for i, O in enumerate(orbits(d, nmax)) for t in O}
    for i in range(h, d + 1):
        a = np.zeros((width, 1, 1))
        a[1 + i - h] = 1
        yield Dense(("coef", i), a)
    for n in range(2, nmax + 1):
        for name, k, g in generators(L, n):
            if (
                n == 4
                and name not in os.getenv("ONLY", "square").split(",")
                and os.getenv("ONLY") != "all"
            ):
                continue
            r = (d - k) // 2
            # Generator-independent product representation used as a preconditioner.
            D = {}
            rows = []
            for j, O in enumerate(orbits(2 * r, n)):
                v = L.index(O[0])
                y = sum(a * V[idx[z + v]] for z, a in g.items())
                y[-1] = V[idx[v], -1]
                rows.append(y)
                for t in O:
                    D[L.index(t)] = j
            A = np.array(rows)
            for j, (_, c) in enumerate(parts(n)):
                if n == 4 and name == "square" and str(j) not in os.getenv("TYPES", "01234"):
                    continue
                F = columns(n, d + 1, r, tuple(c))
                b = len(F)
                if not b:
                    continue
                M = np.zeros((b, b, width + 1))
                for u, (w, _) in enumerate(F):
                    for v, (_, col) in enumerate(F):
                        if v > u:
                            break
                        M[u, v] = M[v, u] = sum(a * A[D[w + z]] for z, a in col)
                K = np.linalg.inv(np.linalg.cholesky(M[:, :, -1]))
                Y = K @ M[:, :, :-1].transpose(2, 0, 1) @ K.T
                Y = (Y + Y.swapaxes(1, 2)) / 2
                Y[1:] += Y[0]
                yield Dense((n, name, j), Y)


def test(N, d, h, n, tri):
    print("test", N, d, h, n, tri, flush=True)
    z = Program(list(blocks(N, d, h, n, tri)))
    print("size", z.n, z.size, len(z.blocks), flush=True)
    z.solve()
    print(
        "worst",
        sorted((np.linalg.eigvalsh(c.forward(z.x[:-1]))[0], str(c.label)) for c in z.blocks)[:8],
    )
    print("sol", z.x.round(12).tolist(), flush=True)
    if name := os.getenv("SAVE"):
        np.savez(name, N=N, d=d, h=h, tri=tri, x=z.x)
    return z.x


def rational(z, N, d, h, tri):
    H = [uniform(j) for j in range(d + 1)]
    a = [Q(round(1.0e12 * x), 10**12) for x in z[1:-1]]
    for j in range(h, d + 1):
        H[j] += sum(x * y for x, y in zip(a, co(j)[h:])) / Q(N)
    T = (
        {u: x / 10**8 for u, x in zip(triangle_indices(d, h if tri == 1 else -d), a[d - h + 1 :])}
        if tri
        else {}
    )
    print("params", list(a), flush=True)
    if any(v < 0 for v in a[: d - h + 1]):
        raise ValueError("coefficients")
    return H, T


if __name__ == "__main__":
    N, d, h, n, tri = map(int, sys.argv[1:6])
    x = test(N, d, h, n, tri)
    if x[-1] > 0 and os.getenv("VERIFY"):
        from singular import check

        check(build(N, *rational(x, N, d, h, tri), h if tri == 1 else -d))
