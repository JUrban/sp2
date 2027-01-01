from endpoint import *
from pathlib import Path
import numpy as np
import sys
import json


def shortodd():
    R = frames()
    i = next(x for x in singular if x ^ h in singular)
    A, B = [R[singular.index(t)] for t in (i, i ^ h)]
    ns = A[:, None] + B
    U = ns[A @ B.T == -4]
    return U


def centers(Y, U):
    V = np.vstack([Y, -Y])
    l = np.arange(512) % 256
    W = Y[l ^ h]
    x = U - D
    d = (x * x).sum(1)[:, None] + 24 + 2 * x @ V.T - 2 * abs(x @ W.T)
    i, j = np.where((d == 24) | (d == 40))
    E = U[i] + V[j]
    return E, l[j] ^ h


def available(Y, E, j, t):
    v = Y[j ^ t]
    a = (E * E).sum(1)
    b = ((E - D) ** 2).sum(1)
    x = 2 * (E * v).sum(1)
    y = x - 2 * (v @ D)
    valid = lambda s: ((s >= 20) & (s != 28)) | (s == -12)
    return (valid(a + x) & valid(b + y)).astype(np.int8) + 2 * (valid(a - x) & valid(b - y)).astype(
        np.int8
    )


def find(T, Y, E, j):
    ids = np.arange(len(E))
    prev = []
    for t in T:
        r = available(Y, E[ids], j[ids], t)
        fit = r != 3
        v = Y[j[ids] ^ t] * (3 - 2 * r[:, None])
        v[r == 0] = 0
        for s, w in prev:
            if not q(s ^ t):
                fit &= (w * v).sum(1) >= 0
        if not fit.any():
            return None
        ids = ids[fit]
        prev.append((t, v))
        prev = [(x, w[fit]) for x, w in prev]
    return int(ids[0])


P = {tuple(sorted([x, y])): i for i, row in enumerate(planes) for x, y in combinations(row, 2)}


def directions(T):
    return [
        k
        for x, y, z in combinations(T, 3)
        if (k := P.get(tuple(sorted([x ^ y, x ^ z])))) is not None
    ]


def attempt(ts, end=4):
    Z = shells()
    U = shortodd()
    bad = incidence().T
    out = {}
    for i, s in enumerate(types[:end]):
        Y = oriented(Z, s)
        E, J = centers(Y, U)
        before = len(ts)
        for t in list(ts):
            T = (0, h, *t)
            if np.any(bad[i, directions(T)]):
                continue
            u = find(T, Y, E, J)
            if u is not None:
                v = Y[J[u] ^ np.array(T)]
                out[t] = (np.vstack([v, -v]) + E[u]).tolist()
                ts.remove(t)
        print("type", i, "centers", len(E), "solved", before - len(ts), "left", len(ts), flush=True)
        if not ts:
            break
    return out, ts


if __name__ == "__main__":
    ts = {tuple(map(int, l.split()[:3])) for l in open(log / "left")}
    out, left = attempt(ts, 120)
    open(log / "left2", "w").write("".join("%s %s %s\n" % t for t in sorted(left)))
