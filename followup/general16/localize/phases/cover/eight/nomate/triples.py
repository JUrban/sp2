"""Symmetry reduction for the signed hyperplane problem."""

from itertools import combinations
from functools import reduce
from operator import xor
from pathlib import Path
import numpy as np
import os

out = Path(os.environ["NX"])


def signed():
    for f in range(1, 16):
        for p in (0, 1):
            H = [x for x in range(16) if (f & x).bit_count() % 2 == p]
            for k in range(1, 8, 2):
                for L in combinations(H, k):
                    yield tuple(-1 if i in L else int(i in H) for i in range(16))


V = list(signed())
N = len(V)
X = np.asarray(V, dtype=np.int16)
index = {v: i for i, v in enumerate(V)}
I = np.arange(N, dtype=np.int16)


def action():
    def perm(f):
        p = list(map(f, range(16)))
        return [index[tuple(v[j] for j in p)] for v in V]

    def flip(S):
        return [index[tuple(-v[i] if i in S else v[i] for i in range(16))] for v in V]

    # AGL(4,2) and the span of weight-four Hamming words
    return np.array(
        [
            perm(lambda i: i ^ 1),
            perm(lambda i: (2 * i % 16) + (i >> 3)),
            perm(lambda i: i ^ ((i & 1) << 1)),
            flip(range(4)),
        ],
        dtype=np.int16,
    )


def orbits(gens, need=False):
    col = np.full(N, -1, dtype=np.int16)
    reps = []
    words = []
    if need:
        tr = np.empty((N, N), np.int16)
    for i in range(N):
        if col[i] >= 0:
            continue
        queue = [i]
        col[i] = len(reps)
        if need:
            tr[i] = I
        reps.append(i)
        for j in queue:
            for a, g in enumerate(gens):
                k = g[j]
                if col[k] < 0:
                    col[k] = col[i]
                    if need:
                        tr[k] = g[tr[j]]
                    queue.append(k)
    reps = np.array(reps)
    if not need:
        return reps, col
    inv = np.empty_like(tr)
    inv[I[:, None], tr] = I
    return reps, col, inv, tr


def stabilize(gens, inv, tr, col, h, count, rng):
    choices = np.where(col == h)[0]
    A = []
    for i in range(count):
        j = rng.choice(choices)
        g = gens[rng.integers(len(gens))]
        A.append(inv[g[j]][g[tr[j]]])
    return np.array(A)


def make():
    rng = np.random.default_rng(12881)
    generators = action()
    reps, col, R, F = orbits(generators, True)
    assert len(reps) == 1
    H = stabilize(generators, R, F, col, 0, 50, rng)
    J, c, S, G = orbits(H, True)
    assert np.all(H[:, 0] == 0)
    print(
        "orbit reps",
        J,
        "counts",
        np.bincount(c),
        "prod",
        X[J] @ X[0],
        "meet",
        abs(X[J]) @ abs(X[0]),
        flush=True,
    )
    rep = []
    table = []
    off = [0]
    for h, j in enumerate(J):
        P = stabilize(H, S, G, c, h, 140, rng)
        assert np.all(P[:, 0] == 0) and np.all(P[:, j] == j)
        L, q = orbits(P)
        assert (c == c[L[q]]).all()
        rep.append(L)
        table.append(q + off[-1])
        off.append(off[-1] + len(L))
    tbl = np.array(table)
    off = np.array(off)
    print("orbitals", off[-1], "dims", np.diff(off))

    def oc(a, b):
        return tbl[c[a], S[a, b]]

    x = oc(I[:, None], I)
    y = c[R]
    anti = np.array([index[tuple(-z for z in v)] for v in V])
    r = anti[0]
    p = c[r]
    u = np.repeat(J, np.diff(off))
    v = np.concatenate(rep)
    assert np.array_equal(oc(u, v), np.arange(off[-1]))
    # equivariance and exact symmetry of repeated pair types
    assert (y == y.T).all()
    assert np.all(y[u, v][x] == y)
    assert np.all(x[v, u][x] == x.T)
    e = np.bincount(c, minlength=len(J))
    allowed = ((X[J] @ X[0] <= 0) & (abs(X[J]) @ abs(X[0]) > 0)) | (J == 0)
    print("allowed", allowed.astype(int), "anti", p)
    # identify symmetric variables for condition on 0, and separately
    # condition on both 0 and -0, with switch for interchanging anchors.
    rev = x[v, u]
    cyc = x[R[u, v], R[u, 0]]
    jnt = x[R[r, u], R[r, v]]
    assert np.array_equal(anti[anti], I)

    def group(*moves):
        a = np.arange(len(u))
        while True:
            z = np.minimum.reduce([a] + [a[m] for m in moves])
            if np.array_equal(z, a):
                break
            a = z
        return np.unique(a, return_inverse=True)[1]

    P = group(rev, cyc)
    Q = group(rev, jnt)
    data = dict(
        c=c,
        J=J,
        off=off,
        table=tbl,
        x=x,
        y=y,
        u=u,
        v=v,
        allowed=allowed,
        anti=anti,
        p=p,
        P=P,
        Q=Q,
        rev=rev,
        cyc=cyc,
        jnt=jnt,
    )
    np.savez(out / "sym", **data)
    return data


if __name__ == "__main__":
    make()
