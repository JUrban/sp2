"""Optional discovery script. Requires NumPy and python-sat.

Produce a certificate to check with certify.py. Pass a number of processes.
Redirect stdout to a file other than rows.jsonl. No search is needed to verify.
"""

from geometry import frames, singular, types, incidence, planes
from caps import shells, oriented
from certify import maps
from pysat.solvers import Minisat22
import numpy as np
from itertools import combinations
import multiprocessing as mp
import sys
import json

D = np.array([5] + [1] * 15, dtype=np.int16)
h = 3


def sides():
    R = frames()
    A, B = [R[singular.index(x)] for x in (1, 2)]
    ns = A[:, None] + B
    U = ns[A @ B.T == -4]
    return U


def centers(Y, U):
    # Doubled center e = u + oriented offset from phase h.
    # Require one position of label zero excluded by D, one of label h by zero.
    V = np.vstack([Y, -Y])
    l = np.arange(512) % 256
    W = Y[l ^ h]
    x = U - D
    # min norm of x+v +/- w is |x|^2+24+2x.v-2|x.w| since v.w=0
    q = (x * x).sum(1)[:, None] + 24 + 2 * (x @ V.T) - 2 * abs(x @ W.T)
    i, j = np.where(q < 32)
    E = U[i] + V[j]
    return E, l[j] ^ h


def precompute():
    Z = shells()
    U = sides()
    Ys = np.stack([oriented(Z, s) for s in types])
    E, J = zip(*(centers(Y, U) for Y in Ys))
    return np.array(E), np.array(J), Ys, incidence().T


def system(T, tables, limit=120):
    E, J, Ys, bad = tables
    P = {tuple(sorted([x, y])): i for i, row in enumerate(planes) for x, y in combinations(row, 2)}
    TT = (0, h, *T)
    rows = [
        row
        for row in (P.get(tuple(sorted([x ^ y, x ^ z]))) for x, y, z in combinations(TT, 3))
        if row is not None
    ]
    idx = np.where(~bad[:, rows].any(1))[0][:limit]
    o = E[idx].reshape(-1, 16).copy()
    jj = J[idx].reshape(-1)
    ix = np.repeat(idx, J.shape[1])
    U = np.stack([Ys[ix, jj ^ t] for t in TT], 1)
    A = np.concatenate([U, -U], 1)
    V = o[:, None, :] + A
    norms = (V**2).sum(2)
    dx = ((V - D) ** 2).sum(2)
    ok = ((norms == 0) | (norms >= 32)) & ((dx == 0) | (dx >= 32))
    pairs = ((A @ A.transpose(0, 2, 1)) <= -4) & ok[:, :, None] & ok[:, None, :]
    return o, V, pairs


def short_core(V0, P0, idx, shrink=True):
    # row index i uses assumption i+1. Vertices begin after those.
    m = len(idx)
    q = P0[idx]
    v = V0[idx]
    allowed = q.any(2)
    a = v[allowed]
    vids = {b: j + m + 1 for j, b in enumerate(dict.fromkeys(map(bytes, a)))}
    U = np.frombuffer(b"".join(vids.keys()), dtype=np.int16).reshape(-1, 16).astype(np.float64)
    clauses = []
    z = np.zeros_like(allowed, dtype=int)
    z[allowed] = [vids[bytes(r)] for r in a]
    for i, b in enumerate(z):
        A = [int(x) for x in b if x]
        if len(A) < 2:
            return [idx[i]]
        for x in A:
            clauses.append([-i - 1] + [y for y in A if y != x])
    with Minisat22(bootstrap_with=clauses) as sat:
        # pair exclusion in blocks
        norms = (U**2).sum(1)
        for k in range(0, len(U), 512):
            d = min(len(U), k + 512)
            z = norms[k:d, None] + norms[None, :d] - 2 * U[k:d] @ U[:d].T
            X, Y = np.where(np.tril(z < 32, k=k - 1))
            sat.append_formula([[-m - 1 - k - int(i), -m - 1 - int(j)] for i, j in zip(X, Y)])
        ass = list(range(1, m + 1))
        if sat.solve(assumptions=ass):
            return None
        ss = list(sat.get_core())
        if shrink:
            for i in ss[:]:
                if i not in ss:
                    continue
                if not sat.solve(assumptions=[k for k in ss if k != i]):
                    ss = list(sat.get_core())
        return [idx[i - 1] for i in ss]


def work(job):
    T, seed = job
    rng = np.random.default_rng(seed)
    explore = [(1, 1), (10, 1), (120, 1), (120, 130), (120, 500), (120, 1400), (120, 3100)]
    tab = {}
    for l, budget in explore:
        if tab.get("l") != l:
            E, V, P = system(T, tables, limit=l)
            n = P.sum((1, 2)) // 2
            tab["l"] = l
        if n.min() == 0:
            K = [int(n.argmin())]
        elif budget == 1:
            continue
        else:
            idx = np.argsort(n + rng.random(len(n)))[:budget]
            K = short_core(V, P, idx)
            if K is None:
                continue
        if len(K) > 2:
            extra = np.random.default_rng(515 + T[-1])
            k = 1100 if T[:2] == (1, 2) else 380
            for _ in range(50):
                if len(K) <= 2:
                    break
                z = n + extra.random(len(n)) ** (1 + extra.random()) * (1 + extra.random() * 1.25)
                sub = np.argpartition(z, k)[:k]
                sub = sub[np.argsort(z[sub])]
                new = short_core(V, P, sub)
                if new is not None and len(new) < len(K):
                    K = new
        return T, V[K].tolist()
    return T, None


def allcases():
    G = list(maps())
    visited = bytearray(1 << 24)

    def ix(t):
        x, y, z = t
        return (x << 16) | (y << 8) | z

    for t in combinations([i for i in range(1, 256) if i != 3], 3):
        if visited[ix(t)]:
            continue
        queue = [t]
        visited[ix(t)] = 1
        for x, y, z in queue:
            for g in G:
                w = tuple(sorted([g[x], g[y], g[z]]))
                n = ix(w)
                if visited[n]:
                    continue
                visited[n] = 1
                queue.append(w)
        yield t


if __name__ == "__main__":
    tables = precompute()
    ts = list(allcases())
    with mp.get_context("fork").Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 1) as pool:
        for t, v in pool.imap(work, [(t, 108 + i) for i, t in enumerate(ts)]):
            assert v
            print(json.dumps([t, v], separators=(",", ":")), flush=True)
