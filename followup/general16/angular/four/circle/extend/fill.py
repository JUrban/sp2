"""Find a five-slot law with prescribed four-slot probabilities by entropy scaling."""

import numpy as np
from itertools import product, permutations, combinations
import os, json, sys
from pathlib import Path
from time import perf_counter

B = 8
E = [(j, i) for i in range(1, 5) for j in range(i)]
P4 = list(combinations(range(5), 4))
V = [-4, -2, -1, 0, 1, 2, 4]
I = {v: i for i, v in enumerate(V)}
C = np.array([I.get(v, -1) for v in range(-4, 5)])


def images(v):
    G = np.eye(4, dtype=int) * 8
    for (i, j), u in zip(E[:6], v):
        G[i, j] = G[j, i] = u
    for pi in permutations(range(4)):
        w = [G[pi[i], pi[j]] for i, j in E[:6]]
        for x, y, z in product((-1, 1), repeat=3):
            s = (1, x, y, z)
            yield tuple(s[i] * s[j] * u for (i, j), u in zip(E, w))


def setup(tab):
    idx = np.full(7**6, -1, dtype=int)
    mult = []
    for r, row in enumerate(tab):
        U = set(images(row))
        for v in U:
            k = sum(I[u] * 7**i for i, u in enumerate(v))
            assert idx[k] < 0
            idx[k] = r
        mult.append(len(U))
    return idx, np.array(mult)


def index(V, idx):
    # input is n by ten
    A = []
    for R in P4:
        k = [E.index((R[i], R[j])) for i, j in E[:6]]
        A.append(idx[C[4 + V[:, k]] @ (7 ** np.arange(6))])
    return np.column_stack(A)


def build(tab, idx, mult, thin=True):
    ext = np.array(list(product(V, repeat=4)), int)
    T = []
    ids = []
    weights = []
    for r, row in enumerate(tab):
        G = B * np.eye(4, dtype=int)
        for (i, j), v in zip(E[:6], row):
            G[i, j] = G[j, i] = v
        # The independent replay uses exact integer determinants.
        d = int(round(np.linalg.det(G)))
        adj = np.rint(np.linalg.inv(G) * d).astype(int)
        assert np.array_equal(G @ adj, d * np.eye(4, dtype=int))
        keep = ext[np.sum((ext @ adj) * ext, axis=1) < B * d]
        Q = np.column_stack([np.tile(row[:6], (len(keep), 1)), keep])
        J = index(Q, idx)
        yes = J.min(axis=1) >= 0
        T.append(Q[yes])
        ids.append(J[yes])
        weights.append(np.full(yes.sum(), mult[r], float))
    T = np.vstack(T)
    F = np.vstack(ids)
    m = np.concatenate(weights)
    assert m.sum() % 1 == 0
    print("ordered", m.sum(), "initial", T.shape, flush=True)
    if thin:
        H = np.sort(F, axis=1)
        keys = H @ (len(tab) ** np.arange(5, dtype=np.int64))
        s, k, b = np.unique(keys, return_index=True, return_inverse=True)
        T, F, m = T[k], H[k], np.bincount(b.ravel(), weights=m)
    print("facets", len(F), flush=True)
    return T, F, m


def isolated(tab, idx, F):
    G = np.column_stack([tab[:, :6], np.zeros((len(tab), 4), dtype=int)])
    U = np.sort(index(G, idx), axis=1)
    assert U.min() >= 0
    h = {tuple(v): i for i, v in enumerate(F)}
    pad = np.array([h[tuple(w)] for w in U])
    assert len(set(pad)) == len(tab)
    order = np.argsort(np.sum(tab[:, :6] != 0, axis=1))[::-1]
    return U, pad, order


def entropy(A, M, p, fmax=2000):
    J = A.ravel()
    p = p / p.sum() * (M.sum() / 5.0)
    target = np.array(M / M.sum(), dtype=float)
    p = np.array(p / M.sum(), dtype=float)
    for k in range(fmax + 1):
        m = np.bincount(J, weights=np.asarray(p.repeat(5), float), minlength=len(M))
        ratio = target / m
        err = np.max(abs(1.0 - ratio))
        if k % 50 == 0 or err < 4e-13:
            print("it", k, "relative error", err, "absolute", np.max(abs(m - target)), flush=True)
        if err < 4e-13:
            break
        scale = ratio**0.36
        p *= scale[A].prod(axis=1)
    p = p.astype(np.longdouble) * M.sum()
    # Refine the relative errors before exact correction against the pad basis.
    perm = np.argsort(J)
    flat = perm // 5
    cuts = np.searchsorted(J[perm], np.arange(len(M)))
    for k in range(90):
        m = np.add.reduceat(p[flat], cuts)
        if max(abs(m - M)) < 0.002:
            break
        scale = 1 + (M / m - 1) * 0.36
        p *= scale[A].prod(axis=1)
    print("extra", k, "error", max(abs(m - M)), flush=True)
    return p


def match(tab, T, A, m, pad, fac, order, unit=1000000000):
    M = tab[:, 6]
    occur = np.bincount(fac.ravel())
    # Reserve some mass for exact residual correction.
    reserve = np.longdouble(0.05) * (M[fac] / occur[fac]).min(axis=1)
    R = M.astype(np.longdouble)
    np.add.at(R, fac.ravel(), -reserve.repeat(5))
    p = entropy(A, R, m)
    p[pad] += reserve
    np.savez(Path(os.environ["W5"]) / "entropy.npz", p=p, T=T, A=A)
    s = [round(v * unit) for v in p]
    for i in pad:
        s[i] = 0
    rem = [int(v) * unit for v in M]
    for h, v in zip(A, s):
        for j in h:
            rem[j] -= v
    s = [120 * v for v in s]
    rem = [120 * x for x in rem]
    for i in order:
        w, r = divmod(rem[i], int(sum(fac[i] == i)))
        assert w > 0 and r == 0, (i, w, r)
        s[pad[i]] = w
        for j in fac[i]:
            rem[j] -= w
    assert max(map(abs, rem)) == 0
    return s


def main():
    t0 = perf_counter()
    tab = np.array(json.loads(Path(sys.argv[1]).read_text())["entries"], int)
    idx, mult = setup(tab)
    T, F, m = build(tab, idx, mult)
    fac, pad, order = isolated(tab, idx, F)
    s = match(tab, T, F, m, pad, fac, order)
    out = [[int(u) for u in e] + [w] for e, w in zip(T, s) if w]
    Path(sys.argv[2]).write_text(json.dumps(out, separators=(",", ":")) + "\n")
    print("wrote", len(out), "elapsed", perf_counter() - t0)


if __name__ == "__main__":
    main()
