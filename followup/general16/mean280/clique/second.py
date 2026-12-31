"""Numerical joint tests. All squared distances. Every link on its own unit sphere."""

import numpy as np
import os
from itertools import product, permutations, combinations

edges = list(combinations(range(4), 2))  # 01,02,03,12,13,23
perm = np.asarray(
    [[edges.index(tuple(sorted((q[i], q[j])))) for i, j in edges] for q in permutations(range(4))]
)


def perms(Z):
    [np.full(len(Z), 0, np.int64)]
    p = Z[:, perm]
    return (p.astype(np.int64) << (np.arange(6) * 7)).sum(axis=2).min(axis=1)


def cone(m, d, indices, value, scale=1.0):
    i, j, col = indices
    m.varpsd(i, j, col, value)
    m.psd(d, scale)


def sphere(m, k, deg, mode, limit=1):
    l1, l2 = m.links[k : k + 2]
    S = m.size[k + 1]
    v = l1["v"]
    2 + 2.0 / k
    M = len(v)
    J = np.arange(M)
    dim = 15 - k
    tau = l1["t"]
    r = l1["r"]
    D = l1["D"]
    E = np.full((M, M, M), -1, int)
    for p in permutations(range(3)):
        E[tuple(l1["V"][:, p].T)] = l1["E"]
    E2 = {tuple(l2["v"][x]): (col, l2["r"] ** 2 * S) for x, col in zip(l2["V"], l2["E"])}

    # make list of marked arrays
    def find_labels(h):
        rows = []
        for y, z in product(J, J):
            if mode == "side" and y >= limit:
                continue
            if mode == "both" and min(y, z) >= limit:
                continue
            if E[h, y, z] < 0:
                continue
            rows.append((y, z))
        return np.array(rows, dtype=int).reshape((-1, 2))

    memo = {}
    # record PSD blocks. order x,y,z,w where (x,y) is fixed.  z,w labels.
    blocks = []
    for h in J:
        if h == 0 and limit == 1 and mode == "side":
            continue
        if tau[h] < -1.0 + 1.0e-10:
            continue
        labels = find_labels(h)
        L = len(labels)
        if not L:
            continue
        Y, Z = labels.T
        z = tau[Y]
        w = tau[Z]
        T = tau[h]
        K = (np.outer(z, z) + np.outer(w, w) - T * (np.outer(z, w) + np.outer(w, z))) / (
            1.0 - T * T
        )
        sq = 1.0 - K.diagonal()
        assert sq.min() > -1.0e-9
        sq = np.maximum(sq, 0.0)
        W = np.sqrt(sq[:, None] * sq[None, :])
        U = tau[None, None, :] - K[:, :, None]
        keep = abs(U) <= W[:, :, None] + 1.0e-8
        keep &= np.triu(np.ones((L, L), bool))[:, :, None]
        i, j, d = np.where(keep)
        Z0 = np.c_[np.full(len(i), h), Y[i], Y[j], Z[i], Z[j], d]
        key = perms(Z0)
        cols = np.empty(len(Z0), int)
        units = np.empty(len(Z0))

        def alloc(t):
            # If one site touches all others, this is in the extended link.
            A, B, C, D, F, G = t
            for row, other in [
                ((A, B, C), (D, F, G)),
                ((A, D, F), (B, C, G)),
                ((B, D, G), (A, C, F)),
                ((C, F, G), (A, B, D)),
            ]:
                if max(row) == 0:
                    return E2.get(tuple(v[sorted(other)]), (-1, 0.0))
            # Two opposite diagonals
            if hasattr(m, "O") and k < len(m.O):
                for x0, y0, rest in [
                    (A, G, (B, C, D, F)),
                    (B, F, (A, C, D, G)),
                    (C, D, (A, B, F, G)),
                ]:
                    if max(rest) == 0:
                        return m.O[k].get((x0, y0), (-1, 0.0))
            return m.var(1)[0], r**3 * float(os.getenv("LV", "0.125"))

        for b, (x, key0) in enumerate(zip(Z0, key)):
            if key0 not in memo:
                memo[key0] = alloc(x)
            cols[b], units[b] = memo[key0]
        take = cols >= 0
        i, j, d, cols, units = [a[take] for a in [i, j, d, cols, units]]
        include = E[h, Y, Z]
        a = np.arange(L)
        m.varpsd(L, L, D[h], r * r * r)
        m.varpsd(a, L, include, r * r * r)
        m.varpsd(a, a, include, r * r)
        m.varpsd(i, j, cols, units)
        m.psd(L + 1)
        from ordinary import P

        Usel = U[i, j, d]
        wsel = W[i, j]
        C = P(np.clip(Usel / np.maximum(wsel, 1.0e-10), -1.0, 1.0), deg, dim)
        for t in range(1, deg + 1):
            m.varpsd(a, a, include, r * r * (sq > 1.0e-9))
            m.varpsd(i, j, cols, units * C[:, t] * (wsel > 1.0e-9))
            m.psd(L)
        if mode == "side" and limit == 1:
            blocks.append(dict(h=h, i=i, j=j, y=Z[i], z=Z[j], d=d, col=cols, fac=units))
    if blocks and os.getenv("ORDER") and k == 1:
        n = int(os.getenv("N", "4321"))
        # E2 for h=4. Missing antipode h=16 means z,w have label 12
        if tau[-1] > -0.9999999:
            common = {
                tuple(v[x]): (col, l2["r"] * S)
                for x, col in zip(np.arange(len(l2["D"]))[:, None], l2["D"])
            }
            for b in blocks:
                m.add(b["d"], b["col"], b["fac"] * np.where(b["i"] == b["j"], 1.0, 2.0))
            for t in product(J, J, J):
                s = E2.get(tuple(v[sorted(t)]))
                if s:
                    m.add(t[2], *s)
            for t in J:
                s = common.get((v[t],))
                if s:
                    m.add(t, s[0], -(n - 3) * s[1])
            m.equality(M)
    return memo
