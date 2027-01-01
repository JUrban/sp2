"""Numerical pair bound for selections in E8^2 close to a grid site."""

import numpy as np
from ew import e8, blocks
import cvxpy as cp
from itertools import product


def problem(N, trans, Q, B, weights, even=False):
    sizes = np.array([1, 240, 2160, 6720])
    pairs = []
    keys = {}
    idx = []
    f = []
    types = []
    ips = []
    for i, j in product(range(len(N)), repeat=2):
        a, b, x = Q[:, i]
        c, d, y = Q[:, j]
        s, t = a + c, b + d
        if s not in weights or t not in weights:
            continue
        r = s + t - x - y
        if r != 0 and (r < 4 or even and r % 2):
            continue
        key = min((i, j), (j, i), (trans[i], trans[j]), (trans[j], trans[i]))
        keys.setdefault(key, len(keys))
        pairs.append((i, j))
        idx.append(keys[key])
        types.append((s, t, r))
        ips.append((a, c, b, d, x, y))
        f.append(np.sqrt(float(sizes[a] * sizes[b]) * sizes[c] * sizes[d] / (N[i] * N[j])))
    print("orbitals left", len(pairs), len(keys))
    l, r = np.array(pairs).T
    v = cp.Variable(len(keys), nonneg=True)
    b = v[idx]
    s, t, h = np.array(types).T
    ws, wt = np.vectorize(weights.get)([s, t])
    trace = (ws * (h == 0)) @ b
    value = (ws * wt) @ b
    c = [trace == 1]
    for i, (f1, ta, U) in enumerate(B):
        for f2, tb, V in B[i:]:
            keep = np.array(
                [
                    (a, b)
                    for a, b in product(range(len(ta)), range(len(tb)))
                    if ta[a] + tb[b] in weights
                ]
            )
            if not len(keep):
                continue
            u, w = keep.T
            d = len(keep)
            A = U[u][:, u][:, :, l] * V[w][:, w][:, :, r] * np.array(f)
            A[abs(A) < 1e-10] = 0
            A = A.reshape(d * d, len(l), order="F")
            c.append(cp.reshape(A @ b, (d, d), order="F") >> 0)
    print("blocks", len(c))
    p = cp.Problem(cp.Maximize(value), c)
    print("result", weights, even, p.solve(solver="CLARABEL"), p.status)
    if b.value is not None:
        for i in weights:
            for j in weights:
                if i <= j:
                    print(
                        i,
                        j,
                        np.round(
                            [
                                b.value[(s == i) & (t == j) & (h == k)].sum()
                                for k in [0, *range(4, 2 * i + 2 * j + 1)]
                            ],
                            5,
                        ),
                    )
        for a, c0 in sorted(set(k[:2] for k in ips if k[0] <= k[1])):
            print(
                "diagonal",
                a,
                c0,
                b.value[np.array([z[:2] == (a, c0) for z in ips]) & (h == 0)].sum(),
            )
        return ips, b.value


if __name__ == "__main__":
    H, rep, N, trans, Q, v, g = e8()
    B = blocks(H, rep, N, trans, Q)
    for weights in [{3: 1}, {2: 16, 3: 1}, {1: 116, 2: 16, 3: 1}]:
        for even in [True, False]:
            problem(N, trans, Q, B, weights, even)
