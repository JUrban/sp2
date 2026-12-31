import numpy as np
from ordinary import P
import math
import os


def dim(i, d=16):
    return math.comb(i + d - 1, d - 1) - (math.comb(i + d - 3, d - 1) if i >= 2 else 0)


def tests(m, n, f=0):
    from links import permuted

    l = m.links[1]
    r = l["r"]
    D = l["D"]
    L = len(D)
    # per average n, all repeated indices included at 0
    v = np.r_[0.0, l["v"]]
    a = np.r_[m.c[2], D]
    w = np.r_[1.0, np.full(L, r)]
    root, i, j, h = permuted(l["V"])
    col, vv = l["E"][root], r**2 * np.ones_like(root, dtype=float)
    i, j, h = i + 1, j + 1, h + 1
    J = np.arange(1, L + 1)
    O = np.zeros(L, dtype=int)
    i, j, h = [np.r_[x, q, s, t, 0] for x, q, s, t in [(i, J, J, O), (j, J, O, J), (h, O, J, J)]]
    col = np.r_[col, D, D, D, m.c[2]]
    vv = np.r_[vv, np.full(3 * L, r), 1.0]
    s = np.arange(L + 1)
    m.add(i, col, vv)
    m.add(s, a, -n * w)
    m.equality(L + 1)
    if f < 0:
        return
    t = 1 - v / 8
    Z = P(t, max(f, 1), 16)
    for k in range(1, f + 1):
        m.add(0, a, w * Z[:, k])
        m.equality(1)
    # frame identities per pair at design
    if os.getenv("ONLY"):
        return
    for k in range(f + 1):
        for d in range(max(k, 1), f - k + 1):
            m.add(i, col, vv * Z[j, k] * Z[h, d])
            if d == k:
                m.add(s, a, -w * n * Z[:, k] / dim(k))
            m.equality(L + 1)
