"""Bounds on the frequency of coincident binary rows from conditional variances."""

from collections import Counter
import os, sys
import numpy as np
from linecheck import read


def part(data):
    N, B, t, C = data
    d = {i: Counter() for i in t}
    q = {i: Counter() for i in t}
    for (a, b, c, x, y, z), w in C.items():
        i = abs(a)
        j = abs(b), abs(c)
        k = abs(x), abs(y)
        d[i][j] += w
        q[i][j, k] += w
    return d, q


def solve(data, n):
    d, q = part(data)
    tot = sum(sum(x.values()) for x in d.values())
    e = 1.0
    for i in (0, 2, 4):
        L = [j for j in d[i] if (1 in j and j != (1, 1))]
        S = sum(d[i].values())
        p = np.array([d[i][j] / S for j in L])
        M = np.array([[q[i][j, k] / S for k in L] for j in L])
        V = (M * (n - 3) + np.diag(p)) / (n - 2)
        u = np.linalg.solve(V, p)
        a = 1 - u @ p
        r = (n - 1) * S / tot * a
        print(i, "upper share", a, "count", r, "weights", u.round(4))
        e += r
    print("upper", e, "lower", (n - 2 * (n - 1) * sum(d[1].values()) / tot) / 256.0)


if __name__ == "__main__":
    for p in sys.argv[1:]:
        data = read(p)
        for n in (2500, 2293, 2160):
            solve(data, n)
