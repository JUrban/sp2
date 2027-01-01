"""Inputs and checks for the integer trigonometric recurrence."""

import sys
from pathlib import Path
from collections import Counter
import os
from fractions import Fraction as F
from math import lcm, prod, isqrt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rational as rt
from linecheck import read
import integral
from fourtail import cutoffs
from functools import lru_cache


@lru_cache(maxsize=None)
def rule(p, q, i, j, r, s):
    A, B = rt.coeff(p, q)
    h = p - q

    def D(t, r):
        return [1 if (p - r) % 2 else 2 * (8 + t), 1 if (q + r) % 2 else 2 * (8 - t)]

    # For p=q only the output parity cosine,cosine occurs.
    a = D(i, r)
    b = D(j, s)
    W = [F(1, (2 if h else 4) * x * y) for x in a for y in b]
    if h == 0:
        W[1] *= -1
        W[2] *= -1
    V = W + [-A, B * (-1 if not h or r == s else 1)]
    d = lcm(*(x.denominator for x in V))
    w = [x.numerator * (d // x.denominator) for x in V]
    assert max([d] + [abs(x) for x in w] + [abs(w[-1]) * h * h]) < 2**63
    return " ".join(map(str, [d] + w))


def canonical(x, y, z, v, zero1, zero2, transpose):
    # The retained real harmonics are unchanged by individual axis
    # reflections, and at product zero also by axis interchange.
    def fold(x, y, z, v):
        c = abs(v) if not x * y * z else v * (1 if x * y * z > 0 else -1)
        return abs(x), abs(y), abs(z), c

    A = [(x, y, z, v)]
    if zero1:
        A.extend([(z, v, x, y) for x, y, z, v in A[:]])
    if zero2:
        A.extend([(y, x, v, z) for x, y, z, v in A[:]])
    if transpose:
        A.extend([(x, z, y, v) for x, y, z, v in A[:]])
    return min(fold(*u) for u in A)


def points(data, limit, cut):
    N, B, t, Q = data
    assert B == 8
    m = len(t)
    C = {(i, j): Counter() for i in range(m) for j in range(i, m)}

    def add(i, j, a, b, c, d, w, u):
        if i > j:
            return
        x = a + b + c + d
        y = a - b + c - d
        z = a + b - c - d
        v = a - b - c + d
        X = canonical(x, y, z, v, t[i] == 0, t[j] == 0, i == j)
        C[i, j][X, min(u, limit)] += w

    H = Counter()
    for (a, b, c, d, e, f), w in Q.items():
        i, j, h = t.index(abs(a)), t.index(abs(b)), t.index(abs(f))
        x = -1 if a < 0 else 1
        y = -1 if b < 0 else 1
        z = -1 if f < 0 else 1
        H[i] += w
        add(i, i, B, abs(a), abs(a), B, 2 * w, cut)
        add(i, j, B, abs(b), abs(a), x * y * c, 4 * (N - 2) * w, cut)
        add(i, h, b, z * d, x * c, x * z * e, (N - 2) * (N - 3) * w, limit)
    return C, H


def make(dst, bounds, i, j, jobs, start=0):
    print(len(bounds) - 1, i, j, start, file=dst)
    print(*bounds, file=dst)
    for p in range(1, bounds[0] + 1):
        for q, b in enumerate(bounds[: p + 1]):
            if b < p:
                break
            for r in (0, 1):
                for s in (0, 1):
                    print(rule(p, q, i, j, r, s), file=dst)
    print(len(jobs), file=dst)
    for (X, u), w in jobs:
        print(*X, w, u, file=dst)


def labels(p, q, t):
    # Order is increasing frequency for each type.
    h = p - q
    return [m for m in range(0, h + 1, 2) if (m or not q % 2) and (t or m % 4 == 0)]


def head(data, cut=120, top=999, start=28):
    bounds = cutoffs(data)
    if top < bounds[0]:
        bounds = [min(v, top) for q, v in enumerate(bounds) if top >= q]
    C, H = points(data, bounds[0], cut)
    print("counts", [(i, j, len(J)) for (i, j), J in C.items()])
    V = rt.confirm(bounds, 8)
    assert max(V.values()) * 2 < 2 ** (512 - 120)
    # Any real coefficient differs by at most 2 times the L2 error.
    # After truncation to units 2^-120 allow two units per coefficient.
    return bounds, C, H


if __name__ == "__main__":
    data = read(sys.argv[1])
    bounds, C, H = head(data, top=int(sys.argv[2]))
    i, j = map(int, sys.argv[3:5])
    jobs = list(C[i, j].items())
    if len(sys.argv) > 5:
        jobs = jobs[: int(sys.argv[5])]
    wc = Path(os.environ["WC"])
    name = wc / f"run-{i}-{j}.in"
    with name.open("w") as f:
        make(f, bounds, data[2][i], data[2][j], jobs)
    print("input", name)
