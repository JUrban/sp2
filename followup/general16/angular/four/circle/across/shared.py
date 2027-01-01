"""Control the shared endpoint term in all large pair degrees."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import meet
from linecheck import read
from testmarks import signed
from collections import Counter
import integral
from fractions import Fraction as F
from math import isqrt, prod

if not __debug__:
    raise RuntimeError("Enable assertions")


def lower(data, D=52):
    N, B, t, Q = signed(data)
    m = len(t)
    P = Counter()
    T = Counter()
    for (i, j, k, l, r, s), w in Q.items():
        P[i] += w
        T[i, j, k] += w
    H = 1000 * (N - 2)
    R = [B * B - u * u for u in t]
    A = [[[0] * m for i in t] for _ in range(2 * D)]
    tail = [[(P[i] * 12 << 80) * (i == j) for j in range(m)] for i in range(m)]
    for (i, j, k), w in T.items():
        assert w == T[j, i, k]
        if i > j:
            continue
        z = R[i] * R[j]
        u = B * t[k] - t[i] * t[j]
        assert u * u < z
        tail[i][j] -= H * w * integral.bound(15, D, u, z)
        tail[j][i] = tail[i][j]
        x, y = 0, 1
        for h, L in enumerate(A):
            L[i][j] += H * w * y
            x, y = y, (2 * h + 13) * u * y - h * (h + 12) * z * x
    v = integral.schur(tail)
    for h, L in enumerate(A):
        c = 930 if h <= 6 else 330 if h <= 12 else 48 if h <= 18 else 12
        for i in range(m):
            L[i][i] += c * P[i] * R[i] ** h * integral.unit(15, h)
            for j in range(i):
                L[i][j] = L[j][i]
        integral.schur(L)
    print(
        "all shared degrees at 930,330,48,12 per thousand, integral from",
        2 * D,
        "pivot >=",
        1 << (v.bit_length() - 1),
    )


def span(q, P=80):
    a = q + 6
    s = 18 - q
    meet.verify(a, s)
    A = meet.envelope(a, s, P - q)
    classes = [range(7 - q), range(7 - q, 13 - q), range(13 - q, 19 - q)]
    w = [918, 318, 36]
    T = 1000000
    C = [
        [
            min(T, isqrt(sum((A[i][j] * T) ** 2 for i in U for j in V).__floor__()) + 1)
            for V in classes
        ]
        for U in classes
    ]
    L = [
        [(-C[i][j] * w[i] * w[j] + (926 - w[i]) * T * w[i] * (i == j)) for j in range(3)]
        for i in range(3)
    ]
    p = integral.schur(L)
    print("q", q, "p >=", P, "overlap *", T, C, "pivot", p, flush=True)


if __name__ == "__main__":
    lower(read(sys.argv[1]))
    for q in range(7):
        span(q)
