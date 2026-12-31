"""Exact continuum verification for charges in the plane of a marked pair."""

from collections import Counter
from fractions import Fraction as Q
import json
from itertools import permutations
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")


def read(path):
    a = json.loads(Path(path).read_text())
    N, C, T = a["size"], a["base"], a["cos"]
    m = len(T)
    assert a["radius"] == [4, 1] and 2 * T[0] == C
    assert all(type(v) is int for v in [N, C] + T)
    assert T == sorted(set(T), reverse=True) and C > 0 and min(T) > -C
    Z = [Counter() for x in T]
    for i, j, k, w in a["orbits"]:
        assert all(type(x) is int for x in [i, j, k, w])
        assert w > 0 and 0 <= i <= j <= k < m
        for p, q, r in permutations([i, j, k]):
            Z[p][T[q], T[r]] += w
    return N, C, T, Z


def plane(C, T, A, M):
    # a*(x+q y), a=1,-1. Products times C are integers.
    stack = [(1, 0), (-1, 0)]
    depth = count = 0
    while stack:
        a, k = stack.pop()
        count += 1
        depth = max(depth, k)
        d = 1 << k
        l = 2 * (abs(a) - d) - d
        r = l + 2
        s = 1 if a > 0 else -1
        # L=(1+2tq+q^2)C^2 d^2 at both ends and middle control
        U, V = d * C + l * T, d * C + r * T
        h = C * C - T * T
        b0 = U * U + l * l * h
        b1 = U * V + l * r * h
        b2 = V * V + r * r * h
        e0 = b0 * M
        e1 = b1 * M
        e2 = b2 * M
        for (u, v), w in A.items():
            x = max(0, s * (u * d + v * l))
            y = max(0, s * (u * d + v * r))
            e0 -= w * max(2 * x * x - b0, 0)
            e1 -= w * max(2 * x * y - b1, 0)
            e2 -= w * max(2 * y * y - b2, 0)
        if min(e0, e1, e2) < 0:
            assert k < 45, (T, a, k, l, r)
            stack.extend([(2 * a, k + 1), (2 * a + s, k + 1)])
    return count, depth


def extra(N, C, t, H):
    S = sum(H.values())
    assert S > 0
    # positive sum and thresholds k>=3
    L = C * (C + t)
    u = Counter()
    for (x, y), w in H.items():
        u[max(x + y, 0) ** 2] += w * (N - 2)
    if t < 0:
        assert sum(w * max(z - L, 0) for z, w in u.items()) <= S * min(L, -15 * C * t)
    else:
        assert all(z <= L for z in u)
    for k in range(3, 18):
        x = sum(w * max((k - 1) * z - k * L, 0) for z, w in u.items())
        assert x <= S * (k - 2) * max((k - 1) * C * C - k * L, 0), (k, "threshold", t)
    return Q(H.get((C // 2, C // 2), 0) * (N - 2), S)


def run(path):
    N, C, T, Z = read(path)
    print(path, N)
    hits = []
    total = deep = 0
    for i, (t, H) in enumerate(zip(T, Z)):
        S = sum(H.values())
        hits.append(extra(N, C, t, H))
        A = Counter({x: y * (N - 2) for x, y in H.items()})
        A[C, t] += S
        A[t, C] += S
        b, d = plane(C, t, A, S)
        total += b
        deep = max(deep, d)
    print(
        "planes",
        len(T),
        "boxes",
        total,
        "max depth",
        deep,
        "shared counts",
        *[round(float(x), 4) for x in hits],
    )


if __name__ == "__main__":
    for p in sys.argv[1:]:
        run(p)
