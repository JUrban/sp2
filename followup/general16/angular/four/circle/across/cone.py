"""Exact copositivity for the stronger three-mark cap comparisons."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tangent import *
from capspan import psd


def negative(M, V, E, S):
    # For minimal support, look for positive y_i=m_i(l_i.z-1) of sum at most 1.
    a, b, c, d, e, f = M
    U = (d * f - e * e, c * e - b * f, b * e - c * d, a * f - c * c, b * c - a * e, a * d - b * b)
    den = a * U[0] + b * U[1] + c * U[2]
    if den == 0:
        return False
    r, s, t = V
    x = r * U[0] + s * U[1] + t * U[2]
    y = r * U[1] + s * U[3] + t * U[4]
    z = r * U[2] + s * U[4] + t * U[5]
    if den < 0:
        den, x, y, z = -den, -x, -y, -z
    cost = 0
    for (u, v, w), m in E:
        h = u * x + v * y + w * z - den
        if h <= 0:
            return False
        cost += h * m
    return cost <= S * den


def test(T, labels, S, B, n):
    D, P, A = caseset(T, labels, S, B)
    P = [(v, w * (n - 3)) for v, w in P]
    a, b, c = T
    G = tuple(-B * S * i for i in [B, a, b, B, c, B])
    R = []
    H = []
    for (x, y, z), m in P:
        H.append(tuple(2 * m * t for t in (x * x, x * y, x * z, y * y, y * z, z * z)))
        R.append((2 * m * x, 2 * m * y, 2 * m * z))
    fail = []
    tested = set()

    def solve(C, M, U, L, w):
        if w not in tested:
            tested.add(w)
            if L and negative(M, U, L, S):
                fail.append(tuple(v for v, _ in L))
        for k, i in enumerate(C):
            solve(
                C[:k],
                tuple(x + y for x, y in zip(M, H[i])),
                tuple(x + y for x, y in zip(U, R[i])),
                L + [P[i]],
                w | (1 << i),
            )

    stats = [0, 0]
    for C in cliques(A):
        if not C:
            continue
        stats[0] += 1
        L = [
            [(D * P[i][1] * S if i == j else 0) - max(A[i][j], 0) * P[i][1] * P[j][1] for i in C]
            for j in C
        ]
        try:
            schur(L)
        except AssertionError:
            stats[1] += 1
            solve(sorted(C), G, (0, 0, 0), [], 0)
    return stats + [len(tested), len(fail)], fail


def verify(p, n=None):
    data = read(p)
    N, B, t, Q = data
    n = n or N
    cases, W = conditional(data)
    tot = [0] * 4
    for T, V in sorted(cases.items()):
        s, fail = test(T, V, W[T], B, n)
        tot = [x + y for x, y in zip(tot, s)]
        if fail:
            print("fails comparison", T, s, fail[0], flush=True)
    print("counts", tot, flush=True)
    if not tot[-1]:
        print("PASS projected cap tests for", 2 * n, "directions")
    return not tot[-1]


if __name__ == "__main__":
    assert verify(sys.argv[1], *map(int, sys.argv[2:]))
