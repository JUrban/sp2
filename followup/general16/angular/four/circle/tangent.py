"""Lift a cap to a projected nonpositive set and test all tangential weights."""

from pathlib import Path

sys_path = str(Path(__file__).resolve().parent)
import sys

sys.path.insert(0, sys_path)
from capspan import read, conditional, marks
from integral import schur


def caseset(T, labels, weight, B):
    det, adj = marks(T, B)
    D = B * det
    assert D > 0 and sum(labels.values()) == weight

    def ip(v, u):
        return 2 * sum(x * y * z for x, row in zip(v, adj) for y, z in zip(u, row)) - D

    P = [(v, w) for v, w in labels.items() if ip(v, v) >= 0]
    P += [(tuple(-i for i in v), w) for v, w in P]
    A = [[ip(v, u) for u, _ in P] for v, _ in P]
    return D, P, A


def cliques(A):
    edges = [0] * len(A)
    for i in range(len(A)):
        for j in range(i):
            r = A[i][j]
            if r >= 0 or r * r <= A[i][i] * A[j][j]:
                edges[i] |= 1 << j
                edges[j] |= 1 << i

    def visit(C, P, X):
        if not P:
            if not X:
                yield C
            return
        pivot = (P | X).bit_length() - 1
        Y = P & ~edges[pivot]
        while Y:
            i = Y.bit_length() - 1
            Y ^= 1 << i
            yield from visit(C + (i,), P & edges[i], X & edges[i])
            P ^= 1 << i
            X |= 1 << i

    yield from visit((), (1 << len(A)) - 1, 0)


def exception(T, V, S):
    assert T == (4, 4, -2)
    assert len({-a + b + c for (a, b, c), _ in V}) == 1
    assert all(abs(-a + b + c) == 4 for (a, b, c), _ in V)
    # The normalized matrix is a Gram matrix of
    # (a/sqrt(32), (b-c)/sqrt(80)). Test all open half planes.
    L = [(a, b - c, z) for (a, b, c), z in V]
    rays = {(e * b, -e * a) for a, b, _ in L if a or b for e in (-1, 1)}
    assert any(x * v - y * u for x, y in rays for u, v in rays)
    for x, y in rays:
        for u, v in rays:
            if x * v - y * u <= 0:
                continue
            if any((a * x + b * y) * (a * u + b * v) < 0 for a, b, z in L):
                continue
            I = [(a, b, z) for a, b, z in L if a * (x + u) + b * (y + v) > 0]

            def ip(x, y, u, v):
                return S * (32 * x * u + 80 * y * v) - sum(
                    z * (a * x + b * y) * (a * u + b * v) for a, b, z in I
                )

            A, B, C = ip(x, y, x, y), ip(u, v, u, v), ip(x, y, u, v)
            assert A > 0 and B > 0 and (C >= 0 or A * B > C * C), (x, y, u, v, A, B, C)


def check(data, n):
    assert n == 2293
    N, B, t, Q = data
    cases, W = conditional(data)
    blocks = 0
    exceptional = 0
    largest = 0
    for T, labels in sorted(cases.items()):
        D, P, A = caseset(T, labels, W[T], B)
        for C in cliques(A):
            if not C:
                continue
            blocks += 1
            largest = max(largest, len(C))
            V = [(P[i][0], P[i][1] * (n - 3)) for i in C]
            if T == (4, 4, -2) and len(C) == 14:
                exception(T, V, W[T])
                exceptional += 1
                continue
            L = [
                [
                    (W[T] * z * D if i == j else 0) - max(0, A[i][j]) * z * w
                    for j, (_, w) in zip(C, V)
                ]
                for i, (_, z) in zip(C, V)
            ]
            schur(L)
    print(
        "triple types",
        len(cases),
        "maximal cliques",
        blocks,
        "largest",
        largest,
        "exceptional",
        exceptional,
    )
    print("PASS projected cap tests for", 2 * n, "directions")


if __name__ == "__main__":
    check(read(sys.argv[1]), 2293)
