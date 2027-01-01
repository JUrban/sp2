"""Integer test on both frame directions in every harmonic degree."""

from collections import Counter
import sys
from pathlib import Path
from math import isqrt

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from integral import schur, bound, unit
from paired import moment_data


def audit(path, D=28, detail=False):
    N, B, t, C = moment_data(path)
    m = len(t)
    h = 2 * m
    R = [2 * (B + x) for x in t] + [2 * (B - x) for x in t]
    A = [[[0] * h for _ in range(h)] for k in range(2 * D)]
    tail = [[0] * h for _ in range(h)]
    top = 0
    count = 0
    # i<=j. Reverse both labels by transposing the matrix.
    # Take the x (sum), y (sum to difference), z, and d components.
    for i in range(m):
        for j in range(i, m):
            for loc in range(4):
                if i == j and loc == 2:
                    continue
                a = i + (loc // 2) * m
                b = j + (loc % 2) * m
                z = R[a] * R[b]
                W = Counter()
                for X, w in C[i][j].items():
                    W[X[loc]] += w
                for u, w in W.items():
                    count += 1
                    assert u * u <= z
                    if u * u == z:
                        assert a == b and u > 0
                        tail[a][b] += w << 80
                    else:
                        tail[a][b] -= w * bound(16, D, u, z)
                    x, y = 0, 1
                    for k, L in enumerate(A):
                        L[a][b] += w * y
                        x, y = y, (2 * k + 14) * u * y - k * (k + 13) * z * x
                top = max(top, A[0][a][b])
                tail[b][a] = tail[a][b]
                for L in A:
                    L[b][a] = L[a][b]
    # At even degrees use both directions. The difference is absent
    # at odd degrees. At zero the two directions contribute identically.
    smallest = None
    for k, L in enumerate(A):
        d = m if k % 2 or not k else h
        S = [isqrt(x**k) for x in R]
        U = unit(16, k) * top
        M = [
            [(L[a][b] << 160) // (U * S[a] * S[b]) - d * int(a == b) for b in range(d)]
            for a in range(d)
        ]
        try:
            pivot = schur(M)
        except AssertionError:
            print("failed at degree", k, flush=True)
            raise
        if detail:
            print(k, pivot.bit_length(), flush=True)
        if smallest is None or pivot < smallest:
            smallest = pivot
    print(
        "directions",
        N,
        m,
        "sums",
        count,
        "degrees below",
        2 * D,
        "minimum pivot >=",
        1 << (smallest.bit_length() - 1),
        flush=True,
    )
    p = schur(tail)
    print("absolute comparison pivot >=", 1 << (p.bit_length() - 1), flush=True)


if __name__ == "__main__":
    for name in sys.argv[2:]:
        audit(name, int(sys.argv[1]))
