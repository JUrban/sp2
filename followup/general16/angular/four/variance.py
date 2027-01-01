"""A scalar pair-indexed obstruction, from an ordinary variance."""

import sys
from fractions import Fraction
from integral import read, schur


def risk(path):
    N, B, t, Q = read(path)
    m = len(t)
    C = [[0] * m for _ in range(m)]
    H = sum(Q.values())
    for (i, j, k, l, o, s), w in Q.items():
        C[i][i] += 2 * w
        C[i][j] += 4 * (N - 2) * w
        C[i][s] += (N - 2) * (N - 3) * w
    assert sum(map(sum, C)) == H * N * (N - 1)
    assert [list(a) for a in zip(*C)] == C
    bad = []
    for i in range(m):
        d = Fraction(C[i][i], H) - Fraction(sum(C[i]) ** 2, H**2 * N * (N - 1))
        if d < 0:
            bad.append((i, t[i], d))
    print("N", N, "negative scaled variances", len(bad))
    for k, t0, d in bad:
        print("product", Fraction(t0, B), "variance / (N(N-1))", d, "<=", (d * 1000 // 1), "/ 1000")
    if not bad:
        print("matrix lower pivot", schur(C))
    return bad


if __name__ == "__main__":
    for p in sys.argv[1:]:
        risk(p)
