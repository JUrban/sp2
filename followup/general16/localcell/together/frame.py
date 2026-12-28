"""The contact decompositions of a second neighbor, in units of 1/sqrt(8)."""

from itertools import combinations
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

sys.path.insert(0, str(Path(__file__).parent.parent))
from coords import inner


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def det(M):
    M = [list(r) for r in M]
    sign = last = 1
    for i in range(len(M) - 1):
        p = next(j for j in range(i, len(M)) if M[j][i])
        if i != p:
            sign = -sign
            M[i], M[p] = M[p], M[i]
        v = M[i][i]
        for j in range(i + 1, len(M)):
            for k in range(i + 1, len(M)):
                u = v * M[j][k] - M[i][k] * M[j][i]
                assert u % last == 0
                M[j][k] = u // last
        last = v
    return sign * M[-1][-1]


def data():
    S, T = inner()
    t = T[0]
    U = [s for s in S if dot(s, t) == 24]
    return S, T, t, U


def check():
    S, T, t, U = data()
    print("second neighbor", t)
    assert len(U) == 72
    assert {tuple(a - b for a, b in zip(t, s)) for s in U} == set(U)
    assert any(dot(s, t) == 8 for s in S)
    sel = (6, 63, 29, 38, 11, 44, 13, 19, 51, 3, 32, 42, 9, 21, 24, 47)
    assert abs(det([U[i] for i in sel])) == 48 * 8**8
    print("16 independent contacts of covolume 48")
    # O is twice the centered projection in the same units.
    O = [tuple(2 * b - a for b, a in zip(s, t)) for s in U]
    D = [[dot(x, y) for y in O] for x in O]
    for i in range(72):
        assert D[i][i] == 80
        assert D[i].count(-80) == 1 and D[i].count(-16) == 35 and D[i].count(16) == 35
    for i in range(16):
        for j in range(16):
            assert sum(p[i] * p[j] for p in O) == 384 * (i == j) - 8 * t[i] * t[j]
    print("36 equiangular lines and frame identity passed")
    candidates = [sum(1 << j for j in J) for J in combinations(range(16), 6)]
    checked = 0
    for i, j in combinations(range(72), 2):
        if D[i][j] != -16:
            continue
        W = [k for k in range(72) if D[i][k] == D[j][k] == -16]
        assert len(W) == 16
        G = [[D[u][v] // 16 for v in W] for u in W]  # twice the Gram matrix
        assert all(sum(row) == 8 for row in G)
        # G^2=8G, hence G acts as 8 on its range.
        assert all(dot(G[r], G[s]) == 8 * G[r][s] for r in range(16) for s in range(r, 16))
        # A six-set having indicator in that range would meet the
        # negative positions of each row in 1 or 3 points.
        masks = [sum(1 << k for k, y in enumerate(row) if y < 0) for row in G]
        for P in candidates:
            for k, m in enumerate(masks):
                if (P & m).bit_count() != 3 - 2 * ((P >> k) & 1):
                    break
            else:
                raise ArithmeticError((i, j, P))
        checked += 1
    assert checked == 1260
    print("oriented negative pairs", checked, "six-sets per pair", len(candidates))
    print("All checks passed.")


if __name__ == "__main__":
    check()
