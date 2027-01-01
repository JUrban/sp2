"""Independent exact checks of root and binary arithmetic for projected8.
No inputs or third-party packages. Run without -O.
"""

from fractions import Fraction as F
from itertools import product


def matrix(n):
    A = [[F(2 * (i == j)) for j in range(n)] for i in range(n)]
    for i, j in [(0, 1), (0, 2), (2, 3), (0, 4)] + [(k, k + 1) for k in range(4, n - 1)]:
        A[i][j] = A[j][i] = F(-1)
    return A


def inverse(A):
    B = [r + [F(i == j) for j in range(len(A))] for i, r in enumerate(A)]
    det = F(1)
    for i in range(len(B)):
        s = B[i][i]
        assert s > 0
        det *= s
        B[i] = [x / s for x in B[i]]
        for j in range(len(B)):
            if j != i:
                B[j] = [x - B[j][i] * z for x, z in zip(B[j], B[i])]
    return det, [r[len(B) :] for r in B]


def simple_roots(n, A):
    # All roots are conjugate. No model in Cartesian coordinates is needed.
    root = (1,) + (0,) * (n - 1)
    todo = [root]
    seen = {root}
    for r in todo:
        b = [sum(int(x) * y for x, y in zip(row, r)) for row in A]
        assert sum(x * y for x, y in zip(b, r)) == 2
        for i, k in enumerate(b):
            w = r[:i] + (r[i] - k,) + r[i + 1 :]
            if w not in seen:
                todo.append(w)
                seen.add(w)
    return seen


def chambers():
    for n in (6, 7, 8):
        A = matrix(n)
        d, B = inverse(A)
        roots = simple_roots(n, A)
        assert len(roots) == {6: 72, 7: 126, 8: 240}[n]
        assert d == 9 - n
        assert B[-1][-1] == {6: F(4, 3), 7: F(3, 2), 8: F(2)}[n]
        print("E", n, "roots", len(roots), "determinant", d, "end weight", B[-1][-1])
        if n != 7:
            continue
        m = (4, 2, 3, 2, 3, 2, 1)
        assert m in roots and tuple(r[3] for r in B) == m
        r = [F(0)] + [B[i][i] / m[i] ** 2 for i in range(6)]
        t = [F(0)] + [B[i][-1] / m[i] for i in range(6)]
        b = []
        for x, y in zip(r, t):
            assert y <= 1 and x <= 1 and (x < 1 or y == 1)
            s = (1 - y) / (F(3, 2) - y)
            b.append((1 - s) ** 2 * x + 2 * s * (1 - s) * y + s * s * F(3, 2))
        assert b == [F(2, 3), F(5, 6), F(8, 9), F(4, 5), F(3, 4), F(7, 8), F(1)]
        for row in (r, t, b):
            print(" ".join(map(str, row)))


def binary():
    def q(v):
        return (v & (v >> 4) & 15).bit_count() % 2

    def B(x, y):
        return q(x) ^ q(y) ^ q(x ^ y)

    V = range(256)
    H = range(8)
    cosets = [{x ^ c for x in H} for c in (0, 136, 8, 128)]
    top = set().union(*cosets)
    assert sum(map(q, V)) == 120
    assert {v for v in V if all(B(v, x) == 0 for x in H)} == top
    for i, X in enumerate(cosets):
        for j, Y in enumerate(cosets):
            assert {q(x ^ y) for x in X for y in Y} == {int(i ^ j == 1)}
        assert all(sum(q(x ^ y) for x in X) == 4 for y in set(V) - top)
    for x in V:
        if not x:
            continue
        for y in range(1, x):
            if q(x) == q(y) and B(x, y) == 0:
                assert any(q(z) == q(x) and B(x, z) == B(y, z) == 1 for z in V)
    for t, p, s in product(range(1, 9), range(9), range(9)):
        if 64 == 8 * t + 4 * (32 - t - 8 - p - s) and p >= s:
            assert p > 4 and s >= 1
    print("binary cosets, outside degrees, reflection transitivity, path counts OK")


def complement():
    # Dimension to lower bound for the squared covolume of the projection.
    sq = {1: F(2), 2: F(3), 3: F(27, 8)}
    for R, n, h, det in [("D", k, 2 * k - 2, 4) for k in (5, 6, 7)] + [
        ("E", 6, 12, 3),
        ("E", 7, 18, 2),
    ]:
        m = det * sq[8 - n] * (h + 2) ** 2
        assert m > 4 * 257
        print(R, n, "lower square", m)
    assert 8 * F(2, 5) ** 2 + 1 - 2 * F(2, 5) < F(3, 2)
    assert 8 * F(9, 20) + 3 * F(1, 5) < F(9, 2)


if __name__ == "__main__":
    chambers()
    complement()
    binary()
