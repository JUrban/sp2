"""Small independent consistency checks with python-flint 0.9.0.
These are tests of the proof, not required for any of the comparisons.
Use the lattice basis in a test frame, with L on the first r axes.
"""

from flint import fmpz_mat as Z, fmpq_mat as Q
import random


def v2(n):
    n = abs(int(n))
    if n == 0:
        return 10**6
    return (n & -n).bit_length() - 1


def heights(B):
    M, q = Q(B).numer_denom()
    N = M.snf()
    return sorted(max(v2(q) - v2(N[i, i]), 0) for i in range(N.nrows()))


def integral(X):
    A, c = Q(X).numer_denom()
    assert c == 1
    return A


def dual(T, r, half):
    # C_0^* or C^* in the M basis, formed directly by row reduction.
    Q0 = integral(Q(T) / (2 if half else 1))
    n = T.nrows()
    h = Z(Q0.tolist() + [[int(i == j) for j in range(n)] for i in range(r)]).hnf()
    return Q(h.tolist()[:n])


def binary_rank(rows):
    space = {}
    for row in rows:
        mask = sum((int(b) % 2) << j for j, b in enumerate(row))
        while mask:
            i = mask.bit_length()
            if i in space:
                mask ^= space[i]
            else:
                space[i] = mask
                break
    return len(space)


def fixture(g, exps, steps):
    n = len(exps)
    T = Z(n, n)
    i = 0
    while i < n:
        w = 1 << exps[i]
        if i + 1 < n and exps[i + 1] == exps[i] and g.randrange(4) == 0:
            T[i, i + 1] = T[i + 1, i] = w
            i += 2
        else:
            T[i, i] = w * g.choice([-1, 1])
            i += 1
    P = Z([[int(i == j) for j in range(n)] for i in range(n)])
    for _ in range(steps):
        i, j = g.sample(range(n), 2)
        c = g.choice([-2, -1, 1, 1, 1])
        for k in range(n):
            P[i, k] = P[i, k] + c * P[j, k]
    return P * T * P.transpose()


def test(T, m, e):
    n = 16
    B = Q(T).inv()
    r = n - m
    D = dual(T, r, False)
    C0 = integral(D.inv().transpose() * T)
    rows = C0.tolist()
    assert binary_rank(rows) == m
    d = binary_rank([row[r:] for row in rows])
    h = n - 2 * m + d
    Y = dual(T, r, True)
    C = integral(Y.inv().transpose() * T)
    assert binary_rank(C.tolist()) == 0
    G0 = D * B * D.transpose()
    G = Y * B * Y.transpose()
    A = Q([row[:r] for row in B.tolist()[:r]])
    val = heights(A)
    assert sum(heights(G0)) == sum(val)
    assert sum(heights(G)) == 2 * r + sum(heights(4 * A))
    assert sum(heights(2 * G0)) == sum(heights(2 * G)) == sum(heights(2 * A))
    weak = any(v2(c) < 3 for row in T.tolist()[r:] for c in row)
    for i in range(1, max(e) + 2):
        assert sum(t >= i for t in val) >= sum(t >= i for t in e) - 2 * m + d + (weak and i == 3)
    if m and all(sum(row[r:]) % 2 == 0 for row in rows):
        xi = Q([[sum(row[j] for row in T.tolist()[r:]) for j in range(n)]])
        a = (xi * B * xi.transpose())[0, 0]
        integral(xi * C.inv() / 2)
        integral(xi * B * C.transpose() / 4)
        assert v2(a) >= 3
        if all(v2(c) >= 3 for c in xi.entries()):
            integral(xi * C.inv() / 4)
            assert v2(a) >= 4
    return m, d, weak


if __name__ == "__main__":
    g = random.Random(310126)
    kinds = set()
    for k in range(768):
        e = (
            sorted(g.choices([2, 3, 4, 5, 6, 9, 13, 16], k=16))
            if k % 4
            else [2 + (k // 4) % 4] * 16
        )
        T = fixture(g, e, g.randrange(0, 37))
        kinds.add(test(T, g.randrange(6), e))
    print("768 random matrices checked")
    for m in range(6):
        for d in range(m + 1):
            for depth in (2, 4):
                T = Z([[int(i == j) * (1 << depth) for j in range(16)] for i in range(16)])
                for i in range(m - d):
                    j = 15 - i
                    T[i, i] = T[j, j] = 0
                    T[i, j] = T[j, i] = 1 << depth
                triple = test(T, m, [depth] * 16)
                assert triple == (m, d, m > 0 and depth == 2)
                kinds.add(triple)
    print("42 structured cases checked")
    assert len(kinds) == 41
    print("Parameters (m,d,weak)", len(kinds))
    print("Dimension pairs", sorted({(m, d) for m, d, _ in kinds}))
