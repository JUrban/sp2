"""Exact tests of the weighted determinant formula. Standard-library Python 3.10+."""

from itertools import combinations, product
from fractions import Fraction


def det(A):
    a = [list(r) for r in A]
    n = len(a)
    sign = last = 1
    for j in range(n):
        pos = next((k for k in range(j, n) if a[k][j]), None)
        if pos is None:
            return 0
        if pos != j:
            sign = -sign
            a[pos], a[j] = a[j], a[pos]
        t = a[j][j]
        for k in range(j + 1, n):
            for l in range(j + 1, n):
                v = a[k][l] * t - a[k][j] * a[j][l]
                assert v % last == 0
                a[k][l] = v // last
            a[k][j] = 0
        last = t
    return sign * last


def moment(rows):
    # Rows (weight, incidence with one vertex per component removed, period jump)
    n = len(rows[0][1]) + len(rows[0][2])
    T = [[0] * n for _ in range(n)]
    for w, c, x in rows:
        a = c + x
        for i, v in enumerate(a):
            if v:
                for j, u in enumerate(a):
                    T[i][j] += w * v * u
    l = len(rows[0][1])
    return det(T), det([row[:l] for row in T[:l]])


def small():
    # Dimension two. A triangle with two extra edges, a loop and an isolated vertex.
    rows = [
        (3, (-1, 1), (0, 0)),
        (5, (0, -1), (0, 1)),
        (2, (1, 0), (1, 0)),
        (7, (-1, 1), (1, 1)),
        (6, (0, -1), (0, -1)),
        (3, (0, 0), (-1, 0)),
    ]

    def count(k):
        total = 0
        for subset in combinations(rows, k):
            w = 1
            for u, _, _ in subset:
                w *= u
            total += w * det([(c + x)[:k] for u, c, x in subset]) ** 2
        return total

    V = moment(rows)
    assert V == (count(4), count(2))
    print("Toy graph", *V)


I = range(16)


def unpack(b):
    return [(b >> i) & 1 for i in I]


def syndrome(b):
    # Extended Hamming check plus equality of coordinates 0 and 1.
    v = 0
    for i in I:
        if b >> i & 1:
            v ^= i + 16 + (32 if i < 2 else 0)
    return v


def mask(pos):
    return sum(1 << i for i in pos)


def periods():
    for P in combinations(I, 6):
        dual = {syndrome(mask(z)): z for k in range(7) for z in combinations(P, k)}
        if len(dual) == 64:
            break
    assert len(dual) == 64
    F = [i for i in I if i not in P]
    B = [[0] * 16 for _ in I]
    for i in P:
        B[i][i] = 2
    for j in F:
        B[j][j] = 1
        for i in dual[syndrome(1 << j)]:
            B[i][j] = 1
    assert abs(det(B)) == 64

    def coords(y):
        x = list(y)
        for i in P:
            v = y[i] - sum(B[i][j] * y[j] for j in F)
            assert v % 2 == 0
            x[i] = v // 2
        return tuple(x)

    return coords


def vectors(c, diff):
    # Class c occurs in one layer. diff is the change in layer type.
    if diff:
        for b in c:
            yield [diff * (1 - 2 * v) for v in unpack(b)]
    else:
        if 0 in c:
            for i in I:
                for u in (-4, 4):
                    yield [u * int(i == j) for j in I]
        for b in c:
            if b.bit_count() == 4:
                p = [i for i in I if b >> i & 1]
                for signs in product([-2, 2], repeat=4):
                    y = [0] * 16
                    for i, s in zip(p, signs):
                        y[i] = s
                    yield y


def example(other):
    coords = periods()
    kernel = [b for b in range(2**16) if syndrome(b) == 0]
    assert len(kernel) == 1024
    a = mask([0, 2, 4, 6])
    b = mask([1, 2, 4, 6]) if other else a
    assert syndrome(a) == 32 and syndrome(b) == 32 + int(other)
    base = [0, a, 0, b]
    sites = [[2 * v + (i // 2) for v in unpack(y)] for i, y in enumerate(base)]
    # All coordinates in sites and vec are doubled.
    rows = []
    edges = set()
    for i, p in enumerate(sites):
        x = []
        for j, q in enumerate(sites):
            c = [u ^ base[i] ^ base[j] for u in kernel]
            for vec in vectors(c, j // 2 - i // 2):
                assert sum(v * v for v in vec) == 16
                x.append(vec)
                if i > j or (i == j and next(v for v in vec if v) < 0):
                    continue
                t = [p[k] + vec[k] - q[k] for k in I]
                assert all(v % 2 == 0 for v in t)
                jump = coords([v // 2 for v in t])
                edges.add((i, j, jump))
                rows.append((1, tuple(int(j == k) - int(i == k) for k in range(3)), jump))
        assert len(x) == len(set(map(tuple, x))) == 4320
        assert all(sum(a) == 0 for a in zip(*x))
        S = [[sum(v[j] * v[k] for v in x) for j in I] for k in I]
        assert all(S[j][k] == 4320 * int(j == k) for j in I for k in I)
    assert len(rows) == len(edges) == 8640
    U, T = moment(rows)
    assert 4**2 * Fraction(U, T * len(rows) ** 16) == Fraction(1, 2**40)
    print("Four orbits", "two codes" if other else "one code", len(rows), "edges")
    print("  U", U)
    print("  T", T)
    print("  m^2 det D = 2^(-40)")


if __name__ == "__main__":
    small()
    example(False)
    example(True)
    print("PASS")
