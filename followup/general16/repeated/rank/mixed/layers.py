"""Rank-two mixed grid. Check the compatible layers on a unimodular row.

Doubled coordinates for E8 roots. Only uses Python standard library.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def det(rows):
    a = [list(map(Q, r)) for r in rows]
    result = Q(1)
    for i, row in enumerate(a):
        result *= row[i]
        for j in range(i + 1, len(a)):
            c = a[j][i] / row[i]
            a[j] = [x - c * y for x, y in zip(a[j], row)]
    return result


def setup():
    basis = [[0] * j + [2] + [0] * (7 - j) for j in range(8)]
    alpha = [[0] * 6 + [-2, -2], [1] + [-1] * 6 + [1], [2, 2] + [0] * 6]
    for j in range(6):
        alpha.append([x - y for x, y in zip(basis[j + 1], basis[j])])
    gram = [[Q(dot(x, y), 4) for x in alpha] for y in alpha]
    assert det([r[1:] for r in gram[1:]]) == 1
    marks = (1, 2, 3, 4, 6, 5, 4, 3, 2)
    assert not any(dot(r, marks) for r in gram)
    edges = [(0, 8), (1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8)]
    for i, r in enumerate(gram):
        assert r[i] == 2
        for j in range(i + 1, 9):
            assert r[j] == -int((i, j) in edges)
    return alpha, gram, marks, edges


def roots():
    E = set()
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            r = [0] * 8
            r[i], r[j] = a, b
            E.add(tuple(r))
    E.update(r for r in product((-1, 1), repeat=8) if r.count(-1) % 2 == 0)
    assert len(E) == 240
    return E


def closure(simple):
    pool = set(map(tuple, simple))
    frontier = list(pool)
    while frontier:
        x = frontier.pop()
        for y in simple:
            c = dot(x, y)
            assert c % 4 == 0
            r = tuple(a - c // 4 * b for a, b in zip(x, y))
            if r not in pool:
                pool.add(r)
                frontier.append(r)
    return pool


def small_orders(alpha, gram):
    E = roots()
    for d, j, h in ((6, 3, 72), (7, 2, 126)):
        R = closure(alpha[1 : d + 1])
        assert R <= E and len(R) == h
        assert det([r[1 : d + 1] for r in gram[1 : d + 1]]) == j
        slots = 10 if d == 6 else 14
        assert 8 * slots <= slots + h
    print("first six and seven nodes give 72 and 126 roots, determinants 3 and 2")
    for k, J, w in (
        (3, {0, 1}, [0] * 7 + [2]),
        (6, {1, 6}, [0] * 4 + [1, 1, 1, 5]),
    ):
        assert sum(w) % 2 == 0
        assert all(dot(w, r) + 2 * k * (i == 0) == 2 * (i in J) for i, r in enumerate(alpha))
        assert dot(w, w) % k != 0
        print("order", k, "exceptional half norm", dot(w, w) // 2, "cannot occur twice")
    # Four of each signed coordinate type in D16 would contradict 12 | |6y|^2.
    assert 4 * sum(i * i for i in range(4)) % 12 == 8
    for i in range(12):
        assert i * i % 12 == min(i % 6, -i % 6) ** 2 % 12


def check():
    alpha, gram, marks, edges = setup()
    small_orders(alpha, gram)

    def longest(i, Z):
        return 1 + max([0] + [longest(j, Z - {j}) for j in Z if (min(i, j), max(i, j)) in edges])

    rows = []
    for mask in range(1, 512):
        Z = {i for i in range(9) if not (mask >> i) & 1}
        J = set(range(9)) - Z
        cost = sum(marks[i] for i in J)
        c = 1 + max([0] + [longest(i, Z - {i}) for i in Z])
        if cost <= 3 and c < 8:
            assert J in ({0, 1}, {0, 8}, {8}, {7})
            assert J != {8} or 3 % cost != 0
        if cost <= 6 and c < 5:
            assert J == {1, 6}
        rows.append((cost, c))
    print("511 deletion sets checked")
    print("order D E reciprocal, layer bound in .001 rounded up")
    for k in range(3, 29):
        if k in (4, 8):
            continue
        d = ceil(Q(16, 1 + k // 2))
        e = min(c for w, c in rows if w <= k)
        if k == 3:
            e = 8
        if k == 6:
            d = e = 5
        charge = Q(256, k * min(d, e))
        if k == 3:
            assert charge <= Q(32, 3)
        elif k == 5:
            assert charge <= Q(256, 25)
        elif k == 6:
            assert charge <= Q(128, 15)
        else:
            assert charge <= Q(19, 2)
            if k % 2 == 0:
                assert charge <= Q(64, 7)
        print(k, d, e, ceil(1000 * charge))
    assert Q(256, 28) == Q(64, 7)


if __name__ == "__main__":
    check()
