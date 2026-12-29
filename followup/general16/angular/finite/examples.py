"""Sanity check all constructions by integer coordinates with a common denominator.
This tests the attaining examples and the stress used at two reflections.
It does not prove a lower bound. Run python3 -ISB examples.py.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations


def check(ok):
    if not ok:
        raise ArithmeticError("example fails")


def dist(x, y):
    return sum((a - b) ** 2 for a, b in zip(x, y))


def example(d, m):
    p = m - d
    # Regular simplex in sum-zero coordinates, followed by the extra vertices.
    if p <= 2 or (p == 3 and d >= 9):
        n = min(m, d + 1)
        S = n * d
        pts = [[d * (n * int(i == j) - 1) for i in range(n)] for j in range(n)]
        for i in range(m - n):
            pts.append([-(d + 2) * x // d for x in pts[i]])
        mode = ["simplex", "one", "two"][m - n]
        s = [0, 1 + Q(2, d), 2 + Q(8, d) + Q(4, d * d)][m - n]
    else:
        mode = "matching"
        s = p
        S = 1
        pts = [[int(i == j) for i in range(d)] for j in range(d)]
        pts.extend([[-x for x in pts[i]] for i in range(p)])
    check(len(pts) == m and (len(pts[0]) <= d or all(sum(row) == 0 for row in pts)))
    masses = [sum(row) for row in zip(*pts)]
    moment = sum(dist([m * x for x in point], masses) for point in pts)
    check(Q(moment, m * m * S * S) == m - 1 + Q(2, m) * s)
    weights = {}
    for i, j in combinations(range(m), 2):
        w = Q(dist(pts[i], pts[j]), 2 * S * S) - 1
        check(w >= 0)
        if w:
            weights[i, j] = w
    check(sum(weights.values()) == s)
    if mode == "matching":
        check(set(weights) == {(i, i + d) for i in range(p)})
    elif mode == "two":
        h = Q(2, d)
        Z = [
            [(1 + h) * int(i == j) + int(i == d + 1 + j) - h * int(i <= d) for j in range(2)]
            for i in range(m)
        ]
        for col in zip(*Z):
            check(sum(col) == 0)
            for x in zip(*pts):
                check(sum(a * b for a, b in zip(col, x)) == 0)
        for i, j in combinations(range(m), 2):
            a, b = Z[i]
            c, e = Z[j]
            u = (a + b) * (c + e) + h * (a * c + b * e)
            check(u == 1 if (i, j) in weights else u <= Q(7, 8))
    return mode


if __name__ == "__main__":
    counts = Counter(example(d, m) for d in range(3, 17) for m in range(1, 2 * d + 1))
    print(sum(counts.values()), "attaining examples passed")
    print(*sorted(counts.items()))
    print("Two-reflection dependencies and stress entries passed for dimensions 9 through 16.")
