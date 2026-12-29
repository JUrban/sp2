"""Whole-number vertex checks for 21 points in dimension 16. Run python3 -ISB check.py."""

from itertools import combinations, permutations
from fractions import Fraction


T = 9000
P = 5
N = 21
BUDGET = T * 105 // 100
START = T * 3 // 4
STOP = T * 9 // 10


def require(test):
    if not test:
        raise ArithmeticError("failed check")


def div(x, y):
    q, r = divmod(x, y)
    require(r == 0)
    return q


def is_link(e):
    return e[1] < 2 * P


def vertices():
    # The first edge is moved to one of three positions.
    # Retain ALL possible second edges and ordered choices of h,k.
    yield "only g", [], div(5 * BUDGET, 9), False
    edges = [e for e in combinations(range(N), 2) if not is_link(e) or e[0] // 2 != e[1] // 2]
    require(len(edges) == 205)
    for first in [(0, 2), (0, 10), (10, 11)]:
        for x, charge, name in [(START, False, "small"), (STOP, is_link(first), "large high")] + (
            [(START, True, "large low")] if is_link(first) else []
        ):
            rem = BUDGET - x
            base = [(first, x)]
            yield name, base, 0, charge
            yield name, base, div(5 * rem, 9), charge
            for second in edges:
                if second != first:
                    yield name, base + [(second, rem)], 0, charge


def matrices(es, g, h, k, correction):
    """H is T times the complementary form, then multiplied by r.
    K is the coefficient array before centering, times T sqrt(2).
    G is 5 times K^t (I-J/5) K.
    """
    D = sum(b for _, b in es) + g
    w = 0
    ell = [0] * P
    for e, b in es:
        if is_link(e):
            w += b
            for i in e:
                ell[i // 2] += b
    A = 4 * D + w
    delta = [div(A * (4 * (i == h) + (i == k)) - D + w - P * ell[i], P * 3) for i in range(P)]
    require(sum(delta) == D and all(x < 2 * T for x in delta))
    ids = {i for e, _ in es for i in e}
    pairs = sorted({i // 2 for i in ids if i < 10})
    singles = sorted(i for i in ids if i >= 10)
    r = 11 - len(singles)
    n = 1 + len(pairs) + len(singles)
    # Coordinates are u, active differences and active singles.
    H = [[0] * n for _ in range(n)]
    K = [[2 * x] + [0] * (n - 1) for x in delta]
    cols = {}
    H[0][0] = 2 * (D - div(T, 1000))
    total = [10] + [0] * len(pairs) + [1] * len(singles)
    for c, a in enumerate(pairs, 1):
        H[c][c] = 2 * (2 * T - delta[a])
        cols[2 * a] = [(0, 1), (c, 1)]
        cols[2 * a + 1] = [(0, 1), (c, -1)]
    for c, i in enumerate(singles, 1 + len(pairs)):
        H[c][c] = T
        cols[i] = [(c, 1)]
    for (a, b), weight in es:
        for i, u in cols[a]:
            for j, v in cols[b]:
                H[i][j] -= weight * u * v
                H[j][i] -= weight * u * v
        for start, end in [(a, b), (b, a)]:
            if start < 10:
                for i, u in cols[end]:
                    K[start // 2][i] -= weight * u
    sums = list(map(sum, zip(*K)))
    G = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            H[i][j] = r * H[i][j] + T * total[i] * total[j]
            G[i][j] = 5 * sum(row[i] * row[j] for row in K) - sums[i] * sums[j]
    charge = delta[0] + delta[1] - START if correction else 0
    return H, G, r, A, charge


def determinant(H, G):
    """Compute det(H+t G) through degree one and check leading minors.

    Fraction-free elimination with a pair of integers per entry. Return
    the constant and linear term, whose ratio gives trace(H^{-1} G).
    """
    n = len(H)
    d, e = 1, 0
    for l in range(n):
        a, b = H[l][l], G[l][l]
        require(a > 0)
        for i in range(l + 1, n):
            for j in range(l + 1, n):
                c = div(a * H[i][j] - H[i][l] * H[l][j], d)
                f = div(
                    b * H[i][j] + a * G[i][j] - G[i][l] * H[l][j] - H[i][l] * G[l][j] - e * c, d
                )
                H[i][j], G[i][j] = c, f
        d, e = a, b
    return d, e


def main():
    report = {}
    total = 0
    for name, es, g, correction in vertices():
        for h, k in permutations(range(P), 2):
            H, G, r, A, charge = matrices(es, g, h, k, correction)
            d, e = determinant(H, G)
            require(d > 0 and e >= 0 and A > 0)
            # 1 - (trace + correction)/(A/5) > 1/20.
            num, den = (16 * A - 5 * charge) * d - 8 * r * e, 16 * A * d
            require(20 * num > den)
            total += 1
            if name not in report:
                report[name] = [0, 1, 1]
            row = report[name]
            row[0] += 1
            if num * row[2] < den * row[1]:
                row[1:] = num, den
    for name, (count, a, b) in sorted(report.items()):
        print(name, count, "minimum relative slack", Fraction(a, b))
    print("All", total, "tests pass. Each relative slack is greater than 1/20.")


if __name__ == "__main__":
    main()
