"""Verify the finite inequalities for d+4 centers, 4<=d<=16. Run python3 -ISB check.py."""

from itertools import combinations
from fractions import Fraction as Q
from math import lcm


def require(test):
    if not test:
        raise ArithmeticError("failed check")


def div(x, y):
    q, r = divmod(x, y)
    require(r == 0)
    return q


def deletion():
    for d in range(4, 17):
        m = d + 4
        low = min(3, 2 + Q(8, d) + Q(4, d * d))
        s = Q(4001, 1000)
        require(s - low <= Q(149, 100))
        require((4 * (s - low) - 2) / m - 4 * s / (m * m) <= Q(4, 25))
    print("Deletion bounds passed for dimensions 4 through 16.")


def domain(kind):
    # Variables are 1000 times the four deficits and, when kind>=0,
    # 1000 times the weight of the designated edge. The first 'kind'
    # pairs are the ones it meets.
    n = 4 + int(kind >= 0)
    rows = []

    def add(a, b):
        rows.append(tuple(a) + (b,))

    for i in range(4):
        add([int(i == j) for j in range(n)], 1001)
        add([-int(i == j) for j in range(n)], 160)
    for i in range(3):
        if i + 1 != kind:
            add([int(i == j) - int(i + 1 == j) for j in range(n)], 0)
    add([1] * 4 + [0] * (n - 4), 1202)
    if kind < 0:
        add([1] * 4, 601) if kind == -2 else add([-1] * 4, -601)
        for i in range(4):
            add([-1 - 2 * int(i == j) for j in range(4)], 0)
            add([-3 + 2 * int(i == j) for j in range(4)], 0)
    else:
        add([0, 0, 0, 0, -1], -601)
        add([-1, -1, -1, -1, 1], 0)
        for i in range(kind):
            add([-int(i == j) for j in range(4)] + [1], 500)
        if kind == 0:
            for i in range(4):
                add([int(i == j) for j in range(4)] + [1], 1001)
        else:
            add([int(j < kind) for j in range(4)] + [1], kind * 1000 + 1)
    return rows


def solve(active):
    # Gaussian elimination with integer row operations, followed by
    # exact diagonal division. Return None if the rows are dependent.
    mat = list(map(list, active))
    n = len(mat)
    for i in range(n):
        pos = next((j for j in range(i, n) if mat[j][i]), None)
        if pos is None:
            return
        mat[i], mat[pos] = mat[pos], mat[i]
        p = mat[i]
        for j in range(n):
            if j != i and mat[j][i]:
                q = mat[j]
                mat[j] = [p[i] * a - q[i] * b for a, b in zip(q, p)]
    return tuple(Q(row[-1], row[i]) for i, row in enumerate(mat))


def vertices(kind):
    rows = domain(kind)
    found = set()
    for active in combinations(rows, len(rows[0]) - 1):
        p = solve(active)
        if p is None or p in found:
            continue
        if all(sum(a * x for a, x in zip(row, p)) <= row[-1] for row in rows):
            found.add(p)
    require(len(found) > 0)
    for p in sorted(found):
        scale = lcm(*(x.denominator for x in p))
        v = [div(scale * x.numerator, x.denominator) for x in p]
        yield 1000 * scale, v


def residuals(kind, T, v):
    # Label the pairs (0,1), (2,3), (4,5), (6,7), followed by 12 singles.
    D = sum(v[:4])
    if kind < 0:
        yield []
        if not D:
            return
        x = min(div(601 * T, 1000), D)
        # Flip within pairs and permute singles to place the first edge.
        first_edges = (
            list(combinations(range(0, 8, 2), 2)) + [(i, 8) for i in range(0, 8, 2)] + [(8, 9)]
        )
    else:
        x = v[-1]
        first_edges = [[(8, 9), (0, 8), (0, 2)][kind]]
    for first in first_edges:
        yield [(first, x)]
        if x == D:
            continue
        for e in combinations(range(20), 2):
            if e != first and not (e[1] < 8 and e[0] // 2 == e[1] // 2):
                yield [(first, x), (e, D - x)]


def matrices(T, delta, es, alpha):
    # H is the complementary form times rT. K represents T sqrt(2)
    # times the cross term before centering. B16 is 16 T times the
    # weighted trace of the first block.
    D = sum(delta)
    w = sum(v for e, v in es if e[1] < 8)
    a = [-1, -1, -1, 3]
    b = sum(delta[i] * a[i] ** 2 for i in range(4))
    b -= sum(v * a[i // 2] * a[j // 2] for (i, j), v in es if j < 8)
    B16 = 4 * (3 * D + w) + alpha * b
    require(all(x < 2 * T for x in delta))
    ids = {i for e, _ in es for i in e}
    pairs = sorted({i // 2 for i in ids if i < 8})
    singles = sorted(i for i in ids if i >= 8)
    r = 12 - len(singles)
    n = 1 + len(pairs) + len(singles)
    # Coordinates are u, active differences and active singles.
    H = [[0] * n for _ in range(n)]
    K = [[2 * x] + [0] * (n - 1) for x in delta]
    cols = {}
    H[0][0] = 2 * (D - div(T, 1000))
    total = [8] + [0] * len(pairs) + [1] * len(singles)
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
            if start < 8:
                for i, u in cols[end]:
                    K[start // 2][i] -= weight * u
    sums = list(map(sum, zip(*K)))
    G = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            H[i][j] = r * H[i][j] + T * total[i] * total[j]
            G[i][j] = (
                16 * sum(row[i] * row[j] for row in K)
                - 4 * sums[i] * sums[j]
                + alpha * (4 * K[-1][i] - sums[i]) * (4 * K[-1][j] - sums[j])
            )
    return H, G, r, B16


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
    deletion()
    total = 0
    for kind in range(-2, 3):
        low = (1, 1)
        number = count = 0
        for T, v in vertices(kind):
            number += 1
            for es in residuals(kind, T, v):
                H, G, r, B16 = matrices(T, v[:4], es, 2 if kind < 0 else 0)
                det, tr = determinant(H, G)
                require(tr >= 0 and det > 0)
                if sum(v[:4]) == 0:
                    require(B16 == 0 and tr == 0)
                else:
                    # The correction trace equals r tr/(32 T det).
                    den = 2 * B16 * det
                    num = den - r * tr
                    require(den > 0 and 24 * num > den)
                    if num * low[1] < den * low[0]:
                        low = num, den
                count += 1
        print("domain", kind, number, "vertices", count, "tests, minimum relative slack", Q(*low))
        total += count
    print("All", total, "tests pass. Each nonzero case has relative slack greater than 1/24.")


if __name__ == "__main__":
    main()
