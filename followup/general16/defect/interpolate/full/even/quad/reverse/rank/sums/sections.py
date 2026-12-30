"""Second enumeration using a shortest edge and the inverse of the distance matrix."""

from fractions import Fraction as F
from itertools import product, combinations
from collections import defaultdict, Counter
from math import isqrt


def det(M):
    if len(M) == 0:
        return 1
    return sum(
        (-1) ** j * x * det([row[:j] + row[j + 1 :] for row in M[1:]])
        for j, x in enumerate(M[0])
        if x
    )


def minor(M, i, j):
    return [z[:j] + z[j + 1 :] for z in M[:i] + M[i + 1 :]]


def adj(M):
    return [[(-1) ** (i + j) * det(minor(M, i, j)) for j in range(len(M))] for i in range(len(M))]


def bases(n):
    pairs = list(combinations(range(n), 2))
    for k in range(2, 8):
        for tail in product(range(k, 8), repeat=len(pairs) - 1):
            A = [[0] * n for _ in range(n)]
            for (i, j), a in zip(pairs, (k, *tail)):
                A[i][j] = A[j][i] = -a
            # Only order the two ends of the first edge, then the remaining base points.
            if A[0][2:] < A[1][2:] or n == 4 and (A[0][2], A[1][2]) < (A[0][3], A[1][3]):
                continue
            # Strict positivity on the differences from the last point.
            D = [[A[i][j] - A[i][-1] - A[j][-1] for j in range(n - 1)] for i in range(n - 1)]
            if any(det([row[:m] for row in D[:m]]) <= 0 for m in range(1, n)):
                continue
            B = adj(A)
            b = [sum(row) for row in B]
            R = -det(A)
            d = sum(b)
            if 16 * R > 63 * d:
                continue
            assert R > 0 and d > 0
            yield k, B, b, R, d


def extensions(n, k, B, b, R, d):
    # A is minus half the matrix of squared distances. B is its adjugate.
    # d=sum(B); squared circumradius R/d. Inner products are scaled by R*d.
    groups = defaultdict(list)
    on = []
    for V in product(range(-7, 1 - k), repeat=n):
        a = sum(p * q for p, q in zip(V, b))
        square = (-2 * a - R) * R
        if square <= 0:
            continue
        # The barycentric coefficients of the horizontal projection sum to zero.
        u = [a * s - d * sum(x * z for x, z in zip(V, c)) for s, c in zip(b, B)]
        vert = square - sum(x * z for x, z in zip(u, V))
        if vert < 0:
            continue
        prod = -(a + R) * R
        row = (V, square, u, vert, prod, 1)
        if vert == 0:
            if prod == 0:
                on.append(row)
        elif n == 4 and 16 * prod * prod <= R * (63 * d - 16 * R) * vert:
            level = F(prod * prod, vert)
            groups[level].append(row)
            if not prod:
                groups[level].append((*row[:-1], -1))
    return on, groups


def linked(x, y, G, S, k):
    V, P, _, z, t, e = x
    _, Q, U, Z, T, E = y
    val = P + Q - 2 * sum(u * v for u, v in zip(U, V))
    if G:
        val -= F(2 * t * T, G)
    else:
        r = isqrt(Z * z)
        if r * r != Z * z:
            return False
        val -= 2 * r * e * E
    return val in {2 * S * i for i in range(k, 8)}


def exists(vertices, g, S, k, need):
    # Delete all vertices of degree below need-1. Branch at the largest degree.
    if len(vertices) < need:
        return False
    if need == 1:
        return True
    a = [set() for _ in vertices]
    for i, j in combinations(range(len(vertices)), 2):
        if linked(vertices[i], vertices[j], g, S, k):
            a[i].add(j)
            a[j].add(i)

    def grow(ids, l):
        if not l:
            return True
        while len(ids) >= l:
            cand = sorted(((len(ids & a[i]), i) for i in ids), reverse=True)
            if cand[-1][0] < l - 1:
                ids = {i for d, i in cand if d >= l - 1}
                continue
            h = cand[0][1]
            if grow(ids & a[h], l - 1):
                return True
            ids.remove(h)
        return False

    return grow(set(range(len(vertices))), need)


def main(n):
    counts = Counter()
    for args in bases(n):
        k, _, _, R, d = args
        S = R * d
        h = 4 - F(R, d)
        on, group = extensions(n, *args)
        if n == 3:
            limit = 4 if h in [F(1, 2), 1, F(3, 2), 2] else 3
        else:
            limit = 8 if h in [F(1, 2), 1] else 7 if h == F(2, 5) else 6 if h <= 2 else 4
        assert not exists(on, 0, S, k, limit + 1 - n)
        counts["bases"] += 1
        for g, V in group.items():
            H = h - g / S
            assert F(1, 16) <= H <= 3
            limit = 13 if H == F(2, 5) else 12 if H <= 1 else 10 if H <= F(8, 5) else 9
            assert not exists(V + on, g, S, k, limit + 1 - n)
            counts["extensions"] += 1
            counts["searches"] += int(len(on) + len(V) + n > limit)
    print(n, sorted(counts.items()))


if __name__ == "__main__":
    assert __debug__
    main(3)
    main(4)
    print("PASS")
