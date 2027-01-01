"""Dimension-eight determinant and root count. Exhaustion by primitive extensions.

Use Python 3.10+ without -O. No third-party modules or input files.
"""

from fractions import Fraction as Q
from itertools import product
from math import prod
from collections import Counter


def families():
    # Component name, rank, Gram determinant, max norm squared in the
    # chosen dual representatives, number of roots.
    for n in range(1, 9):
        yield f"A{n}", n, n + 1, Q((n + 1) ** 2 // 4, n + 1), n * (n + 1)
    for n in range(4, 9):
        yield f"D{n}", n, 4, Q(n, 4), 2 * n * (n - 1)
    yield "E6", 6, 3, Q(4, 3), 72
    yield "E7", 7, 2, Q(3, 2), 126
    yield "E8", 8, 1, Q(0), 240


def systems(choices, remaining):
    for i, x in enumerate(choices):
        if x[1] <= remaining:
            yield (x,)
            for tail in systems(choices[i:], remaining - x[1]):
                yield (x,) + tail


def gamma(n):
    return Q(2**n, (1, 2, 3, 4, 4, 4, 3, 2, 1)[n])


def cartan(t):
    # Only needed for A components in the table.
    assert all(x[0][0] == "A" for x in t)
    n = sum(x[1] for x in t)
    A = [[2 * int(i == j) for j in range(n)] for i in range(n)]
    a = 0
    for x in t:
        for i in range(a + 1, a + x[1]):
            A[i][i - 1] = A[i - 1][i] = -1
        a += x[1]
    return A


def inverse(G):
    n = len(G)
    A = [list(map(Q, row)) + [Q(i == j) for j in range(n)] for i, row in enumerate(G)]
    det = Q(1)
    for i in range(n):
        assert A[i][i] > 0
        det *= A[i][i]
        A[i] = [x / A[i][i] for x in A[i]]
        for j in range(n):
            if j != i:
                A[j] = [x - A[j][i] * y for x, y in zip(A[j], A[i])]
    assert det.denominator == 1
    return int(det), [row[n:] for row in A]


def representatives(G):
    D, H = inverse(G)
    n = len(G)
    # Choose the least squared norm of the 2^n corner representatives.
    # This need only be an upper bound on the true minimum.
    generators = [[int(a * D) for a in row] for row in H]
    zero = (0,) * n
    seen = {zero}
    queue = [zero]
    for v in queue:
        for a in generators:
            u = tuple((x + y) % D for x, y in zip(a, v))
            if u not in seen:
                queue.append(u)
                seen.add(u)
    assert len(queue) == D
    for v in queue:
        best = None
        for z in product(*[(x, x - D) for x in v]):
            p = tuple(sum(a * b for a, b in zip(z, row)) for row in G)
            assert all(y % D == 0 for y in p)
            w = tuple(y // D for y in p)
            norm = Q(sum(a * b for a, b in zip(z, w)), D)
            if best is None or norm < best[0]:
                best = (norm, w)
        yield best


def extend(G, D, cap, depth, stats):
    n = 8 - len(G)
    assert inverse(G)[0] == D
    if n == 0:
        assert cap == Q(1125, 4) and D == 256
        assert all(x % 2 == 0 for row in G for x in row) and all(G[i][i] % 4 == 0 for i in range(8))
        stats[(depth, D, 0, 0)] += 1
        return
    candidates = list(representatives(G))
    assert len(candidates) == D
    b = max(q for q, w in candidates)
    assert b < 4
    next_dim = []
    for q, w in candidates:
        # A Gram diagonal 6 or more cannot fit in any row of the recursion.
        assert (6 - q) ** n * D > gamma(n) * cap
        if (4 - q) ** n * D <= gamma(n) * cap:
            next_dim.append((q, w))
    stats[(depth, D, b, len(next_dim))] += 1
    for q, w in next_dim:
        D1 = D * (4 - q)
        assert D1.denominator == 1
        A = [row + [z] for row, z in zip(G, w)] + [list(w) + [4]]
        extend(A, int(D1), cap, depth + 1, stats)


def report(name, stats):
    print(name, *[f"D{d} q{a} child{c} x{stats[z, d, a, c]}" for z, d, a, c in sorted(stats)])


def main():
    stats = Counter()
    # With no roots the projection starts with a single shortest vector.
    cap0 = Q(72000, 16**2)
    assert 6**8 > gamma(8) * cap0
    extend([[4]], 4, cap0, 0, stats)
    report("no-roots", stats)
    ranks = Counter()
    for t in systems(list(families()), 8):
        r = sum(x[1] for x in t)
        n = 8 - r
        name = "".join(x[0] for x in t)
        D = prod(x[2] for x in t)
        q = sum(x[3] for x in t)
        f = sum(x[4] for x in t)
        cap = Q(72000, (16 + f) ** 2)
        ranks[r] += 1
        if q >= 4:
            assert name == "A1" * 8 and q == 4 and D == 256
            assert D // 4 * (16 + f) ** 2 == 65536
            print(name, "one possible glue", D // 4)
        elif n == 0:
            score = D * (16 + f) ** 2
            assert score >= 65536
            if D <= cap:
                print(name, "full root lattice", D, score)
        elif (4 - q) ** n * D <= gamma(n) * cap:
            if name == "A1" * 7:
                # The only candidate has all seven half coordinates,
                # lifted squared norm four and projected squared norm 1/2.
                assert n == 1 and D == 128 and D > cap and q == Q(7, 2)
                print(name, "twice the lift gives an extra root after reduction")
                continue
            stats = Counter()
            extend(cartan(t), D, cap, 0, stats)
            report(name, stats)
    print("ranks", sorted(ranks.items()), "total", sum(ranks.values()))


if __name__ == "__main__":
    main()
