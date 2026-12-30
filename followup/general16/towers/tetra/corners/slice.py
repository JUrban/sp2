"""Independent check by clipping the ordered simplex, with exact rationals."""

from fractions import Fraction as Q


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def rank(rows):
    basis = {}
    for x in rows:
        a = list(x)
        for j, b in basis.items():
            if a[j]:
                k = a[j]
                a = [t - k * s for t, s in zip(a, b)]
        for j, k in enumerate(a):
            if k:
                basis[j] = [Q(t, k) for t in a]
                break
    return len(basis)


def clip(data):
    n = 16
    unit = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    constraints = [(unit[0], 2)]  # implied by each case
    for i in range(1, n):
        constraints.append((tuple(u - v for u, v in zip(unit[i], unit[i - 1])), 0))
    constraints.append((tuple(-u for u in unit[-1]), 0))
    V = {tuple([Q(2)] * i + [Q(0)] * (n - i)) for i in range(n + 1)}
    for support in data:
        row = tuple(int(i + 1 in support) for i in range(n))
        slack = {v: 2 - dot(v, row) for v in V}
        stay = {v for v in V if slack[v] >= 0}
        # Every new vertex lies on an old edge. Its ends are
        # on at least 15 linearly independent common tight planes.
        tight = {
            v: frozenset(i for i, (r, b) in enumerate(constraints) if dot(v, r) == b) for v in V
        }
        for v in V:
            if slack[v] <= 0:
                continue
            for w in V:
                if slack[w] >= 0:
                    continue
                both = tight[v] & tight[w]
                if len(both) < n - 1 or rank([constraints[i][0] for i in both]) != n - 1:
                    continue
                b = slack[v] / (slack[v] - slack[w])
                stay.add(tuple(x + b * (y - x) for x, y in zip(v, w)))
        V = stay
        constraints.append((row, 2))
    norms = {x: dot(x, x) for x in V}
    best = max(norms.values())
    top = {x for x, y in norms.items() if y == best}
    assert top == {(2,) + (0,) * 15, (1,) * 4 + (0,) * 12, (Q(1, 2),) * 16}
    gap = max(y for y in norms.values() if y < best)
    assert gap <= Q(63, 16)
    for x in V:
        for y in top:
            assert 4 - dot(x, y) >= 0
            assert 4 * (4 - dot(x, y)) ** 2 >= norms[x] + 4 - 2 * dot(x, y)
    print("vertices", len(V), "max", best, "next", gap, "all slopes pass")


if __name__ == "__main__":
    assert __debug__
    for C in [
        [(1, 2, 5, 16), (1, 2, 7, 14), (1, 2, 8, 13)],
        [(1, 4, 5, 16), (1, 2, 7, 16), (1, 2, 11, 12), (1, 5, 6, 15)],
        [(1, 2, 10, 15), (1, 3, 5, 16), (1, 3, 7, 14), (1, 3, 8, 13)],
    ]:
        clip(C + [(4, 6, 8, 9)])
