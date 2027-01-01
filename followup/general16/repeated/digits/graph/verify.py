"""Exact checks for the non-even graph paper. Run with Python 3."""

from fractions import Fraction as Q
from itertools import combinations, product


def arithmetic():
    # m is the square of the norm bound.
    t = Q(38, 5)
    for m, h, loss in [(8, Q(1378, 100), Q(592, 1000)), (4, Q(1489, 100), Q(274, 1000))]:
        assert 16 * (1 - m / t**2) > h
        assert Q(259**2, 1 << 17) < (16 - 2 * t) ** 2
        assert m * h / (h - Q(1, 8)) ** 2 < loss
        assert (1 - t / h) / 8 > Q(1, 20)
        assert Q(259**2, 1 << 25) < Q(1, 20) ** 2
        print("norm squared", m, "core at least", h, "loss below", loss)


def colors():
    # anisotropic Z/4 + Z/2 in diagonal generators, in units of 1/8
    group = list(product(range(4), range(2)))
    for a, b in product([1, 3, 5, 7], [2, 6]):

        def q(x, y):
            return (a * (x[0] - y[0]) ** 2 + b * (x[1] - y[1]) ** 2) % 8

        assert all(q(x, y) != 0 for x, y in combinations(group, 2))
        biggest = max(
            r
            for r in range(1, len(group) + 1)
            for subset in combinations(group, r)
            if all(q(x, y) <= 4 for x, y in combinations(subset, 2))
        )
        assert biggest <= 4
        print("colors", a, b, biggest)


def lines(mod):
    # Work in the character group, checking all pairs and Fourier budgets.
    obj = list(product(*(range(n) for n in mod)))

    def scale(u, k):
        return tuple(a * k % n for a, n in zip(u, mod))

    def add(u, v):
        return tuple((a + b) % n for a, b, n in zip(u, v, mod))

    budget = set()
    pairs = set()
    lines = 0
    for d in obj[1:]:
        seq = []
        while True:
            seq.append(scale(d, len(seq)))
            if scale(d, len(seq)) == obj[0]:
                break
        gens = seq[1::2]
        if min(gens) != d:
            continue
        for x in obj:
            line = [add(x, v) for v in seq]
            if min(line) != x:
                continue
            lines += 1
            for y in line:
                for g in gens:
                    assert (y, g) not in budget
                    budget.add((y, g))
            for y in line[::2]:
                for z in line[1::2]:
                    edge = frozenset((y, z))
                    assert edge not in pairs
                    pairs.add(edge)
    assert len(budget) == len(obj) * (len(obj) - 1) == len(pairs) * 2
    print("moduli", mod, "lines", lines, "pairs", len(pairs), "energies", len(budget))


if __name__ == "__main__":
    arithmetic()
    colors()
    for mod in [(2,), (8,), (16, 4), (2, 2, 2), (4, 4, 2), (8, 4, 2, 2)]:
        lines(mod)
