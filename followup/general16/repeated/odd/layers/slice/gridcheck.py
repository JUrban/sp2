"""Arithmetic, root systems and grid examples for grids.tex."""

from fractions import Fraction as Q
from itertools import combinations
from math import comb


def roots():
    # Dimension, root count, guaranteed clique.
    systems = {}
    for n in range(1, 17):
        systems["A" + str(n)] = (n, n * (n + 1), n + 1)
        if n >= 4:
            systems["D" + str(n)] = (n, 2 * n * (n - 1), n)
    for n, r in [(6, 72), (7, 126), (8, 240)]:
        systems["E" + str(n)] = (n, r, 2)

    for b, k, forced in [(4, 2, {}), (5, 3, {"A1": 16}), (6, 5, {"D4": 4}), (7, 9, {"D8": 2})]:
        n, r = 16, 2 ** (b + 1) - 32
        good = []
        names = [s for s, (d, a, t) in systems.items() if t < k and a + 2 * d < k * 2 * d]

        def extend(i, dim, num, used, n=n, r=r, names=names, good=good):
            if i == len(names):
                if num >= r:
                    good.append(used)
                return
            s = names[i]
            d, a, _ = systems[s]
            extend(i + 1, dim, num, used)
            for m in range(1, (n - dim) // d + 1):
                extend(i + 1, dim + m * d, num + m * a, dict(used, **{s: m}))

        extend(0, 0, 0, {})
        assert good == [forced]
        print("Radical dimension", b, "root count >=", r, "surviving systems", good)
        if b > 4:
            assert sum(systems[s][0] * v for s, v in forced.items()) == 16
        cap = Q(8 - b, 2) if b != 6 else Q(3, 4)
        assert 16 - Q(23, 7) * cap > Q(2**b, k)
        if b == 6:
            assert 14 > Q(2**b, k)
    for n in (4, 8):

        def add(bits):
            z = 0
            for i, b in enumerate(bits):
                if b:
                    z ^= i
            return z

        assert add([1] * n) == 0
        assert {
            add([int(k in (i, j)) for k in range(n)]) for i, j in combinations(range(n), 2)
        } == set(range(1, n))
    # For A1 the allowed parity images of 2K have weight divisible by four.
    assert all(not x.bit_count() % 2 for x in range(1 << 16) if x.bit_count() % 4 == 0)


def levels():
    # Check incidences by enumerating the vertices and flipped bits.
    for c in [1, 3]:
        z = 0
        for p in range(c, 16, 4):
            counts = {}
            for v in range(1 << 16):
                if v.bit_count() != p:
                    continue
                for j in range(16):
                    u = v ^ (1 << j)
                    counts[u] = counts.get(u, 0) + 1
            assert len(counts) == comb(16, p - 1) + comb(16, p + 1)
            assert all(
                a == (17 - p if u.bit_count() == p - 1 else p + 1) for u, a in counts.items()
            )
            z += Q(comb(16, p), max(counts.values()))
        assert z == 1549
        print("Residue", c, "parity half maximum in mass units", z / 256)
        assert z / 256 + 8 + Q(4, 3) + Q(1, 10) < 16
    D = Q(11, 4)
    F = 16 - D
    assert F / 4 > D
    assert 1 / (2 * (F - 8)) < Q(1, 10)
    assert Q(3, 8) * (10 * Q(139, 10) - 128) > Q(21, 10)
    assert 2 * 14 - Q(64, 3) > 3 * 2


def examples():
    # Integer representatives using linear words on 16 coordinates.
    for mask in range(1, 16):
        w = [(a & mask).bit_count() for a in range(16)]
        assert sum(v % 2 for v in w) == 8
        assert sum(v * v for v in w) % 4 == 0
        assert all(sum((v + s) % 2 for v in w) == 8 for s in (0, 1))
    # A singular 4-space in E8/2E8. Use 2e_1 and three independent
    # nonconstant linear functions modulo constants on eight coordinates.
    for mask in range(1, 16):
        w = [(a & mask).bit_count() + 2 * int(a == 0 and mask >= 8) for a in range(8)]
        assert not sum(v * v for v in w) % 4
        # The integer vectors belonging to 2E8 are all even or all odd
        # with sum divisible by four.
        assert len({v % 2 for v in w}) > 1 or sum(w) % 4
    print("Both equality constructions have 15 nonzero classes.")


if __name__ == "__main__":
    roots()
    levels()
    examples()
