"""Independent finite checks for the widest-layer proof. Python 3.10+."""

from collections import Counter
from itertools import combinations

POINTS = range(1, 16)
ALL = (1 << 15) - 1
C = tuple(sum(1 << (i - 1) for i in POINTS if (a & i).bit_count() & 1) for a in range(16))
BLOCKS = tuple(ALL ^ v for v in C[1:])


def coverage():
    assert len(set(C)) == 16 and {v.bit_count() for v in C[1:]} == {8}
    assert {(v ^ w).bit_count() for v, w in combinations(C, 2)} == {8}
    B = Counter()
    types = Counter()
    for x in range(1 << 15):
        masks = [x ^ c for c in C]
        weights = tuple(sorted(v.bit_count() for v in masks))
        k = weights[0]
        n = weights.count(k)
        incidence = [sum(v >> (i - 1) & 1 for v in masks if v.bit_count() == k) for i in POINTS]
        types[k, n] += 1
        if k == 4 and n == 1:
            nx = [sum(v >> (i - 1) & 1 for v in masks if v.bit_count() == 6) for i in POINTS]
            assert Counter(zip(incidence, nx)) == {(1, 2): 3, (1, 0): 1, (0, 3): 8, (0, 2): 3}
            for v in masks:
                if v.bit_count() == 6:
                    assert Counter((incidence[i], nx[i]) for i in range(15) if v >> i & 1) == {
                        (1, 2): 1,
                        (0, 3): 4,
                        (0, 2): 1,
                    }
        if k == 5:
            assert n >= 3
        if k == 6:
            assert (n == 10 and set(incidence) == {4} and weights[-1] == 10) or (
                n == 7 and 14 in weights
            )
        if k == 7:
            assert ALL in masks
        assert k <= 7
        j = x.bit_count()
        z = sum(x & b == b for b in BLOCKS)
        B[j] = max(B[j], z)
        assert 3 * z <= 5 * max(0, j - 6)
    print("minimum weight, multiplicity, number of integer parity masks")
    for (k, n), mass in sorted(types.items()):
        print(k, n, mass)
    print("block maxima", *[B[k] for k in range(16)])


def checks():
    # A bent word on four bits. Its distance class realizes the slip.
    y = sum(1 << (i - 1) for i in POINTS if ((i & 3) == 3) ^ ((i & 12) == 12))
    assert y.bit_count() == 6
    assert Counter((y ^ v).bit_count() for v in C) == {6: 10, 10: 6}
    assert Counter((y ^ ALL ^ v).bit_count() for v in C) == {5: 6, 9: 10}
    print("slip", tuple(i for i in POINTS if y >> (i - 1) & 1))
    # Contact numbers from supports and sign choices.
    within = 4 * 105 + 15 * 128
    one = 15 * 64
    two = 2 * 15
    assert within + 2 * (one + two) == 4320
    print("layers", within, one, two)

    # A nonlattice unit-spaced stack. In the integral 16D model its sum
    # constraint changes by two on odd layers whose first horizontal bit is odd.
    def f(bits):
        return (bits & 3) == 3

    rm = C + tuple(ALL ^ x for x in C)
    rm = tuple((v << 1) | (v.bit_count() & 1) for v in rm)
    assert len(set(rm)) == 32 and all(v.bit_count() % 8 == 0 for v in rm)
    e = C[1] << 1
    u = e ^ 65535
    assert e in rm and u in rm and not f(e) and not f(u) and f(e ^ u)
    print("nonadditive masks", hex(e), hex(u), hex(e ^ u))
    a, b = u, C[3] << 1
    assert (a & b).bit_count() == 4
    for x in rm:

        def displacement(c):
            z = c & ~(a & b)
            neg = z & -z if f(x ^ c) != f(x) else 0
            return [(c >> i & 1) - 2 * (neg >> i & 1) for i in range(16)]

        v, w = displacement(a), displacement(b)
        for z, c in [(v, a), (w, b)]:
            assert sum(z) % 4 == 2 * (f(x ^ c) ^ f(x))
        assert sum((r - s) ** 2 for r, s in zip(v, w)) == 8
        assert (sum(v) - sum(w)) % 4 != 2 * (f(x ^ a ^ b) ^ f(x))
    print("nonlattice contact patches", len(rm), "of", len(rm))


if __name__ == "__main__":
    coverage()
    checks()
