"""Second check using the Hamming association scheme separately on each subset."""

from collections import Counter
from math import comb
from fractions import Fraction


# Independent transcription indexed by squared torus distance times two.
ROWS = {
    0: {0: 524288},
    1: {0: 138930},
    2: {0: 98270},
    3: {0: 26787},
    4: {0: 16384, 1: 32768},
    5: {0: 4358, 1: 6186},
    6: {0: 1806, 1: 3630},
    7: {0: 495, 1: 551},
    9: {0: -1, 1: -1, 2: -966},
    10: {0: -42, 1: -74, 2: -186},
    11: {0: -26, 2: -141},
    13: {0: -11, 2: -3, 3: -62},
    14: {0: 4, 1: 5, 2: 14, 3: -3},
    15: {0: -3, 3: -4},
    17: {3: -2},
    18: {2: -1, 3: -2},
}


def kraw(n, k, j):
    if k > n:
        return 0
    return sum((-1) ** i * comb(j, i) * comb(n - j, k - i) for i in range(k + 1))


def term(c, d, a, b):
    # Odd spatial entries cannot overlap odd spectral entries.
    # Choose the odd support first, then the twos among the remaining coordinates.
    if a > 16 - c:
        return 0
    return (2**a) * kraw(16 - c, a, d) * kraw(16 - a, b, c)


def main():
    H = {(s - 4 * b, b): w for s, row in ROWS.items() for b, w in row.items()}
    for (a, b), w in H.items():
        assert 0 <= a <= 16 - b
        if a + 4 * b >= 8 and w > 0:
            assert (a, b) in [(14, 0), (10, 1), (6, 2)]
    rates = lambda s: [Fraction(H.get((s - 4 * b, b), 0), 2**b) for b in range(1 + s // 4)]
    assert max(rates(14)) == 4 and max(rates(10)) == -37
    F = {}
    for c in range(17):
        for d in range(17 - c):
            z = sum(w * term(c, d, a, b) for (a, b), w in H.items())
            assert z >= 0
            assert z >= 2576 or (c + 4 * d in range(16, 65, 8))
            F[c, d] = z
    assert F[0, 0] == 4096 * H[0, 0] == 2**31
    assert min(v for v in F.values() if v > 0) == 2576
    assert list(F.values()).count(0) == 16
    for a, b in F:
        assert sum(z * term(a, b, c, d) for (c, d), z in F.items()) == 4**16 * H.get((a, b), 0)
    print(
        "Zeros by squared numerator",
        sorted(Counter(c + 4 * d for (c, d), v in F.items() if not v).items()),
    )
    print("All checks including Fourier inversion passed")


if __name__ == "__main__":
    assert __debug__
    main()
