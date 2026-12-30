"""Exact construction and size check. Uses fractions and quadratics over Q."""

from fractions import Fraction as F
from collections import Counter
from itertools import combinations
from functools import reduce
from operator import xor


def hamming():
    return Counter(
        k for k in range(0, 17, 2) for S in combinations(range(16), k) if reduce(xor, S, 0) == 0
    )


def multiply(x, y):
    return [sum(x[i] * y[j - i] for i in range(j + 1)) for j in range(len(x))]


def power(x, n):
    t = [1] + [0] * (len(x) - 1)
    for _ in range(n):
        t = multiply(t, x)
    return t


def count():
    H = hamming()
    assert sum(H.values()) == 2048 and H[2] == 0
    print("Parity weights", sorted(H.items()))
    even, odd = [0] * 9, [0] * 9
    for i in range(-2, 3):
        (odd if i % 2 else even)[i * i] += 1
    sizes = [0] * 9
    for k, n in H.items():
        term = multiply(power(odd, k), power(even, 16 - k))
        sizes = [x + n * y for x, y in zip(sizes, term)]
    # For each choice of coordinate parities, there is one choice of sign
    # at each allowed absolute half-integer coordinate.
    half = power([1, 0, 1, 0, 0], 16)
    sizes[4:] = [x + 2048 * y for x, y in zip(sizes[4:], half)]
    print("Squared length counts", sizes)
    assert sizes == [1, 0, 0, 0, 4320, 0, 61440, 0, 522720]
    return sizes


def check288():
    S = [[4 * int(i == j) for j in range(16)] for i in range(16)]
    monomials = list(combinations(range(4), 2))
    for q in (0, 12, 22, 27, 39, 41, 53, 58):
        for u in range(16):
            word = []
            for x in range(16):
                v = sum((x >> i) * (x >> j) * (q >> k) for k, (i, j) in enumerate(monomials))
                word.append((-1) ** ((u & x).bit_count() + v))
            negatives = [j for j, t in enumerate(word) if t == -1]
            assert len(negatives) % 2 == 0 and reduce(xor, negatives, 0) == 0
            S.append(word)
    assert len(S) == 144
    for v in S:
        assert sum(t * t for t in v) == 16
    for v, w in combinations(S, 2):
        assert abs(sum(x * y for x, y in zip(v, w))) in (0, 4)
    print("The 288 directions belong to the first shell.")


def distances():
    # Coordinates are multiplied by sqrt(2/3), 1.11536, 1.03186 or 1.
    # Only the first scaling is irrational.
    n = [4, 4, 6, 8]
    scale = [None, F(27884, 25000), F(51593, 50000), F(1)]
    for i in range(4):
        for j in range(i, 4):
            dot = 1 if i == j == 0 else (n[i] + n[j] - 4) // 2
            u, v = scale[i], scale[j]
            if j == 0:
                assert F(2, 3) * (8 - 2 * dot) == 4
            elif i == 0:
                a = F(8, 3) + n[j] * v * v - 4
                assert a > 0 and a * a >= F(2, 3) * (2 * v * dot) ** 2
            else:
                assert n[i] * u * u + n[j] * v * v - 2 * u * v * dot >= 4
    print("All ten separations checked.")


if __name__ == "__main__":
    count()
    check288()
    distances()
    print("PASS")
