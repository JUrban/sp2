"""Exact consistency checks for Gaussian sums from biased binary cubes.

The proof is analytical and does not depend on these tests.
"""

from collections import Counter
from itertools import product
from math import comb
from fractions import Fraction


def syndrome(x):
    t = 0
    while x:
        t ^= (x & -x).bit_length() - 1
        x &= x - 1
    return t


def code(n):
    return {x for x in range(1 << n) if x.bit_count() % 2 == 0 and not syndrome(x)}


def nonlinear():
    # A switched perfect code. For a coordinate pair flip their
    # values on a whole component by adding that two-bit vector.
    c = code(16)
    pair = 3
    part = {0}
    for x in sorted(c):
        if x & pair == pair and x.bit_count() == 4:
            part |= {y ^ x for y in part}
    assert len(part) == 128
    new = (c - part) | {x ^ pair for x in part}
    new = {x ^ pair for x in new}
    assert 0 in new
    assert any((x ^ y) not in new for x in new for y in new)
    return new


def check_code(n, c):
    m = 2 ** (n - 1) // n
    assert 0 in c and len(c) == m
    adj = Counter(x ^ (1 << i) for x in c for i in range(n))
    assert all(adj[x] == x.bit_count() % 2 for x in range(1 << n))
    expected = Counter()
    for i in range(n // 2 + 1):
        a = comb(n, 2 * i) + (n - 1) * (-1) ** i * comb(n // 2, i)
        assert not a % n
        expected[2 * i] = a // n
    assert Counter(x.bit_count() for x in c) == expected
    print(n, "bits code size", m, "enumerator", list(expected.values()))
    # Check all single-bit translates on a rational mesh, then verify the
    # positive objective gap due to the absent origin separately.
    for i in range(n):
        weights = Counter((x ^ (1 << i)).bit_count() for x in c)
        for k in range(1, 16):
            b = Fraction(k, 16)
            obj = sum(v * b**s for s, v in weights.items())
            top = sum(v * b**s for s, v in expected.items())
            lam = (1 - b**2) ** (n // 2)
            assert top - obj == lam - (lam - (1 - b) ** n) / n


def pairing():
    c = code(16)
    affine = [
        tuple(((i & a).bit_count() ^ s) % 2 for i in range(8))
        for a, s in product(range(8), range(2))
    ]
    seen = [set(), set()]
    for m in affine:
        for j in range(2):
            for r in range(0, 256):
                if r.bit_count() % 2:
                    continue
                x = 0
                for i, t in enumerate(m):
                    u = (r >> i) & 1
                    # Integer z coordinates of the original checkerboard are u,0.
                    # Both entries below are doubled before subtracting the shift.
                    a = 2 * u + t + (t ^ j) - j
                    b = 2 * u + t - (t ^ j) - j
                    assert not (a % 2 or b % 2)
                    x |= ((a // 2) % 2) << i
                    x |= ((b // 2) % 2) << (i + 8)
                seen[j].add(x)
    assert seen == [c, c]
    print("Both parts give exactly the linear code under the paired Hadamard map.")


if __name__ == "__main__":
    assert __debug__
    for n in (2, 4, 8, 16):
        check_code(n, code(n))
    check_code(16, nonlinear())
    pairing()
    print("All neighboring-word counts and single-bit gaps pass.")
