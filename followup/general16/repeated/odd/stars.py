"""Arithmetic checks for antipodes.tex. No nonstandard libraries."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import comb

alpha = Q(3, 2)


def dot(a, b):
    # All coordinates doubled
    q, r = divmod(sum(x * y for x, y in zip(a, b)), 4)
    assert r == 0
    return q


def characters(n):
    assert n in (8, 16)
    roots = []
    for i, j in combinations(range(n), 2):
        for a, b in product([2, -2], repeat=2):
            c = [0] * n
            c[i] = a
            c[j] = b
            roots.append(c)
    if n == 8:
        roots.extend(v for v in product([1, -1], repeat=n) if sum(v) % 4 == 0)
    assert len(roots) == 30 * n and all(dot(r, r) == 2 for r in roots)
    # A basis of D_n^+. Half the all-ones vector replaces e_1 - e_2.
    basis = [[1] * n]
    for j in range(1, n - 1):
        v = [0] * n
        v[j : j + 2] = [2, -2]
        basis.append(v)
    basis.append([0] * (n - 2) + [2, 2])
    matrix = [[dot(r, t) for t in basis] for r in basis]
    assert len(matrix) == n and all(row[i] % 2 == 0 for i, row in enumerate(matrix))
    # Enumerate independently by their values on a basis, retaining
    # their full root incidence masks and half squared norms mod 2.
    chars = {0: (0, 0)}
    for i, b in enumerate(basis):
        bit = sum((d % 2) << j for j, d in enumerate(matrix[i]))
        p = matrix[i][i] // 2
        mask = sum((dot(b, r) % 2) << j for j, r in enumerate(roots))
        chars.update(
            {s ^ bit: (q ^ (p % 2) ^ ((s >> i) & 1), h ^ mask) for s, (q, h) in list(chars.items())}
        )
    assert len(chars) == 1 << n
    counts = Counter((q, h.bit_count()) for q, h in chars.values())
    print(n, "dimensions", len(chars), "characters on", len(roots), "roots", sorted(counts.items()))
    if n == 16:
        assert sum(v for (q, h), v in counts.items() if not h) == 2
        assert min(h for q, h in counts if q == 0 and h) == 192
    else:
        assert counts[0, 0] == 1 and counts[1, 0] == 0
        assert min(h for q, h in counts if h) == 112


def blocks():
    # The binary plane is nonsplit exactly at determinant 3 mod 8.
    types = set()
    for a, b, c in product(range(4), range(4), range(1, 8, 2)):
        det = (4 * a * b - c * c) % 8
        zeros = sum(
            (a * x * x + c * x * y + b * y * y) % 2 == 0 for x, y in product(range(2), repeat=2)
        )
        types.add((det, zeros))
    assert types == {(3, 1), (7, 3)}
    assert all((3**k * (-1) ** (8 - k)) % 8 == 1 + 4 * (k % 2) for k in range(9))
    print("Plane types", sorted(types), "determinant mod 8 and zero count")


def stars():
    for m in range(1, 33):
        if m != 2:
            for d in range(max(1, m - 1), m + 1):
                assert m <= 3 * (2 * d - m)
        else:
            assert 2 <= 3 * (2 * 2 - 2)  # nonopposite pair
    assert 480 + 32 == 512 and 256 * 32 == 16 * 512
    a = 3 * 512
    caps = [Q(comb(8, k), 1 << k) for k in range(9)]
    assert caps[:3] == [1, 4, 7]
    for name, c, e in [("product", 224, 1), ("checkerboard", 384, 2)]:
        h = [max(0, c * (1 - Q(e, 1 << k))) for k in range(9)]
        # For a given mass fill the least costly levels first.
        mass = Q(0)
        slack = a * 16
        for b, (unit, cap) in enumerate(zip(h, caps)):
            take = min(cap, slack / (unit + a))
            mass += take
            slack -= take * (unit + a)
            if not slack:
                break
        assert b == 3 and mass < Q(44, 3)
        print(name, "first costs", *h[:4], "maximum F", mass)


def prices():
    # Cap the rank increment at 7. A larger actual increment need not
    # satisfy the trade with that capped price, so omit those terms.
    bound = Q(191, 12)
    tested = 0
    high = Q(0)
    for p in combinations_with_replacement(range(8), 9):
        D = sum(1 / (2 * Q(2) ** e) for e in p) + Q(1, 4) * Q(2) ** -p[0]
        F = Q(44, 3)
        for i in [2, 3]:
            if p[i - 1] < 7:
                F = min(F, alpha ** (8 - i) + sum(Q(2) ** (e - 1) for e in p[:i]))
        assert D + F <= bound
        high = max(high, D + F)
        tested += 1
    assert high == bound
    assert (alpha**8 + Q(19, 4)) ** 2 < 5 * bound**2
    print(tested, "price lists, maximum total", high, "ratio", high / 16)


if __name__ == "__main__":
    assert __debug__
    for n in (8, 16):
        characters(n)
    blocks()
    stars()
    prices()
