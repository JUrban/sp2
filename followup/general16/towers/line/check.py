"""Independent exact checks for stacks.tex. Only the standard library is needed."""

from fractions import Fraction as F
from itertools import product
from math import comb


def scalar():
    # The split at Q = 6, 7 covers the excess by integral and fractional parts.
    assert 15 * F(3, 5) ** 2 < 6
    assert F(2, 3) * 5 * F(8, 5) * 6 >= 4 * (14 - 6)
    assert F(1, 2) * 6 * F(8, 5) * 7 >= 4 * (14 - 7)
    for x in range(3):  # equality of quadratics
        assert (x - 1) * (14 - x) - 42 == (x - 7) * (8 - x)

    # Q <= 6, m >= 1/2
    assert F(2, 3) * F(3, 2) == 1
    assert 14 - F(9, 8) * (2 * 6 - 1 + F(4, 8)) >= 0
    assert 2**2 < 4 * 24 * 2
    for w in (F(1, 8), F(1, 2)):
        assert (13 + 3 * w + 4 * w**2) ** 2 < 168 * (1 + w)
    for w in map(F, range(3)):
        assert (5 + 4 * w) * (8 - 6 * w) == 40 + 2 * w - 24 * w**2
        assert 14 + (1 + w) * (4 * w - 1) == 13 + 3 * w + 4 * w**2

    # Q <= 15 m^2, m <= 1/2
    assert F(2, 3) * (1 - F(1, 4)) == F(1, 2)
    for a in map(F, range(5)):  # equality of quartics
        b = a - F(1, 2)
        assert 42 - (15 * a**2 + 3 - 4 * a) * (14 - 45 * a**2 / 2) == a * (
            F(71, 16) + F(165, 8) * b + (675 * a + 495) / 2 * b**2
        )
    assert F(495, 2) >= 247
    assert F(165, 8) ** 2 < 4 * 247 * F(71, 16)


def kernel(d, t2, c):
    z = sum(c)
    p = z * z - sum(x * x for x in c)
    a, j = 1 - t2, 7 - t2
    if d == 14:
        return a + F(j, 14) * z
    return a + F(a + j, 15) * z + F(j, 210) * p


def frequency(d):
    # Both sides divided by L are affine in t^2 and multi-affine and
    # symmetric in the cosines. The vertices in this loop suffice.
    for q, k in product(range(2), range(d + 1)):
        c = [1] * (d - k) + [-1] * k
        y = [(1 + x) // 2 for x in c]
        num = (7 - q) * sum(y) - 42
        if d == 14:
            expected = F(num, 7)
        else:
            expected = F(2, 105) * (sum(y) * num - (7 - q) * sum(x * x for x in y))
        assert kernel(d, q, c) == expected
    assert kernel(d, 0, [1] * d) == 16 // (16 - d)
    assert 2 * d + 4 * comb(d, 2) == 2 * d**2


def example(d):
    m = 16 // (16 - d)
    labels = list(range(1, m)) * (16 - d)
    assert len(labels) == d
    v = [int(i < m - 1) for i in range(d)]
    count = 0
    for a, b, step in product(range(m), range(m), range(3)):
        if a == b and not step:
            continue
        x = [
            step * v[i] + (b & j).bit_count() % 2 - (a & j).bit_count() % 2
            for i, j in enumerate(labels)
        ]
        k = sum(e % 2 for e in x)
        # 4 times the squared distance to D_d
        dist = k if k else 4 * ((sum(x) // 2) % 2)
        assert step**2 + dist >= 8
        if step <= 1:
            assert kernel(d, step**2, [(-1 if e % 2 else 1) for e in x]) == 0
        count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    scalar()
    print("Scalar identity and endpoint checks passed.")
    for d in (14, 15):
        frequency(d)
        print(f"D{d} kernel and {example(d)} ordered separation checks passed.")
