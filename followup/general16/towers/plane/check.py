"""Arithmetic checks for the two-coordinate paper. No dependencies."""

from fractions import Fraction as F
from itertools import product, permutations


def grids():
    # Coordinates in one frame at a compatible target.
    cases = []
    for h in range(0, 15, 4):
        for k in range(15 - h):
            q = h // 4 + k
            for extra in [0] if k else [0, 2 if h else 4]:
                distance = q + extra
                if distance >= 6:
                    assert k
                if distance % 2 == 0 and distance >= 6:
                    # Exclude an immediately balanced nearest shell.
                    if (h, distance) != (0, 6):
                        assert q + h // 4 >= 7
                        if q + h // 4 == 7:
                            assert (h, k) == (4, 5)
                if distance == 5:
                    if k:
                        assert k >= 2
                    else:
                        assert (h, extra) == (12, 2)
                        assert abs(F(1, 2) - F(2, h)) <= F(1, 2)
                cases.append((h, k, q, distance))
    print("Compatible-frame cases checked", len(cases))


def nearest():
    # Check every parity half of the cubes used for the barycenters.
    for k in range(2, 8):
        for parity in (0, 1):
            signs = [z for z in product((-1, 1), repeat=k) if z.count(-1) % 2 == parity]
            assert len(signs) == 1 << (k - 1)
            assert all(sum(a) == 0 for a in zip(*signs))

    # Every square root comparison below squares two nonnegative numbers.
    bound = F(27, 4)
    assert F(11, 4) ** 2 >= F(14, 4)
    assert (2 + F(1, 2)) ** 2 < bound and 6 + F(1, 4) < bound
    assert (bound - 3 - F(1, 4)) ** 2 > 3
    assert (bound - 5 - F(1, 4)) ** 2 > F(8, 4)
    assert (4 - 6 * F(2, 5)) ** 2 < 3
    assert (bound - 5 - F(4, 25)) ** 2 > F(4, 25) * 12
    assert 5**2 >= 7
    assert (F(1, 4) + F(1, 16)) ** 2 < 2 * F(1, 16)
    assert 2 > (1 + F(1, 4)) ** 2
    print("Nearest-vector signs and radical comparisons passed")


def area():
    def heron(a, b, c):
        x, y, z = (1 + v for v in (a, b, c))
        return 2 * (x * y + x * z + y * z) - x * x - y * y - z * z

    # Quadratic identities. Three values in each variable suffice.
    for a, b, c in product(map(F, range(3)), repeat=3):
        x = a + b
        assert heron(a, b, c) == 4 - (1 - c) ** 2 + 2 * (1 + c) * x - (a - b) ** 2
        assert heron(a, b, b) == 3 + 2 * a + 4 * b + 4 * a * b - a * a
        assert heron(0, x, x) == 3 + 4 * x
        assert heron(x / 2, x / 2, x / 2) == 3 + 3 * x + 3 * x * x / 4
    x = F(1, 3)
    assert 4 + 4 * x <= 6 and 2 - x - x**3 > 0
    assert min(3 + 4 * x, 3 + 3 * x + 3 * x * x / 4) > 4
    print("Heron identities and endpoints passed")


def example():
    words = [
        tuple(((i & j).bit_count() + b) % 2 for i in range(16)) for j in range(16) for b in (0, 1)
    ]
    for a, b in permutations(words, 2):
        assert sum(u != v for u, v in zip(a, b)) in (8, 16)
    n = 0
    for i, j in permutations(range(16), 2):
        for x, y in product((0, 1), repeat=2):
            assert sum(a[i] == x and a[j] == y for a in words) == 8
            n += 1
    print("Affine-word projection checks", n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    grids()
    nearest()
    area()
    example()
