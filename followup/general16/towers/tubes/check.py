"""Independent arithmetic and incidence checks for the cylinder estimate."""

from fractions import Fraction as F
from itertools import combinations, product


def constants():
    e = F(1, 32 * 3**2)
    eta = F(1, 16)
    assert 2 - 4 * e * e > (1 + eta) ** 2
    assert 2 - (1 + 2 * e) ** 2 >= (1 - 3 * e) ** 2
    assert 4 * eta < 1 - eta and 3 * e < eta
    assert 6 * (eta + 2 * e) == F(5, 12)
    assert F(16, 5) ** 2 - 5 > 0 and (F(16, 5) ** 2 - 5) ** 2 > 24
    assert 7 * F(16, 5) / 32 == F(7, 10)
    assert eta - 2 * F(1, 40) == F(1, 80)
    for x in range(5):  # equality after clearing denominators has degree <= 4
        n = F(x + 3)
        e = 1 / (32 * n * n)
        k = (1 + F(3, 2) * (n - 2) / n) * e + 4 * (n - 2) * eta**2 / n
        k += (7 - 8 / n) * 4 * n * (n - 1) * (4 * n - 3) * e**2
        assert (F(1, 40) - k) * 1280 * n**4 == (12 * x**4 + 44 * x**3 + 53 * x**2 + 161 * x + 342)


def roots(n):
    for i, j in combinations(range(n), 2):
        for a, b in product((-1, 1), repeat=2):
            s = [0] * n
            s[i], s[j] = a, b
            yield tuple(s)


def add(s, t):
    return tuple(a + b for a, b in zip(s, t))


def sub(s, t):
    return tuple(a - b for a, b in zip(s, t))


def dot(s, t):
    return sum(a * b for a, b in zip(s, t))


def local(n):
    star = list(roots(n))
    vertical = {s for s in star if s[-1]}
    horizontal = set(star) - vertical
    assert len(vertical) == 4 * (n - 1) and len(star) == 2 * n * (n - 1)
    paths = {s: set() for s in horizontal}
    for v in vertical:
        for w in vertical:
            s = add(v, w)
            if s in horizontal:
                paths[s].add(v)
        assert sum(v in block for block in paths.values()) == 2 * (n - 2)
    assert all(len(block) == 4 for block in paths.values())
    # Check every local triangle construction. Signed axes are 0-indexed.
    edges = 0
    for s, t in combinations(star, 2):
        if dot(s, t) != 1:
            continue
        edges += 1
        if s in vertical and t in vertical:
            assert sub(t, s) in horizontal
        elif s in horizontal and t in horizontal:
            assert paths[s] & paths[t]
        else:
            h, v = (s, t) if t in vertical else (t, s)
            assert v in paths[h]
        # Verify the outside edge itself has the required label.
        assert sub(s, t) in vertical | horizontal
    assert edges == 2 * (n - 2) * len(star)
    # By signed permutation symmetry it suffices to check the matrix
    # coefficient of d_s for one s. Multiply by 4(n-2) throughout.
    s = star[0]
    matrix = [[2 * n * (n - 2) * x * y for y in s] for x in s]
    count = 0
    for t in star:
        if dot(s, t) != 1:
            continue
        count += 1
        alpha = [x if x == y else 0 for x, y in zip(s, t)]
        v = [n * a + (n - 2) * (x + y - 2 * a) for a, x, y in zip(alpha, s, t)]
        for i, x in enumerate(v):
            for j, y in enumerate(sub(s, t)):
                matrix[i][j] -= x * y
    assert count == 4 * (n - 2)
    assert all(
        matrix[i][j] == (4 * (n - 2) if i == j else 0) for i, j in product(range(n), repeat=2)
    )
    print(f"dimension {n}: {len(star)} neighbors, {edges} edges and exact identity passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    constants()
    print("Scalar checks passed.")
    for dimension in (3, 4, 5, 8, 12, 16):
        local(dimension)
