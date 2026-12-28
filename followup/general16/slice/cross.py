"""Independent distance check by inner products on two sets of signs."""

from collections import Counter
from itertools import product

A = [26214, 11565, 7710, 19275, 32640, 10965, 19635, 2040, 21165, 13515]
B = [32488, 28095, 8843, 18265, 2022, 3084, 7731]


def verify():
    assert len(A) + len(B) == 17
    for C in (A, B):
        assert len(set(C)) == len(C)
        assert all(0 <= x < 32768 for x in C)
        assert all((x ^ y).bit_count() == 8 for x in C for y in C if x != y)
    cross = Counter((x ^ y).bit_count() for x, y in product(A, B))
    assert set(cross) <= {4, 6, 8}
    print("Cross distances", sorted(cross.items()))
    # Each tail has two lifts at leading symbols differing by one.
    # Within either group distances have parameter 8 or 16.
    # Between groups, add 4 for equal parities, reflect at 8 otherwise.
    total = Counter({8: 2 * sum(len(C) * (len(C) - 1) for C in (A, B)), 16: len(A) + len(B)})
    for t, count in cross.items():
        total[4 + t] += 2 * count
        total[16 - t] += 2 * count
    print("All pairs", sorted(total.items()))
    assert sum(total.values()) == 561 and min(total) == 8


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify()
