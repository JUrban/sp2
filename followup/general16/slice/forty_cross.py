"""Independent check by counting parity words and distance-six matches."""

from collections import Counter
from itertools import combinations
from math import factorial, prod

# The original clique uses only six bit positions.
# Add the seventh bit to enforce even weight.
LAYERS = ((0, 58, 44, 25, 7), (28, 41, 53, 50, 10), (1, 24, 36, 31, 50), (2, 20, 43, 44, 49))


def d(i, j):
    n = (i ^ j).bit_count()
    return n + n % 2


def main():
    H = {sum((((a & b).bit_count() % 2) << b) for b in range(1, 8)) >> 2 for a in range(8)}
    assert len(H) == 8 and all(d(x, y) == 4 for x, y in combinations(H, 2))
    match = {}
    for x in set(range(64)) - H:
        (y,) = [k for k in H if d(x, k) == 6]
        match[x] = y
    assert set(Counter(match.values()).values()) == {7}
    for x, y in combinations(match, 2):
        if match[x] == match[y]:
            assert d(x, y) == 2
    print(len(match), "vertices outside the eight-word code have the required assignment.")

    D = Counter()
    for (i, x), (j, y) in combinations([(i, x) for i, L in enumerate(LAYERS) for x in L], 2):
        h = d(x, y)
        assert h in ((4, 6) if i == j else (2, 4, 6) if abs(i - j) == 2 else (0, 2, 4))
        s = 2 * h if i == j else 4 + 2 * h if abs(i - j) == 2 else 16 - 2 * h
        D[s] += 2
    for i in range(4):
        for j in range(4):
            D[8 if i == j or (i - j) % 2 else 12] += 25
    print(sum(D.values()), "pairs, unordered squared grid distribution", sorted(D.items()))
    assert D == {8: 564, 12: 196, 16: 20}

    all_codes = 2 * prod(1 + (1 << j) for j in range(1, 7))
    E = factorial(16) // (2 * 1344**2)
    P = factorial(16) // (128 * factorial(8))
    assert all_codes == E + P
    print("Labeled codes", all_codes, "split", E, "paired", P)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
