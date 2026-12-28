"""Construct a mixed slice with all squared lengths in {8,12,16}."""

from itertools import combinations
from collections import Counter

ROWS = (
    (0, 58, 108, 89, 71),
    (92, 105, 53, 114, 10),
    (65, 24, 36, 95, 114),
    (66, 20, 43, 108, 113),
)


def words():
    for layer, row in enumerate(ROWS):
        for x in row:
            assert 0 <= x < 128 and x.bit_count() % 2 == 0
            for b in (0, 1):
                bits = [b]
                for i in range(7):
                    bit = (x >> i) & 1
                    bits.extend([bit, bit ^ b])
                yield (layer, *(r ^ (layer & 1) for r in bits))


def main():
    code = list(words())
    assert len(set(code)) == len(code) == 40
    distances = Counter()
    for x, y in combinations(code, 2):
        d = (x[0] - y[0]) % 4
        s = min(d, 4 - d) ** 2 + sum(a != b for a, b in zip(x[1:], y[1:]))
        assert s in (8, 12, 16), (x, y, s)
        distances[s] += 1
    print("All", sum(distances.values()), "unordered pairs passed.")
    print("Squared grid distances", sorted(distances.items()))
    print("Words by leading symbol", sorted(Counter(w[0] for w in code).items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
