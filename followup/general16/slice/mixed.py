"""A 34-word mixed-alphabet slice of squared minimum distance eight."""

from collections import Counter
from itertools import combinations


def hadamard(i):
    return [(-1) ** ((i & j).bit_count()) for j in range(16)]


def code():
    A = [i for i in range(16) if (48100 >> i) & 1]
    B = [32488, 28095, 8843, 18265, 2022, 3084, 7731]
    for i in A:
        a = tuple((1 - x) // 2 for x in hadamard(i)[1:])
        yield (0, *a)
        yield (1, *(1 - x for x in a))
    for j in B:
        b = tuple((j >> k) & 1 for k in range(15))
        yield (2, *b)
        yield (3, *(1 - x for x in b))


def check():
    C = list(code())
    assert len(set(C)) == len(C) == 34
    distances = Counter()
    for x, y in combinations(C, 2):
        a, b = x[0], y[0]
        s = min((a - b) % 4, (b - a) % 4) ** 2 + sum(x[i] != y[i] for i in range(1, 16))
        distances[s] += 1
        assert s >= 8
    print("Sizes by leading symbol", sorted(Counter(x[0] for x in C).items()))
    print("Squared length distribution on unordered pairs", sorted(distances.items()))
    print("All", sum(distances.values()), "pairs passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
