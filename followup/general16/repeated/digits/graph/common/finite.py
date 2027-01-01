"""Arithmetic for the sharp common-even-subset theorem. No external files."""

from collections import Counter

B = [
    [30, 15, 20, 10, 24, 18, 12, 6],
    [15, 8, 10, 5, 12, 9, 6, 3],
    [20, 10, 14, 7, 16, 12, 8, 4],
    [10, 5, 7, 4, 8, 6, 4, 2],
    [24, 12, 16, 8, 20, 15, 10, 5],
    [18, 9, 12, 6, 15, 12, 8, 4],
    [12, 6, 8, 4, 10, 8, 6, 3],
    [6, 3, 4, 2, 5, 4, 3, 2],
]
edges = [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 6), (6, 7), (7, 8)]


def check_weights():
    for i in range(8):
        for j in range(8):
            assert 2 * B[i][j] - sum(
                B[h][j] for h in range(8) if (min(i, h), max(i, h)) in edges
            ) == int(i == j)
    assert B[7][7] == 2 and sum(B[7]) == 29


def compositions(k, lower, r=()):
    if len(r) == 8:
        if k >= lower:
            yield r + (k,)
        return
    m = B[7][len(r)]
    for x in range(lower, k // m + 1):
        yield from compositions(k - m * x, lower, r + (x,))


def exceptions():
    check_weights()
    for k in (16, 30, 32, 33):
        vals = Counter()
        for p in compositions(k, int(k != 16)):
            if k == 16 and any(p[i] == p[j] == 0 for i, j in edges):
                continue
            d = sum(B[i][j] * p[i] * p[j] for i in range(8) for j in range(8))
            assert d % 2 == 0
            vals[d // 2 % k] += 1
        print("E8", k, sorted(vals.items()))
        assert all((-q) % k not in vals for q in vals)
    squares = {x * x % 32 for x in range(32)}
    assert all((2 * sum(x * x for x in range(9)) - s - t) % 32 for s in squares for t in squares)
    assert sum(x * x for x in range(17)) % 32 not in squares
    assert sum((2 * x + 1) ** 2 for x in range(8)) // 2 % 16 == 4
    assert sum((2 * x + 1) ** 2 for x in range(16)) // 4 % 16 == 4
    assert sum(x * x for x in range(16)) % 30 == 10
    assert sum(x * x for x in range(17)) % 3 == 2
    print("D16 checks passed")


def test(k, a):
    assert len(a) == 16 and 0 in a and 1 in a
    assert min(a) >= 0 and 2 * max(a) <= k
    assert sum(x * x for x in a) % (2 * k) == 0
    assert max(Counter(a).values()) == (2 if 17 <= k <= 30 or k in (32, 33) else 1)


def witnesses():
    # Keep one representative for each number of entries and sum of squares.
    # In the distinct case first encounter has smallest possible maximum.
    for repeats in (1, 2):
        digits = ([0, 1] if repeats == 2 else []) + [
            x for x in range(2, 23) for _ in range(repeats)
        ]
        A = [{} for _ in range(17)]
        A[2][1] = (0, 1)
        for t in digits:
            for j in range(16, 2, -1):
                for v, r in A[j - 1].items():
                    A[j].setdefault(v + t * t, r + (t,))
        cases = [*range(17, 31), 32, 33] if repeats == 2 else [31, *range(34, 801)]
        result = {}
        for k in cases:
            a = next(r for v, r in A[16].items() if v % (2 * k) == 0 and 2 * r[-1] <= k)
            test(k, a)
            result[k] = tuple(sorted(a))
            if k <= 34:
                print("construction", k, *result[k])
        print(len(result), "witnesses with maximum", max(max(a) for a in result.values()))
    digits = [0, 1, 5, 10, 15, 20, 25, 30, 35, 39]
    assert sum(x * x for x in digits) + sum(2 * (25 + j * j) for j in (1, 2, 3)) == 2 * 2600
    assert (801 - 6) ** 2 > 800 * (801 - 13) + 300
    print("large-order parameters passed")


if __name__ == "__main__":
    assert __debug__
    exceptions()
    witnesses()
