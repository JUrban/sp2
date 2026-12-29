"""Bounds for arbitrary mixtures of the two shells. Python standard library."""

from itertools import combinations
from functools import reduce
from operator import xor
from small import check, require

scale = 100000


def supports():
    for k in (1, 4, 6):
        for s in combinations(range(1, 16), k):
            if k == 1 or reduce(xor, s) == 0:
                yield sum(1 << i for i in s)


def generators():
    for g in (
        lambda i: (2 * i) % 16 + (i >> 3),
        lambda i: i ^ (2 * (i & 1)),
    ):
        require(sorted(map(g, range(16))) == list(range(16)))
        yield [sum(1 << g(i) for i in range(16) if s >> i & 1) for s in range(65536)]


def squared(s):
    return 6 if s.bit_count() == 6 else 4


def coefficients(labels, gens, col, p, bound):
    out = {}
    with open("any.txt") as f:
        for line in f:
            a, b, d, *values = map(int, line.split())
            k = values[col]
            stack = [(a, b, d)]
            while stack:
                a, b, d = stack.pop()
                if (a, b, d) in out:
                    require(out[a, b, d] == k)
                    continue
                require(a in labels and b in labels and (d & a & b) == d)
                out[a, b, d] = k
                q = ((a & b).bit_count() - 2 * d.bit_count()) << (
                    int(a.bit_count() == 1) + int(b.bit_count() == 1)
                )
                if a == b and d == 0:
                    require((k + scale) * (p if squared(a) == 4 else 1) <= (bound + 1) * scale)
                elif squared(a) + squared(b) - 2 * q >= 8:
                    require(k <= -scale)
                stack.append((b, a, d))
                stack.extend((g[a], g[b], g[d]) for g in gens)
    return out


if __name__ == "__main__":
    labels = set(supports())
    gens = list(generators())
    for col, (p, bound) in enumerate([(6, 400), (16, 591), (40, 1200)]):
        total = check(labels, gens, coefficients(labels, gens, col, p, bound))
        print(total, "tests passed for", p, "m + n <=", bound)
