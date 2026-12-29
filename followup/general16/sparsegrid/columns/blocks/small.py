"""An integer check for the outer count in the seven-coordinate block."""

from itertools import combinations
from functools import reduce
from operator import xor


def require(ok):
    if not ok:
        raise ArithmeticError("failed exact comparison")


def subs(s):
    a = s
    while True:
        yield a
        if not a:
            break
        a = (a - 1) & s


def supports():
    for s in combinations(range(1, 16), 6):
        if sum(i < 8 for i in s) == 4 and reduce(xor, s) == 0:
            yield sum(1 << i for i in s)


def generators():
    for g in (
        lambda i: (i & 8) | ((i & 7) * 2 % 8) | ((i >> 2) & 1),
        lambda i: i ^ (2 * (i & 1)),
        lambda i: i ^ (i >> 3),
    ):
        require(sorted(map(g, range(16))) == list(range(16)))
        yield [sum(1 << g(i) for i in range(16) if s >> i & 1) for s in range(65536)]


def coefficients(gens, labels):
    out = {}
    with open("small.txt") as f:
        for line in f:
            a, b, d, k = map(int, line.split())
            stack = [(a, b, d)]
            while stack:
                a, b, d = stack.pop()
                if (a, b, d) in out:
                    require(out[a, b, d] == k)
                    continue
                require(a in labels and b in labels and d & (a & b) == d)
                out[a, b, d] = k
                if a == b and d == 0:
                    require(k == 190000)
                elif (a & b).bit_count() - 2 * d.bit_count() <= 2:
                    require(k <= -1000)
                stack.append((b, a, d))
                stack.extend((g[a], g[b], g[d]) for g in gens)
    return out


def positive(matrix):
    # At every step form a smaller INTEGER lower bound for the Schur
    # complement. A row of off-diagonal rounding errors has norm <= n-1
    # in l1. Taking n from its diagonal also covers diagonal rounding.
    n = len(matrix)
    a = [[10**9 * v for v in row] for row in matrix]
    for i, row in enumerate(a):
        require(row[i] > 0)
        for j in range(i + 1, n):
            r = a[j]
            for k in range(j, n):
                r[k] -= row[j] * row[k] // row[i]
            r[j] -= n - i - 1


def check(labels, gens, weights):
    remaining = set(u for s in labels for u in subs(s))
    print(len(labels), "supports and", len(weights), "ordered triples of masks")
    total = 0
    while remaining:
        u = min(remaining)
        stack = [u]
        while stack:
            t = stack.pop()
            if t not in remaining:
                continue
            remaining.remove(t)
            stack.extend(g[t] for g in gens)
        indices = sorted(s for s in labels if (s & u) == u)

        def entry(s, t):
            return (64 >> (s & t).bit_count()) * sum(
                (-1) ** ((u & d).bit_count()) * weights[s, t, d] for d in subs(s & t)
            )

        positive([[entry(s, t) for t in indices] for s in indices])
        print("character", u, "order", len(indices), "passed")
        total += 1
    return total


def main():
    labels = set(supports())
    gens = list(generators())
    total = check(labels, gens, coefficients(gens, labels))
    print(total, "tests passed. The seven-coordinate block gets at most 190 outer points.")


if __name__ == "__main__":
    main()
