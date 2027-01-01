"""Affine layers of simply laced root systems, including reducible systems."""

from fractions import Fraction as Q
from itertools import product
from functools import lru_cache as memo


def diagrams(n):
    yield "A" + str(n), [(i, i + 1) for i in range(n - 1)]
    if n >= 4:
        yield "D" + str(n), [(i, i + 1) for i in range(n - 2)] + [(n - 1, n - 3)]
    if 6 <= n <= 8:
        yield "E" + str(n), [(i, i + 1) for i in range(n - 2)] + [(n - 1, 2)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def plus(B):
    n = len(B)
    out = set()
    todo = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    while todo:
        v = todo.pop()
        if v in out:
            continue
        out.add(v)
        for i, row in enumerate(B):
            if dot(row, v) == -1:
                todo.append(v[:i] + (v[i] + 1,) + v[i + 1 :])
    return sorted(out)


def inverse(B):
    n = len(B)
    A = [[Q(x) for x in row] + [Q(i == j) for j in range(n)] for i, row in enumerate(B)]
    for i, r in enumerate(A):
        h = r[i]
        assert h > 0
        r[:] = [x / h for x in r]
        for j, s in enumerate(A):
            if i != j:
                s[:] = [x - s[i] * y for x, y in zip(s, r)]
    return [r[n:] for r in A]


def irreducible(n):
    for name, e in diagrams(n):
        B = [[2 * int(i == j) for j in range(n)] for i in range(n)]
        for i, j in e:
            B[i][j] = B[j][i] = -1
        M = inverse(B)
        roots = plus(B)
        assert len(roots) == (
            n * (n + 1) // 2
            if name[0] == "A"
            else n * (n - 1)
            if name[0] == "D"
            else {6: 36, 7: 63, 8: 120}[n]
        )
        for a in product(range(2), repeat=n):
            if not any(a):
                continue
            k = sum(dot(a, v) == 1 for v in roots)
            if k < n:
                continue
            sq = dot(a, [dot(a, r) for r in M])
            yield sq, k, name + "." + "".join(map(str, a))


@memo(None)
def layers(n):
    if n == 0:
        return {Q(0): (0, "")}
    P = {}

    def add(s, k, c):
        if s <= 32 and (s not in P or P[s][0] < k):
            P[s] = (k, c)

    for s, k, c in irreducible(n):
        add(s, k, c)
    for a in range(1, n // 2 + 1):
        for s, (k, c) in layers(a).items():
            for t, (l, g) in layers(n - a).items():
                add(s + t, k + l, c + "+" + g)
    return P


if __name__ == "__main__":
    for d in range(1, 11):
        P = layers(d)
        print(
            d,
            "offsets",
            len(P),
            "top",
            sorted([(k, str(2 / s), c) for s, (k, c) in P.items()], reverse=True)[:5],
        )
