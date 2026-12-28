"""Small integer checks of both mixed examples, counts and singular components."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, permutations, product
from operator import mul, xor


def check(ok):
    if not ok:
        raise ArithmeticError("check failed")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def shell():
    # Coordinates are doubled. The binary index sum of minus signs together
    # with the position of the off-hyperplane unit is 13.
    for parity in [0, 1]:
        H = list(range(parity, 16, 2))
        for v in product([-1, 1], repeat=8):
            negative = [i for i, a in zip(H, v) if a < 0]
            if len(negative) % 2 == 0:
                continue
            j = reduce(xor, negative, 13)
            check(j not in H)
            for s in [-2, 2]:
                w = [0] * 16
                for i, a in zip(H, v):
                    w[i] = a
                w[j] = s
                yield tuple(w)


def roots():
    A = [
        tuple(0 if i % 2 else (-1) ** (((i ^ 12) >> 2 & h).bit_count()) for i in range(16))
        for h in range(4)
    ]
    B = []
    for i in [0, 1]:
        for s in [-2, 2]:
            r = [0] * 16
            r[12 + 2 * i] = -2
            r[1 + 2 * i] = s
            B.append(tuple(r))
    return A, B


def examples():
    C = set(shell())
    A, B = roots()
    check(len(C) == 512 and len(set(A + B)) == 8)
    for x in A + B + list(C):
        check(sum(x) % 4 == 0)
        check(dot(x, x) == (12 if x in C else 8))
        check(
            any(
                all(a % 2 == ((i & h).bit_count() + b) % 2 for i, a in enumerate(x))
                for h in range(16)
                for b in range(2)
            )
        )
    check(all(dot(x, y) == -2 and add(x, y) in C for x in A for y in B))
    check(all(dot(x, y) == 0 for U in [A, B] for x, y in combinations(U, 2)))
    for m in range(1, 5):
        for k in range(1, 5):
            inner = A[:m] + B[:k]
            Y = [x for x in C if all(dot(x, r) <= 2 for r in inner)]
            total = len(Y) + 16 * len(inner)
            check(total == 512 + m * k)
            check(
                all(
                    dot(x, x) + dot(y, y) - 2 * dot(x, y) >= 16
                    for x, y in combinations(Y + inner, 2)
                )
            )
            print("Inner sizes", m, k, "outer", len(Y), "total", total)


def det(M):
    n = len(M)

    def term(p):
        inv = sum(p[i] > p[j] for i, j in combinations(range(n), 2))
        return (-1) ** inv * reduce(mul, (M[i][p[i]] for i in range(n)))

    return sum(term(p) for p in permutations(range(n)))


def components():
    # Twice Gram, for four distinct roots with no opposite pair.
    cnt = Counter()
    for weights in product(range(3), repeat=6):
        M = [[4 * int(i == j) for j in range(4)] for i in range(4)]
        for w, (i, j) in zip(weights, combinations(range(4), 2)):
            M[i][j] = M[j][i] = -w
        if det(M) != 0:
            continue
        row = tuple(sorted(sum(M[i]) for i in range(4)))
        cnt[tuple(sorted(weights)), row] += 1
    print("Singular cases", cnt)
    check(
        cnt
        == {
            ((0, 0, 0, 2, 2, 2), (0, 0, 0, 4)): 4,
            ((0, 0, 2, 2, 2, 2), (0, 0, 0, 0)): 3,
            ((1, 1, 1, 1, 2, 2), (0, 0, 0, 0)): 3,
        }
    )


def incidence():
    # The second and fourth moment formulas for integral and half-integral products.
    for d in [0, F(-1, 2), -1, -2]:
        ii = (16 * (4 + 2 * d * d) + 96 * d) / F(4)
        ih = (16 * (4 + 2 * d * d) - F(192, 4) + F(2, 3) * (96 * d - F(96, 4) * d)) / 8
        print("Product", d, "integral intersection", ii, "mixed", ih if d != -2 else "-")
        check(ii <= 16 and (d == -2 or ih <= 2))
    for k in range(1, 30):
        for l in range(30 - k):
            g = F((96 - 2 * l) ** 2 * k, 80 + 16 * k - 2 * l)
            check(g >= 16 * k if k + l <= 28 else g > 16 * k - 4)


if __name__ == "__main__":
    examples()
    components()
    incidence()
