"""Small rational calculations for antipodal.md. Run from any directory."""
from fractions import Fraction


def gram(p):
    q = 17 - p
    if p == 7:
        negative = {(6, 0), (6, 1)}
    else:
        assert p == 8
        negative = {(i, 0) for i in range(4)}
    g = [[16 * int(i == j) for j in range(17)] for i in range(17)]
    for i in range(p):
        for j in range(q):
            g[i][p + j] = g[p + j][i] = -2 if (i, j) in negative else 2
    return g


def inverse_minor(g):
    a = [[Fraction(x) for x in row[1:]]
         + [Fraction(j == i) for j in range(16)]
         for i, row in enumerate(g[1:])]
    det = Fraction(1)
    for i in range(16):
        pivot = a[i][i]
        det *= pivot
        a[i] = [x / pivot for x in a[i]]
        for j in range(16):
            if j != i:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i])]
    return det, [row[16:] for row in a]


def signs(n, total):
    assert -n <= total <= n and (n + total) % 2 == 0
    return [1] * ((n + total) // 2) + [-1] * ((n - total) // 2)


def main():
    det8, _ = inverse_minor(gram(8))
    assert det8 == 7 * 2**58
    g = gram(7)
    det7, inverse = inverse_minor(g)
    assert det7 == 9 * 2**58
    relation = [6] * 6 + [4] + [-4] * 2 + [-5] * 8
    assert all(sum(x * y for x, y in zip(row, relation)) == 0 for row in g)
    print("Minor determinants", det8, det7)
    seen = set()
    for u in range(0, 7, 2):
        for b in (-2, 0, 2):
            for c in range(-8, 9, 2):
                if 6 * u + 4 != 4 * b + 5 * c:
                    continue
                for deleted in (-1, 1):
                    if abs(u - deleted) > 5:
                        continue
                    v = signs(5, u - deleted) + [1] + signs(2, b) + signs(8, c)
                    value = sum(v[i] * v[j] * inverse[i][j]
                                for i in range(16) for j in range(16))
                    seen.add((u, b, c, value))
                    print("Column", u, b, c, "deleted", deleted, "value", value)
    assert seen == {(4, 2, 4, Fraction(7, 8)), (6, 0, 8, Fraction(5, 8))}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    main()
