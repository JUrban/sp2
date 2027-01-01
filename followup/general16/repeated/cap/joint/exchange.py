"""Convert the signed mean criterion to counts of cap sizes."""

from math import prod
from fractions import Fraction as Q
from law import read, zonal
from boxes import controls, piece


def lp(dim, n, m, F):
    # Evaluate at n+1 points for a polynomial of degree at most n.
    x = list(range(n + 1))
    A = [list(zonal(dim, Q(t), 1, n)) + [Q(F(Q(t)))] for t in x]
    for i in x:
        a = A[i][i]
        assert a
        A[i] = [t / a for t in A[i]]
        for k in x:
            if k != i:
                A[k] = [t - A[k][i] * b for t, b in zip(A[k], A[i])]
    v = [row[-1] for row in A]
    assert min(v) > 0
    assert sum(v) == F(Q(1))
    assert sum(v) <= m * v[0]
    print("LP", dim, n, m, "quotient", sum(v) / v[0])


def weight(F, i, l, r, u):
    gaps = [((Q(l), Q(r)),)]
    c = 0
    while gaps:
        w = gaps.pop()
        c += 1
        assert c < 1000
        A = controls((6,), w, lambda t: 1000 * F.mark(i, t) - u * F.D)
        if max(A) > 0:
            gaps.extend(piece(w, 0, j) for j in (0, 1))
    print("price below", u, "thousandths on", l, r, "boxes", c)


def main():
    F = read("sixcap.json")
    assert 1471 * F.D < F.coeff[9] < 1472 * F.D
    lp(16, 7, 5600, lambda x: prod(4 * x - y for y in [-3, -2, -1, 0, 2, Q(12, 13), Q(12, 13)]))
    lp(
        15,
        7,
        3400,
        lambda x: (x - Q(7, 15)) * ((x + Q(5, 8)) * (x + Q(2, 9)) * (x - Q(3, 25))) ** 2,
    )
    assert Q(119, 319) == (8 - Q(9, 5) ** 2) / (16 - Q(9, 5) ** 2)
    lp(15, 6, 1000, lambda x: (x - Q(119, 319)) * (x + 1) * ((x + Q(3, 7)) * (x + Q(1, 30))) ** 2)
    weight(F, 1, -4, -3, 3400)
    weight(F, 2, -2, Q(-9, 5), 43)
    weight(F, 2, Q(-9, 5), -1, 25)
    weight(F, 3, 0, 1, 8)
    weight(F, 4, 2, 2, 8)
    assert 8 * 3400 + 5600 * 8 + 3400 * 17 + 1000 * 18 < 148000
    assert 124 + 148 == 272 and 248 + 2 * 148 == 544
    assert 2 * 272 < 5 * 110
    print("All count tests passed")


if __name__ == "__main__":
    main()
