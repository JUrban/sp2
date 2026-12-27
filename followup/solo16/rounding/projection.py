"""Projection, character and support estimates for the rounding argument."""

import json, sys
from pathlib import Path
from math import factorial as fac, comb
from fractions import Fraction

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from partner_check import Q, Poly, X, require, interval, angles


def q(s):
    return Q(str(Fraction(str(s))))


N = 2100
E0 = 223000
E1 = 315000
R = Q(9, 2)
H = Q(3, 16)
LO = q("3.14159265358979")
HI = q("3.14159265358980")


def atan(k, j):
    return sum(Q((-1) ** i, (2 * i + 1) * k ** (2 * i + 1)) for i in range(j))


require(16 * atan(5, 14) - 4 * atan(239, 5) > LO)
require(16 * atan(5, 15) - 4 * atan(239, 4) < HI)
al = [Q(255, 11264), Q(85, 384), Q(323, 704)]
# polynomials P_{2i} normalized at 1, input sqrt(t)/2.
P = [Poly([a[2 * j] / 4**j for j in range(i + 1)]) for i, a in enumerate(angles(3))]
require(
    sum(a * p for a, p in zip([Q(1, 3072), *al], P)) == 4 * X * (4 * X - 1) * (4 * X - 4) / 4096
)
require(sum(al) == Q(2159, 3072))


def data(s):
    return Poly(list(map(q, s.split())))


rows = [
    (q(z), a)
    for z, a in zip(
        "4.3 4.6 4.9 5.2 5.5 5.8 6.1 6.4 6.7 7 7.25".split(),
        [438, 435, 425, 415, 395, 370, 350, 330, 300, 280, 260],
    )
]
U = Q(13, 20)
V = Q(19, 20)
A = Q(79, 25) * X * (1 - U * X) * (1 - X / 4)
C = X * (1 - X) * (1 - X / (4 * V))
C = C / C(Q(1, 4))
B = Q(79, 25) * X * (1 - Q(4, 5) * X) * (1 - X / 4)
T = [
    (Q(1, 16), Q(1, 8), data("0 19.73 -65")),
    (Q(1, 8), Q(3, 8), data("-0.001 11.28 -21.2 7.39")),
    (Q(3, 8), Q(3, 4), data("-0.001 6.885 -10.948 2.925")),
]


def expand(f):
    # Return polynomials in r for the expansion of f(rt).
    U = [Poly([]) for _ in range(4)]
    for i, c in enumerate(f.coeffs()):
        p = X**i
        for j in reversed(range(i + 1)):
            a = p[j] / P[j][j]
            U[j] += a * c * X**i
            p -= a * P[j]
        require(not p)
    return U


def moment(f, l, r, z, b, count=N):
    v = expand(f)
    h = count * v[0] - b
    j = h * h - z * z * sum(x * x / a for x, a in zip(v[1:], al))
    if l == r:
        require(h(l) > 0 and j(l) > 0, "moment", f, l, z, b)
        return
    interval(h - Q(1, 100), l, r)
    interval(j - 1, l, r)


def main(paper=False):
    if paper:
        table = [(Q(17, 5), 474), (Q(5), 425), (Q(6), 390), (Q(7), 290)]
        excess, count, energy, cap, limit = Q(7, 2), 2130, 283000, 283000, 620
    else:
        table, excess, count, energy, cap, limit = rows, R, N, E1, E0, 550
    require(T[0][2][1] < 2 * LO**2 and -T[0][2][2] > Q(2, 3) * HI**4)
    cos = Poly([(-1) ** j * (2 * LO) ** (2 * j) / fac(2 * j) for j in range(25)])
    for l, r, p in T[1:]:
        print("Cosine cells", l, r, interval(1 - 4 * (HI - LO) - cos - p, 0, 4 * r))
    interval(1 - A, 0, 4)
    interval(C.derivative(), 0, Q(1, 4))
    require(C(Q(1, 4)) == 1 and C[1] < 6)
    require(4 * V < 4)
    moment(B, 1, 1, table[-1][0], 4 * excess, count)
    last = Q(0)
    for index, (z, b) in enumerate(table):
        bound = min(cap, energy - 6000 * last**2)
        d = Q(bound) / b + 5 * excess
        m = int(d) + 1
        print("sqrt(Z) through", z, "e", b, "bad weight below", m)
        require(m < limit)
        if paper:
            require(m == [615, 521, 359, 249][index])
        moment(A, 1, 1, z, m + 4 * excess, count)
        moment(C, U, V, z, m + 6 * excess, count)
        for l, r, p in T:
            # use the integer ceiling of 2 pi sqrt(r) R
            a = 1
            while a * a < 4 * HI**2 * r * excess**2:
                a += 1
            moment(p, l, r, z, b + a, count)
        last = z
    require(6000 * last**2 > energy)


if __name__ == "__main__":
    main()
