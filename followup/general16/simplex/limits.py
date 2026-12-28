"""All decimal and spherical comparisons for near regular simplices."""

from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")

e = Q(".0001")
h = Q(".0008")
dx = e / 8
T = Q(17, 8)
# If d >= T-dx, then 17 common e-neighbors are impossible.
assert 17 * (1 + e - (T - dx) / 4) < 8
# For a full family, A=2X^tX differs little from I+J.
g = Q(".001")
assert 2 * e + h <= g
assert 2 * (1 + e) * g + 2 * e < Q(".0023")
m = Q("1.416")
assert m * m * (1 - g) > 2 * (1 + e)
assert e + dx + m * (4 * dx + e + 2 * e + e / 2 + m * h / 8) < Q(".001")
print("Band error estimates passed")

# Projection onto the orthogonal complement of two centers.
# Their squared norms are between 1 and 1+e. Existence of a
# common near contact x forces their sum to have squared norm >.99.
l = Q(".49")
assert (1 - h) ** 2 / (1 + e) > Q(".99")
assert (Q(".99") - 2 * (1 + e)) / 2 > l - 1 and (2 * (1 + e) - 1) / 2 < 1 - l


def radius(k):
    c = T / (k + 1)
    return T + dx - c * k * (T - dx - e) + c * c * (k * k * (1 + e) - comb(k, 2))


assert 4 * radius(5) < 1
dist = Q(".999999")


def cap(a, s):
    assert a < dist and 1 - dist / (2 * a) < s
    print("Squared radius", a, "cosine cap", s)


assert 2 * (dx + e / 2) ** 2 < (1 - dist) * l
cap(radius(2), Q(".194"))
assert 2 * ((e + h) / 2) ** 2 < (1 - dist) * l
cap(1 + e - Q(2, 3) * (1 - h) + (3 + 4 * e) / 9, Q(".251"))
assert e * e < 1 - dist
cap(Q(".75") + e, Q(".334"))
print("Projection estimates passed")


def zonal(n, order, t):
    v = [Q(1), t]
    for j in range(1, order):
        v.append(((2 * j + n - 2) * t * v[-1] - j * v[-2]) / (j + n - 2))
    return v


def check(n, cap, *zeros):
    s = Q(cap)

    def f(t):
        out = t - s
        for z in zeros:
            out *= (t + Q(z)) ** 2
        return out

    d = 2 * len(zeros) + 1
    A = [zonal(n, d, Q(i)) + [f(Q(i))] for i in range(d + 1)]
    for i in range(d + 1):
        m = A[i][i]
        A[i] = [x / m for x in A[i]]
        for j in range(d + 1):
            if i == j:
                continue
            u = A[j][i]
            A[j] = [x - u * y for x, y in zip(A[j], A[i])]
    coef = [v[-1] for v in A]
    assert sum(coef) == f(Q(1)) and min(coef) > 0
    bound = f(Q(1)) // coef[0]
    print(n, cap, "coefficients", *map(str, coef), "bound", bound)
    return bound


P = check(14, ".194", ".32")
Q1 = check(14, ".251", ".983", ".248")
Q2 = check(15, ".334", ".484", ".086")
assert (P, Q1, Q2) == (117, 211, 580)
C = (Q1 * P**2 + Q2 * P) * Q(1, 2)
assert C < Q(1478120)
print("Incidence coefficient", C)
# Six points in the remaining pattern cannot all meet the same two vertices.
beta = T / 3 * (1 - h) + (T - dx - e) / 3 - T / 9 * (3 + 4 * e)
a = 1 + e - Q(5, 12) - Q(2, 3) * (1 - h) + (3 + 4 * e) / 9
upper = 1 + e + T + dx - Q("2.4992")
assert upper < Q(".626") < 2 * beta
assert (2 * beta - Q(".626")) ** 2 > 4 * a * radius(2)
print("Six-point comparison passed")
