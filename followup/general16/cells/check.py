"""Rational bounds for the cross polytope angles. Standard Python."""

from math import comb, factorial as fac, isqrt
from fractions import Fraction as Q
from functools import cache


def need(ok):
    if not ok:
        raise ArithmeticError("test failed")


def odd_atan(q):
    v = sum(Q((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(24))
    return v, v + Q(1, 49 * q**49)


a, b = odd_atan(5)
c, d = odd_atan(239)
pi0, pi1 = 16 * a - 4 * d, 16 * b - 4 * c
need(Q(314, 100) < pi0 < pi1 < Q(315, 100))


def root(j):
    u = 10**30
    v = isqrt(j * u * u)
    return Q(v, u), Q(v + 1, u)


L = 112
A = [fac(2 * j) // fac(j) for j in range(L + 1)]


@cache
def moments(m):
    # Coefficients of A(x)^(m-1), from the logarithmic derivative.
    v = [1]
    for i in range(1, L + 1):
        a, b = divmod(sum((m * j - i) * A[j] * v[i - j] for j in range(1, i + 1)), i)
        need(b == 0 and a >= 0)
        v.append(a)
    out = []
    for i in range(L + 1):
        # E[(1-Z)^i] with a single common denominator.
        w = fac(m + 2 * i - 1)
        z = sum((-1) ** j * v[j] * (w // (fac(i - j) * fac(m + 2 * j - 1))) for j in range(i + 1))
        out.append(Q(z * fac(i) * fac(m - 1), w))
        need(0 <= out[-1] <= 1)
    return out


@cache
def angle(n, j):
    m = n - j + 1
    if m == 1:
        return Q(1, 2), Q(1, 2)
    a = Q(j, j + 1)
    h = m // 2
    # Positive expansion after extracting (j/(j+1))^(m/2).
    s = Q(0)
    b = Q(1)
    for i, v in enumerate(moments(m)):
        u = b * v
        s += u
        r = a * Q(m + 2 * i, 2 * i + 2)
        b *= r
    need(r < 1)
    t = s + u * r / (1 - r)
    if m % 2:
        lo, hi = root(j + 1)
        w = a**h / (2 * fac(h))
    else:
        lo, hi = root(j)
        w = 2 ** (m - 2) * fac(h - 1) * a**h / fac(m - 1)
    return w * s / (hi * pi1**h), w * t / (lo * pi0**h)


def V(n):
    lo, hi = angle(n, 1)
    a, b = root(2**n)
    c = Q(2**n, 2 * n * fac(n))
    return c * a / hi, c * b / lo


def M(n, j):
    lo, hi = angle(n, 1)
    a, b = angle(n, j)
    c = Q(2**j * comb(n, j), 2 * n)
    return c * a / hi, c * b / lo


def interval(a, b, k=5):
    u = 10**k
    return (a * u).__floor__(), (b * u).__ceil__()


def run():
    print("Rational enclosures in units of 1/100000")
    for n in (15, 16):
        a, b = V(n)
        print(n, "volume", *interval(a, b), "edge", *interval(*M(n, 2)))
    need(V(15)[1] < Q(52, 5) and V(16)[0] > Q(17, 2))
    for j in range(2, 16):
        a, b = M(15, j)
        c, d = M(16, j)
        l = (a + (j == 2)) / d
        r = (b + (j == 2)) / c
        print("Ratio", j, *interval(l, r))
        need(0 < l <= r < Q(2, 3))
    hi = 3 * 2 * Q(52, 5) - 2 * Q(17, 2)
    lo = Q(3, 2) ** 8 * Q(17, 2)
    need(hi < 46 < 217 < lo)
    print("Vertex coefficient less than", hi, "and greater than", lo)
    print("PASS")


if __name__ == "__main__":
    run()
