"""Short-shell transport and curvature estimate for every periodic even optimum.
Run with Python, python-flint and assertions on. Uses the inverse CDF checker.
"""

import sys
from pathlib import Path
from math import isqrt, prod
from fractions import Fraction as Q
from flint import fmpz_poly, arb

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from audit import masses, unit, mesh, pi, strict

N = 4320
r0 = Q(14, 101)
limit = 128


def counts():
    # Theta series in the integer and half-integer coordinates of Barnes-Wall.
    q = fmpz_poly([0, 1])
    even = sum(q ** (x * x) for x in range(-12, 13, 2))
    odd = sum(q ** (x * x) for x in range(-11, 12, 2))
    half = sum(q ** (4 * x * x + 2 * x) for x in range(-6, 7))
    dist = {0: 1, 4: 140, 6: 448, 8: 870, 10: 448, 12: 140, 16: 1}
    A = (
        sum(num * odd**k * even ** (16 - k) for k, num in dist.items())
        + 2048 * q**4 * half**16
    )
    assert limit == 128
    assert all(A[n] == 0 for n in range(1, limit, 2))
    assert [int(A[n]) for n in range(0, 10, 2)] == [1, 0, N, 61440, 522720]
    return {n: int(A[n]) for n in range(4, limit, 2)}


def weight(j):
    return Q(j * j * (j * j - 1) * (j * j - 4), 360)


def possible(n):
    return min(n // 2, isqrt(4 * n))


def bound(m, t):
    # number of contacts at product t against a squared-m displacement
    if m == 4:
        return {0: 1710, 1: 1024, 2: 280, 4: 1}.get(abs(t), 0)
    if m == 6:
        return {0: 1260, 1: 1080, 2: 378, 3: 72}.get(abs(t), 0)
    x = Q(t * t, m)
    even = 1 + Q(48, 5) * (x - Q(1, 4)) ** 2
    odd = 4 * x + 18 * x * (x - Q(2, 3)) ** 2
    return N / ((2 if t else 1) * max(even, odd))


roots = {
    (6, 1): (-3, -2, -1, 0, 3),
    (6, 0): (-3, -2, -1, 1, 2),
    (6, -1): (-3, -2, 0, 1, 3),
    (8, 1): (-4, -2, -1, 3, 4),
    (8, 0): (-4, -3, -2, 2, 3),
    (10, 1): (-5, -2, -1, 3, 4),
}


def second(m, t):
    # coefficients on full and longitudinal squared increments of the second edge
    if m == 4:
        T = bound(4, t)
        u = Q(16 - t * t, 60)
        return T * u, T * ((1 - Q(t, 4)) ** 2 - u / 4)
    rr = roots[m, t]
    den = prod(t - i for i in rr)
    f = [Q(1, den)]
    for i in rr:
        f = [a - i * b for a, b in zip([Q(0)] + f, f + [Q(0)])]
    moment = [4320, 0, 1080 * m, 0, 720 * m * m, 0, 720 * m**3, 0]
    assert len(f) == 6
    k = possible(m)
    for x in range(-k, k + 1):
        assert sum(c * x**i for i, c in enumerate(f)) >= int(x == t)
    a, b, c = [sum(g * h for g, h in zip(f, moment[d:])) for d in range(3)]
    A = (4 * a - c / m) / 15
    B = a - 2 * b / m + c / m**2 - A / m
    assert min(A, B) >= 0
    return A, B


def root(x):
    # exact upper bound within 10^-8
    assert x >= 0
    k = 10**8
    return Q(1 + isqrt(x.numerator * k**2 // x.denominator), k)


def transport(sizes):
    D = {4: Q(1)}
    H = {4: r0}
    assert Q(101, 14) * r0 == 1
    for n in range(6, limit, 2):
        k = possible(n)
        normal = n * (n - 2) * (n - 3)
        B = Q()
        W = Q()
        for j in range(3, k + 1):
            m = n + 4 - 2 * j
            t = 4 - j
            cost = weight(j) * sizes[m] / (normal * sizes[n])
            B += cost * bound(m, t) * D[m]
            if 8 <= n <= 12:
                a, b = second(m, t)
                W += cost * (a * D[m] + b * H[m])
        D[n] = (1 + root(B)) ** 2
        if n == 6:
            H[n] = 1 + 2 * r0
        elif n <= 12:
            c = Q(n**3 - n * n, 96)
            d = (n * (Q(n * n, 6) - Q(n, 4)) - 4 * c) / 15
            assert c >= d / 4 and d >= 0
            U = Q(6 * (k * k - 4), normal) * (c * r0 + d * (1 - r0 / 4))
            H[n] = (root(U) + root(W)) ** 2
        else:
            H[n] = n * D[n]
        if n <= 20 or n % 16 == 0 or n == limit - 2:
            print(
                "shell %3d  D <= %18.4f  H <= %18.4f"
                % (n, -(-10000 * D[n] // 1) / 1e4, -(-10000 * H[n] // 1) / 1e4)
            )
    return H


def ray():
    s = arb(limit)
    u = s - 4
    price = (
        pi
        * 2**24
        * 720
        / (1536)
        * (10 / (pi * u)) ** 7
        * (-pi * (24 * u / 5).sqrt()).exp()
    )
    first = price * 9 * 65536 * (2 * s) ** 2 * (1 + (2 * s).sqrt()) ** 16
    print("twice the dyadic bound", (2 * first).str(10))
    assert 2 * first < arb(1) / 10**6
    return arb(1) / 10**6


def f(x):
    return arb(x.numerator) / x.denominator


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    sizes = counts()
    H = transport(sizes)
    assert 2**24 * (-30 * pi).exp() / 10**6 < arb(1) / unit
    mass = masses()
    assert sum(mass) == unit and min(mass) >= 0
    cost = arb(0)
    print("CDF grid", mesh)
    for n in range(6, limit, 2):
        u = n - 4
        z = (-pi * u / (2 * mesh)).exp()
        val = arb(0)
        for x in reversed(mass):
            val = val * z + x
        add = val * f(H[n]) * sizes[n] / (unit * 768 * u * N)
        if n <= 16:
            print(n, add.str(12))
        cost += add
    print("sum below 128", cost.str(14))
    total = cost + ray()
    print("upper with ray", total.str(14))
    assert total < arb(18) / 10**5
    gamma = -8 * ((arb(5) / 16 - 2 * arb(16).log()) / 4 - arb(N) / 6144) / N
    assert gamma > arb("0.00372")
    slope = Q(372, 10**5) - Q(18, 10**5) / r0
    base = slope * r0 - Q(1, 3072)
    extra = slope * Q(150, 101) - Q(6 * N, 3072**2)
    assert base > Q(9, 10**6) and extra > 0
    print("remaining coefficients", base, extra)
    print("curvature passed")


if __name__ == "__main__":
    main()
