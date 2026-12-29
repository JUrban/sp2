"""Enclose the curvature contribution from squared lengths 6 through 98.

The paper handles larger indices analytically. Uses Python 3 and python-flint.
"""

import argparse
from flint import fmpz_poly, arb, ctx


def require(cond, *data):
    if not cond:
        raise ArithmeticError(*data)


def counts():
    # Coordinates indexed by the binary four-space.
    dist = [0] * 17
    for word in range(1 << 16):
        if word.bit_count() % 2:
            continue
        i = 0
        for j in range(16):
            if word & (1 << j):
                i ^= j
        if i == 0:
            dist[word.bit_count()] += 1
    require(sum(dist) == 2048, dist)
    print("Hamming weight counts", dist)
    q = fmpz_poly([0, 1])
    even = sum(q ** (x * x) for x in range(-10, 11, 2))
    odd = sum(q ** (x * x) for x in range(-9, 10, 2))
    half = sum(q ** (4 * x * x + 2 * x) for x in range(-5, 6))
    L = sum(n * even ** (16 - i) * odd**i for i, n in enumerate(dist) if n)
    L += 2048 * q**4 * half**16
    require([int(L[i]) for i in range(9)] == [1, 0, 0, 0, 4320, 0, 61440, 0, 522720])
    require(all(L[i] == 0 for i in range(1, 100, 2)))
    return {i: int(L[i]) for i in range(6, 100, 2)}


def theta(t, order):
    # For q <= exp(-pi) the omitted sums are bounded by twice their first terms.
    q = (-arb.pi() * t).exp()
    require(q < arb(1) / 20)
    n = order
    d = sum(q ** (j * (j + 1)) for j in range(n)) + arb(0, (2 * q ** (n * (n + 1))).upper())
    e = arb(0, (4 * q ** (n * n)).upper())
    b = 1 + 2 * sum(q ** (j * j) for j in range(1, n)) + e
    c = 1 + 2 * sum((-q) ** (j * j) for j in range(1, n)) + e
    return 16 * q * d**4, b**4, c**4


def radial(i, m, order):
    # Evaluate R=J/6-psi from cardinal.pdf at the right endpoint.
    t = arb(i) / m
    if i < m:
        a, b, c = theta(1 / t, order)
        a, b, c = c / t**2, b / t**2, a / t**2
    else:
        a, b, c = theta(t, order)
    val = c / (6 * (a * b) ** 2) - ((a + b) * (b / a).log() - 2 * c) / (a * b * c**2)
    require(val > 0, i, val)
    return val


def main(m, order):
    N = counts()
    pi = arb.pi()
    k = {n: max(2, n // 2 - 2) for n in N}
    A = {n: arb(N[n] * k[n] ** 2 * n) / (15 * 4320) for n in N}
    # R(t) is increasing. Collapse [0,1/8] into a single rectangle.
    require(m % 8 == 0 and m >= 1024)
    div = m // 8
    first = pi * radial(div, m, order) * sum(A.values()) / 8
    last = sum(2 * A[n] * (-4 * pi * (n - 4)).exp() / (1536 * (n - 4)) for n in N)
    require(first < arb(1) / 10**16 and last < arb(1) / 10**12, first, last)
    print("first eighth, upper", first)
    print("above eight, upper", last)
    coeff = [A[2 * j] for j in range(3, 50)]
    areas = arb(0)
    for i in range(div + 1, 8 * m + 1):
        z = (-pi * (i - 1) / m).exp()
        p = coeff[-1]
        for j in range(len(coeff) - 2, -1, -1):
            p = p * z + coeff[j]
        areas += radial(i, m, order) * p * z**3
    middle = pi * areas / m
    print("rectangles", 8 * m - div, "upper", middle)
    bound = first + middle + last
    print("total through 98, upper", bound)
    require(bound < arb(133) / 10**6, bound)
    c0 = (arb(5) / 16 - 2 * arb(16).log()) / 4
    gamma = -8 * (c0 - arb(4320) / 6144) / 4320
    base = gamma / 8 - arb(1) / 3072
    print("contact lower before costs", base, "slope", gamma)
    require(base > arb(140) / 10**6, base)
    require(gamma > arb(37) / 10000, gamma)
    print("PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--strict", action="store_true")
    args = parser.parse_args()
    ctx.prec = 384 if args.strict else 288
    main(4096, 15) if args.strict else main(2048, 12)
