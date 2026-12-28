"""Exhaust the remaining small denominators using only integers."""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod

if not __debug__:
    raise RuntimeError("Enable assertions")


def denominators():
    primes = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    assert 36 * 41 > 37**2
    for use in product((False, True), repeat=len(primes)):
        factors = [p for p, t in zip(primes, use) if t]
        if 6 * prod(isqrt(100 * p) - 10 for p in factors) > 31 * 10 ** len(factors):
            continue
        for a, b in product([1, 2, 4, 8, 16], [1, 3]):
            yield a * b * prod(factors)


def check(q):
    units = {a for a in range(q) if gcd(a, q) == 1}
    squares = {a * a % q for a in units}
    while units:
        a = min(units)
        orbit = {a * t % q for t in squares}
        assert orbit <= units
        units -= orbit
        if max(orbit) * 2 <= q:
            continue
        edge = max(min(2 * j - q, 2 * q - 2 * j) for j in orbit)
        assert 30 * edge >= q
        if 12 * edge < q:
            print("Near edge", q, sorted(orbit), "width", Fraction(edge, 2 * q))
        yield Fraction(edge, 2 * q)


q = sorted(denominators())
print("Denominators", len(q), "largest", max(q))
widths = [w for n in q for w in check(n)]
print("Orbits meeting the open second half", len(widths), "minimum", min(widths))
