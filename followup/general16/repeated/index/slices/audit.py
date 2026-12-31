"""Independent exact check, reading the final table from the TeX source.

Keep every possible d. At the six-exponent cutoff evaluate both index
terms before summing and maximize separately over the cases in Lemma 4.
Use a dyadic upper square root throughout.
"""

from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path
import re


def root(e):
    assert 0 <= e < 128
    return F(isqrt(1 << (128 - e)) + 1, 1 << 64)


def price(k, req, j, m, d):
    low = 16 - 2 * k
    h = 16 - 2 * m + d
    assert h >= low
    T = req + ((req + low - 1) // low) * (h - low)
    one = 2 * (16 - m) + T - 2 * h
    half = 14 + T - h
    raw = root(one) + root(half)
    if j == m:
        if k < 5 or d > 0:
            return (1 << m) * raw
        # Coarser lattice. Use D1(C0) and the loss of one binary bit.
        return min((1 << m) * raw, root(T) + 2 * root(half))
    if k < 5:
        return (1 << min(m - 1, d)) * raw
    if d > 0:
        # Either one less sign choice or one additional sign equation.
        return (1 << (d - 1)) * raw
    # Extra denominator at height three, or shift by a quarter.
    return max((root(one + 1) + root(half + 1)) / 2, root(one) / 4 + root(half) / 2)


def run():
    data = Path("slices.tex").read_text()
    table = re.findall(r"^(\d+)&(\d+)&(\d+)&([0-9.]+)&([0-9.]+)\\", data, re.M)
    assert len(table) == 10
    for a, b, c, f, g in table:
        low, u, k = int(a), int(b), int(c)
        assert low == 16 - 2 * k
        q = F(g)
        error = F(0)
        for j in range(k):
            for m in (j, j + 1):
                coef = comb(17, m) * F(1, 2**j) * (F(1, 2**j) - F(1, 2**k))
                value = max(price(k, u, j, m, d) for d in range(m + 1))
                error += coef * value
        bound = q * (q - F(1, 2**k) - F(1, 128))
        print(low, u, "actual <=", error, "< table", f, "<", bound)
        assert error < F(f) < bound
    print("All 10 estimates pass")


if __name__ == "__main__":
    run()
