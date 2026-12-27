"""Optional exact arithmetic check for the squared-distance-ten lemma.
This directly enumerates multisets in the last case split instead of
using the inequalities in the text. Uses only Python's standard library.
"""

from functools import cache
from fractions import Fraction as F


# Design moments via all pairings, with letters 0 and 1 for b and w.
def moments(a, p):
    def dot(i, j):
        return [a, p, 10][i + j]

    @cache
    def wick(word):
        if not word:
            return F(1)
        return F(4, 16 + len(word) - 2) * sum(
            dot(word[0], word[j]) * wick(word[1:j] + word[j + 1 :]) for j in range(1, len(word))
        )

    return lambda i, j: 2160 * wick((0,) * i + (1,) * j)


# Direct enumeration of possible tuples of v values on t=4 lines.
# The factors 4*v^3-v are nonnegative here.
@cache
def possible(total, high, squares, cubes):
    if min(total, squares, cubes) < 0:
        return False
    if high == 0 or total == 0:
        return squares == cubes == 0
    if squares > total * high**2 or cubes > total * (4 * high**3 - high):
        return False
    return any(
        possible(total - i, high - 1, squares - i * high**2, cubes - i * (4 * high**3 - high))
        for i in range(total + 1)
    )


def Q(t):
    return t * t * (t * t - 1) * (t * t - 4)


def check():
    for j in range(6):
        assert Q(j) % 360 == 0
    assert Q(F(1, 2)) == F(45, 64)
    assert (Q(F(1, 2)) / 360).denominator == 512
    for a in (4, 8):
        for p in range(a // 4 % 2, 9, 2):
            if p * p > 10 * a:
                continue
            mom = moments(a, p)
            assert mom(0, 6) - 5 * mom(0, 4) + 4 * mom(0, 2) == 201600
            assert mom(2, 0) == 540 * a and mom(4, 0) == 360 * a * a and mom(6, 0) == 360 * a**3
            # m2b is sum of 4*v*v-1, m3b is sum of 4*v**3-v.
            m2b = (4 * mom(4, 2) - 16 * mom(2, 2) - mom(4, 0) + 4 * mom(2, 0)) / 192
            m3b = (4 * mom(3, 3) - 16 * mom(1, 3) - mom(3, 1) + 4 * mom(1, 1)) / 48
            if a == 4:
                assert m2b not in (0, 4 * p * p - 1)
                continue
            assert m2b == 130 + 28 * p * p and m3b == 225 * p + 12 * p**3
            for d in range(31):
                n = [1680 - 56 * d, 120 + 28 * d, 240 - 8 * d, d]
                for j in [2, 4, 6]:
                    assert sum(m * (i + 1) ** j for i, m in enumerate(n)) == mom(j, 0)
                if n[0] + n[2] == 0:
                    # Control for false negatives. The ordinary integral
                    # case has formal solutions at p=4,6,8 only.
                    assert possible(d, min(5, p), (m2b + d) / 4, m3b) == (p >= 4)
                elif (n[0] + n[2]) % 512 == 0:
                    assert d in [6, 14, 22]
                    assert not possible(d, min(5, p), (m2b + d) / 4, m3b)
                    print("p =", p, "d =", d, "excluded")
    print("All arithmetic checks passed, including integral controls.")


if __name__ == "__main__":
    check()
