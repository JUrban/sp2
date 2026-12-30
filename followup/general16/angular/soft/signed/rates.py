"""Rational constants for the full-annulus volume calculation."""

from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "slopes"))
from shells import Rprime, moment

if __name__ == "__main__":
    assert __debug__
    for s, counts in [(4, [1710, 1024, 280, 0, 1]), (6, [1260, 1080, 378, 72])]:
        for j in range(4):
            assert sum(
                (1 if k == 0 else 2) * t * k ** (2 * j) for k, t in enumerate(counts)
            ) == 4320 * moment(s, j)
        print("Moment row for", s, counts)
    C = Q(24576, 5)
    chords = {4: 280, 6: 1024, 8: 1710, 10: 1024, 12: 280, 16: 1}
    dsum = sum(Rprime(d) * n * d / 4 for d, n in chords.items())
    slope4 = -2 + Q(1, 60)
    slope6 = -Q(256, 6**5) - Q(1, 60)
    gap = Rprime(6) * 72 / 2 + slope6
    assert (dsum, slope4, slope6, gap) == (-Q(15, 8), -Q(119, 60), -Q(723, 14580), Q(2801, 311040))
    print("Signed contact slope", dsum, "D slopes", slope4, slope6)
    print("Compression gap at six", gap)
    correction = dsum - slope4
    ratio = 1 - correction * 2160 / C
    # Sum of positive changes over ordered six-pairs is at most
    # 4 * 1024 / 72 times the total contact stretch. The signed sum
    # is 6 * 61440 per unit squared dilation.
    factor = 4 * Q(1024, 72) - Q(6 * 61440, 4 * 4320)
    assert factor == Q(320, 9)
    lower = ratio - gap * factor * 2160 / C
    assert lower == Q(807893, 995328) and lower > Q(4, 5)
    assert ratio == Q(3901, 4096)
    print("Upper compression relative to total stretch", factor)
    print("Retained volume fractions", lower, ratio)
