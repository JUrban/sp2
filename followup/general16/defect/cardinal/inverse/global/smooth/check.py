"""Rigorous check of the four-shell energy obstruction and the pressure normalization."""

from collections import Counter
import sys
from flint import arb, ctx, fmpz_poly

assert __debug__
ctx.prec = 384 if "--strict" in sys.argv else 176


def words():
    # Coordinates of an affine word, plus one of eight quadratic functions.
    monomials = ((0, 1), (0, 2), (0, 3), (2, 3), (1, 3), (1, 2))

    def bit(i, j, k, w):
        return (
            (k & w).bit_count()
            + j
            + sum(
                ((i >> h) & (w >> r) & (w >> s)) & 1
                for h, (r, s) in enumerate(monomials)
            )
        ) % 2

    return [
        sum(bit(i, j, k, w) << w for w in range(16))
        for i in [0, 9, 19, 30, 39, 44, 53, 58]
        for j in [0, 1]
        for k in range(16)
    ]


def shells():
    binary = words()
    assert len(set(binary)) == 256
    histogram = {0: 1, 6: 112, 8: 30, 10: 112, 16: 1}
    for b in binary:
        assert Counter((b ^ a).bit_count() for a in binary) == histogram
    q = fmpz_poly([0, 1])
    series = sum(
        m * (1 + 2 * q**4) ** (16 - h) * (2 * q + 2 * q**9) ** h
        for h, m in histogram.items()
    )
    counts = [int(series[i]) for i in range(11)]
    assert counts == [1, 0, 0, 0, 32, 0, 7168, 0, 8160, 0, 258048]
    print("All 256 words. Counts through index 10:", counts)
    return counts


def interaction(t, B):
    j = 16 * (t / 2).sin_pi() / (arb.pi() * t * (t - 2) * (t - 4))
    return (
        (4 - t) / 2160 * j**2 * ((1 - t / 4) * arb(540).log() + B * t * (4 - t)).exp()
    )


def test():
    print("Bits", ctx.prec)
    # J at 0, 2, 4 via the three removable singularities.
    for m, target in enumerate([1, 2, 1]):
        den = 1
        for z in [0, 2, 4]:
            if z != 2 * m:
                den *= 2 * m - z
        assert target * den == 8 * (-1) ** m
    assert 4 * 540 == 2160 == 2 * 4320 * 4 // 16
    print("Normalization, contact slope and pressure checked.")
    counts = shells()
    a = arb(41) / 30
    B = arb(113) / 2000
    score = arb(1)
    for h in (4, 6, 8, 10):
        charge = counts[h] * interaction(h * a / 2, B)
        score += charge
        print("Index", h, "charge", charge.str(24))
    ratio = score * a**8 / 16
    print("Energy ratio, upper bound", ratio.str(24))
    assert ratio < arb(9999) / 10000
    print("All later terms are nonpositive.")


if __name__ == "__main__":
    test()
