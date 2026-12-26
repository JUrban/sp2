"""Small rational inequalities for kummer.md.

The exponential bounds use a positive Taylor series with a geometric tail.
The only reference import is the horizontal code.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import comb, factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "constructions/kummer26"))
from coordinates import residue_masks


@cache
def exp_minus(x):
    """Enclose exp(-x) by rational multiples of 10^-30."""
    assert isinstance(x, Q) and x >= 0
    unit = 10**30
    if x > 100:
        return Q(0), Q(1, unit)
    # e^100 > 2^100 > 10^30
    power = total = Q(1)
    for k in range(1, 202):
        power *= x / k
        total += power
    lo = unit // (total + power)
    hi = unit // total + 1
    return Q(lo, unit), Q(hi, unit)


def up(x):
    return exp_minus(x)[1]


def down(x):
    return exp_minus(x)[0]


def theta(start, step, a):
    """Upper bound for sum_{k>=0} exp(-a(start + k step)^2)."""
    x = start + 10 * step
    summands = (up(a * (start + k * step)**2) for k in range(10))
    return sum(summands) + up(a * x**2) / (1 - up(a * ((x + step)**2 - x**2)))


def horizontal(a):
    # 4 times a dual vector belongs to D24*. Enumerate integer vectors
    # by parity, forgetting all but the weight-2 and evenness tests.
    z0 = 1 + 2 * theta(2, 2, a / 16)
    z1 = 2 * theta(1, 2, a / 16)
    zh = 2 * theta(Q(1, 2), 1, a / 16)
    return (zh**24 + z0**24 - 1 + 2*z0**22*z1**2
            + sum(comb(24, i)*z0**(24-i)*z1**i for i in range(4, 25, 2)))


def whole(a):
    # Rectangle of sides 4 and 2h, h < 3.46. Only equal parities
    # contribute at zero horizontal frequency.
    def terms(length):
        return 1 + 2*theta(2, 2, a/length**2), 2*theta(1, 2, a/length**2)
    u, v = terms(4)
    w, z = terms(Q('6.92'))
    return u*w + v*z - 1 + horizontal(a)*(u+v)*(w+z)


def check():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    masks = residue_masks()
    repeated = [(i, j) for i, j in combinations(range(24), 2)
                if all(((x >> i) ^ (x >> j)) % 2 == 0 for x in masks)]
    assert len(repeated) == 2 and 2**24-1 in masks
    print("Pairs of identical code coordinates", repeated)
    pi0, pi1 = Q("3.14159"), Q("3.14160")
    # Classical Machin identity pi = 16 atan(1/5) - 4 atan(1/239).
    def atan(k, count):
        return sum(Q((-1)**i, (2*i+1)*k**(2*i+1)) for i in range(count))
    assert pi0 < 16*atan(5, 6)-4*atan(239, 5)
    assert 16*atan(5, 5)-4*atan(239, 6) < pi1
    sigma, tau = Q("1.8"), Q("1.7")
    for t in (tau, sigma):
        a = 2 * pi0**2 * t**2
        assert horizontal(a) < Q("0.14")
        assert horizontal(2*a) < Q("0.000006")
    assert whole(a) < Q(".10")
    assert whole(2*a) < Q(".00015")
    print("Horizontal theta tails below 0.14 and 0.000006 for t >= 1.7")
    print("Motif Fourier tails below 0.10 and 0.00015 at t = 1.8")
    radius = Q("14.95")
    arg = radius**2 / (2*sigma**2)
    tail = up(arg) * sum(arg**j / factorial(j) for j in range(13))
    assert tail < Q(".00001")
    print("Gaussian truncation loss below 0.00001")
    density_factor = Q("6.9") / (8 * pi1 * sigma**2)
    assert density_factor > Q(".084")
    for t in (tau, sigma):
        # Moment bound, using e > 2.7.
        b = 48*(1+Q(".000006")) + 8*Q(".14")/Q("2.7")
        assert b < Q("48.5")
    def lower(t, radius, vertical_sq):
        assert tau <= t <= sigma
        return (density_factor * down(vertical_sq/(4*sigma**2))
                * (t/sigma)**24
                * (Q(".99999") - Q("48.5")*t**2 / (radius**2-vertical_sq)))
    assert lower(tau, Q("12.95"), Q(16)) > Q(".00046")
    assert lower(sigma, 17, Q(48)) > Q(".00070")
    print("Untruncated masses per selected translate above 0.00046 and 0.00070")
    # Bad horizontal Gaussian mass, and tail at radius 17 using t'=2.4.
    c = down(32 / (4*sigma**2))
    assert c/(1+c) > Q(".077")
    scale = Q("2.4")
    tail = ((scale/sigma)**24 * up(Q(17**2, 4)*(sigma**-2-scale**-2))
            * (1+Q(".000006")))
    assert tail < Q(".058")
    assert density_factor * Q(".019") / 2 > Q(".00070")
    print("Untruncated missing mass under horizontal failure above 0.00070")


if __name__ == "__main__":
    check()
