"""Verify numerical inequalities, not the structural arguments, in finitebands.tex.

Only use integer and rational operations. All large powers of variable
parameters are bounded using their exponents and elementary lower bounds.
"""

from fractions import Fraction as Q


def check():
    F = Q("15.998")
    H = Q("11.99")
    assert F > 16 * Q(20071, 24576)
    assert 3 * F / 4 > H
    assert 8 < (259 - 256) ** 2
    assert (259 / (F - 14)) ** 2 < 17000
    assert 256 / H < 22
    assert 9 * 256 / H < 200
    print("Initial covolume and translate counts passed")

    # b>=34000 and u>=b. In order, the bound on det(bG), translate
    # count, N, update of d, update of rows, and Fejer error for r<=u.
    B = 2 * 17000
    assert 484 < B ** (25 - 16) and 200 < B ** (25 - 8)
    assert 2 * B**2 <= B**3 and 3 * 16 <= 48
    assert 1 + 1 + 1 + 404 <= 512 and 1 + 404 + 1 <= 512
    assert 1 - 404 + 2 * 200 < 0
    assert 16 * Q(B) ** (4 + 3 * 48 - 200) < Q("0.0001")
    print("Parameter updates, Fejer and trimming bounds passed")

    hh = 1 + Q(8, 9) + Q(19, 4) + Q(121, 22)
    assert 2 * hh / 16 < Q("1.52")
    for start, target in [(F, Q("15.902")), (Q(16), Q("15.904"))]:
        available = start - Q("0.0001")
        assert available - 11 > 0 and (available - 11) ** 2 > Q("1.52")
        gap = available - target - Q("1.52") / target
        assert gap > 0
        print("Mass", start, "target", target, "gap", gap)

    # Square both sides to check the lower bound on R=b^12.
    assert B ** (2 * 12 - 15) > (22 * 2**16 * 3**15) ** 2
    assert 32 * 10**8 < B ** (20 - 13 - 1)
    assert Q(16, 10**8) < Q(1, 10**6)
    assert (Q(1, 10**6) - Q(16, 10**8)) * B**20 > 2
    assert 16 < B ** (50 - 40) and 3 < 50
    assert Q("15.901") * Q(999999, 1000001) ** 16 > Q("15.9")
    assert 1 + 2 * B**27 < B**28 and 28 * 16 < 9 * 50
    assert Q("15.902") - Q("15.901") == Q("0.001")
    assert Q("15.904") - Q("15.901") == Q("0.003")
    print("Cover, cube separation, periodic mass and matching counts passed")


if __name__ == "__main__":
    check()
