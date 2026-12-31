"""Exact theta, Laplace and inward-shift inequalities for the one-sided test."""

import sys
from pathlib import Path
from fractions import Fraction as Q

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from estimates import pi0, pi1, root, root_up, budget, lam, small_exp, expneg


def theta():
    q = Q(".21")
    assert expneg(pi0 / 2) < q
    x = 2 * q / (1 - q**8)
    base = Q(65536, 15)
    up = base / ((1 - q**8) ** 3 * (1 - x**4) ** 2)
    assert up < 4700
    q = Q(".074")
    assert expneg(pi0 / Q("1.2")) < q
    a = 1 + 2 * q**4 / (1 - q**4)
    x = 2 * q / (1 - q**8)
    lo = base * ((1 - x**2 / 3) / a) ** 3 * (1 - 16 * x**2 / 6) / a**12 / (1 + x**2) ** 6
    print("theta prefactors", float(lo), float(up))
    assert lo > 3500


def upper():
    rate = pi0 * root(6)
    assert rate > lam
    saddle = (
        64
        * 4700
        / pi0
        * root_up(Q(3, 8)) ** 7
        * small_exp(49 / (12 * rate))
        * root_up(2 / (6 * root(6)))
    )
    tail = (640 / pi0) * 6**7 * expneg(34 * pi0 - 6 * lam, 144) / (2 * pi0 * 34)
    print("upper prefactor", float(saddle), "+", float(tail))
    assert tail < 1 and saddle + tail < 2000 and 7 / Q(6) + lam < 12 * pi0


def lower(n=768):
    # z=ry ranges from .3 to .9. The exponent is convex in z.
    def exponent(z):
        return 6 * (2 * pi1 * z + 3 * pi1 / (4 * z) - lam)

    a, d = Q(".3"), Q(".6") / n
    total = 0
    for _ in range(n):
        b = a + d
        t = max(exponent(a), exponent(b))
        assert t >= 0
        term = (b**7 - a**7) / 7 / small_exp(t / 16, 10) ** 16
        total += Q((term * 10**14) // 1, 10**14)
        a = b
    assert a == Q(".9")
    ans = 64 * 3500 / pi1 * total
    print("lower prefactor", float(ans))
    assert ans > 1200


def incoming(n=4096):
    # Intervals for d. The cap charge is increasing past the threshold.
    top = [0, 0]
    for j in (1, 2):
        cut = root_up(8 * j * j)
        for i in range(n):
            a, b = cut * i / n, cut * (i + 1) / n
            t = (b + (8 * j * j - b * b) / 12) / j
            v = (b - (8 * j * j - b * b) / 12) / j
            p = (t * t - Q(1, 4)) ** 2 * max(0, t * t - 2)
            w = p * (6 / (6 + a)) ** 7 * expneg(lam * a, 36)
            if j == 1:
                assert w <= Q(".00045")
                top[0] = max(top[0], w)
            else:
                extra = w - Q(".0001")
                neg = max(-v, 0) ** 2
                assert extra <= Q(".038") * neg
                if extra > 0:
                    top[1] = max(top[1], extra / neg)
    print("step bounds", *(float(x) for x in top))


def combine():
    b2 = Q(765, 11)
    second = Q(1, 2) + Q(15, 2) * root_up(80 * budget / (4319 * b2))
    print("second moment upper", float(second))
    assert second / 2 < Q(".251")
    charge = 2 * Q(".00045") + Q(".0001") + Q(".038") * Q(".251")
    assert charge < Q(".0106")
    u = Q(".0096") + Q(".0106") * Q(5, 3)
    v = 6 * budget * 96 * 80 / 4320
    ans = (root_up(u) + root_up(v)) ** 2
    print("upper cost", float(ans))
    assert ans < Q(".031") < Q(".034")


if __name__ == "__main__":
    assert __debug__
    theta()
    upper()
    lower()
    incoming()
    combine()
    print("PASS")
