"""All scalar estimates for the two-direction inward transfer. Exact fractions."""

from fractions import Fraction as Q
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from moments import B, T, A, cap
from estimates import root, root_up, expneg, small_exp

p = Q("3.14159")
q = Q("3.14160")
l = Q("7.68")
r = 5


def tails():
    # Bound H on y <= 1/4, using the proof of Lemma 3 in frequency.pdf.
    angle = Q("8.04")
    eps = Q(".35")
    g = Q(".979")
    assert angle * expneg(p) < eps and 1 - eps**2 / 6 > g
    assert (Q(2, 15) / g**2 + Q(1, 18) / g**4) * 64 * angle**3 < 6700
    k = p * root(Q(6))
    assert k > l
    a = (
        16384
        * 6700
        / p
        * root_up(Q(3, 8)) ** 7
        * small_exp(49 / (10 * k))
        * root_up(2 / (5 * root(Q(6))))
    )
    assert a < 870000
    mid = 16384 / p * 24000 / 4**6 * 5**7 * expneg(p * (3 + Q(25, 2)) - l * 5) / (38 * p - 24)
    assert mid < 1000
    large = 163840 * 5**7 * expneg(p * 23 - l * 5) / (2 * p**2 * 23)
    assert large < 1 and 7 / Q(5) + l < 5 * p
    print("modular prefactors < 870000, 1000, 1")
    assert p**2 * 25 / 8 > 30
    assert 2**16 * expneg(Q(30 * 5)) < Q(1, 2)
    assert 2 * 4**16 * expneg(Q(30 * 4)) < Q(1, 1000)
    assert (q * small_exp(Q(1)) / 8) ** 8 * 16 * Q("1.001") < 28
    assert 8 * Q(15, 25) < l
    # r>=10, integrate the ball bound, allowing for the angular tilt
    assert 7 * Q(1, 10) + l > 0 and l > Q(9, 10)
    tail = 28 * 10**6 * 10**9 * expneg(l * 10 - 8, 144) * (1 + 7 / (10 * l)) / (1 - 9 / (10 * l))
    core = 28 * 10**6 * 5**9 * expneg(5 * l, 110)
    assert core + tail < B
    print("tilted marked tail < 0.0012")


def bessel():
    # Omega_18 at 2 pi sqrt(U). Degree 17 alternating lower bound.
    delta = (T - A) / 1024
    f = math.factorial
    for j in range(1024):
        t = A + j * delta
        u = Q(2) + Q(49, 64) - Q(7, 8) * t
        a = p * p * (u - Q(7, 8) * delta)
        b = q * q * u
        assert 0 < a <= b < 18
        omega = sum((a if i % 2 == 0 else -b) ** i * f(8) / (f(i) * f(8 + i)) for i in range(18))
        assert omega > 0
        assert 16 * cap(t + delta) * f(8) < 17000 * p**8 * omega**2
    print("tilted angular sampling < 17000 (1024 intervals)")


def loss(x, y, w):
    # z in [x,y], z^2<=w. Upper bound on W(r)/W(u) for u>=5.
    if x * x > w:
        return 0
    delta = x + root(25 + x * x - w) - 5
    assert delta >= 0
    v = expneg(l * delta, 48)
    if l * (w - y * y) >= 14 * y:
        v *= (5 / (5 + delta)) ** 7
    return v


def incoming():
    high = [Q(0)] * 4
    med = Q(0)
    pairs = {c: Q(0) for c in range(-8, 5)}
    joint = Q(0)
    step = Q(1, 1000)
    for i in range(1200, 2830):
        x = i * step
        y = x + step
        g = cap(y)
        if x >= T:
            v = [
                g * loss(x, y, 8),
                g * loss(2 * x, 2 * y, 32),
                g * expneg(l * x, 52),
                g * expneg(4 * x - 4, 38),
            ]
            high = [max(a, b) for a, b in zip(high, v)]
        else:
            med = max(med, g * loss(x, y, 8))
            for c in range(-8, 5):
                pairs[c] = max(pairs[c], (5 - c) * g * g * loss(2 * x, 2 * y, 16 + 2 * c))
                joint = max(joint, (5 - c) * g * g * expneg(4 * x - 2 - Q(c, 4), 32))
    print(
        "maxima (decimal display)",
        *[float(v) for v in [*high, med, pairs[4], max(pairs[c] for c in pairs if c <= 3), joint]],
    )
    assert high[0] < Q(".00023") and high[1] < Q(".0108") and high[2] < Q(".00002")
    assert high[3] < Q(".68") and med < Q(".00201")
    assert pairs[4] < Q(".0094") and max(pairs[c] for c in pairs if c <= 3) < Q(".00087")
    assert joint < Q("5.8")
    u = (
        2 * Q(".00023")
        + Q(".0108")
        + 2 * Q(".00002")
        + 4 * Q("3.52") * Q(".00201")
        + 4 * (Q(".09") * Q(".0094") + Q(".00087"))
    )
    v = (2 * 5 * Q(".68") + 4 * 6 * Q("5.8")) * Q(".014") * B
    assert u < Q(".047") and v < Q(".0025")
    assert (root_up(Q(".047")) + root_up(Q(".0025"))) ** 2 < Q(".072")
    print("upper after the norm triangle < 0.072, below 0.077")
    assert Q(16 * 13, 4320) < Q(".049")
    assert v * 49 / 14 < Q(".0086")
    assert (root_up(Q(".047")) + root_up(Q(".0086"))) ** 2 < Q(".096")
    assert Q(".34") - Q("1.32") ** 2 / (4 * (5 - T * T)) > Q(".115")
    print("infinite invariant measure upper < 0.096, below 0.115")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    tails()
    bessel()
    incoming()
