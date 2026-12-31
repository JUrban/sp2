"""Rational check of the room for a diffuse part in the angular descent."""

from fractions import Fraction as Q
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from estimates import root_up, budget


def verify():
    ratio = 2 + Q(540**2 * 174 * 5, 768 * 4319)
    assert ratio < 80
    Dcap = Q(7, 6) * budget
    lost = 8 * 80 * Dcap / 4320
    pmax = (8 - Q(1, 4)) ** 2 * 6
    assert pmax < 361
    mean = Q(7, 96) / 2 - 4 * root_up(80 * Dcap / 4319)
    good = mean - lost * pmax / 2
    print("loss fraction below", float(lost))
    print("cap without loss above", float(mean))
    print("cap on doubled atoms above", float(good))
    assert good > Q(".034")
    payment = 6 * budget * 80 * 96 * Q(7, 6) / 4320
    factor = (root_up(Q(".0096") + Q(1, 60)) + root_up(payment)) ** 2
    assert factor < Q(".031")
    print("opposing cap below", float(factor))
    print("PASS")


if __name__ == "__main__":
    assert __debug__
    verify()
