"""Exact endpoint checks for the two common-neighbor rules."""

from fractions import Fraction as Q
from pathlib import Path
import runpy

if not __debug__:
    raise RuntimeError("Enable assertions")

runpy.run_path(str(Path(__file__).resolve().parents[1] / "varying/check.py"))
c, p = Q(".0252"), Q("1.81")
assert 1 + 31 * c / (1 - c) < p
assert 3 * 16**2 > 225
for x in [Q(1), p]:
    assert 3 + x / 5 - 224 * x**2 / 225 > 0
for row in [(".009", ".01", "24.7", "30.06"), (".025", ".026", "21.9", "30.14")]:
    a, b, k, C = map(Q, row)
    delta = a * a / 4
    assert a + a**2 < b and Q(".04") + Q(".04")**2 < Q(".05")
    assert b < Q(".05") < Q(1, 16)
    assert 1 - b - delta > 0
    assert (a + delta) / (1 - delta) < c
    den = 2 * (1 + a) + 28 * (a + delta)
    assert den < 30 * (1 - delta)
    kappa = 1 - (1 - delta) / den
    assert kappa < 14 / k
    assert 30 + k * a / 4 <= C
    for j in (16, 18, 22, 26, 30):
        assert (2 * j - C) / (j * j) <= Q(1, 30)
        assert k / (j * j * a) > Q(7, 30)
    print("Maximum width in central interval", a, "kappa at most", kappa)
print("Trace and tangent comparisons passed")
