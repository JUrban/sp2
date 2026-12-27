"""Numerical regression for step reversal. The rigorous tests are verify.py and cross.py.

Use actual vectors in a two-dimensional coordinate plane. Test outgoing weights
at the origin and incoming weights from (2,0) and (4,0) directly, without
using the polynomial verification code. Also include the marked middle site.
"""

from pathlib import Path
from math import hypot, exp, sqrt, isclose
import json

root = Path(__file__).resolve().parent


def test(cut):
    path = root if cut == 16 else root / "short"
    rec = json.loads((path / "coefficients.json").read_text())

    def evalpoly(k, z):
        y = 0
        for c in rec[k][::-1]:
            y = y * z + c
        return y

    def W(z):
        return evalpoly("W_10000", max(0.0, z - rec["a_1000"] / 1000)) / 1.0e4

    def check_point(x, y, marked=False):
        d = hypot(x, y)
        z = 2 * x / d
        u = 1 / d
        s = W(z) - evalpoly("P_100000", z) / 1.0e5
        for j in (1, 2):
            dx = x - 2 * j
            old = hypot(dx, y)
            if old**2 < cut - 1.0e-10:
                continue
            if cut == 14 and j == 2 and (x - 2) ** 2 + y * y < 14 - 1.0e-10 and not marked:
                continue
            h = -2 * dx / old
            l = sqrt(1 - 2 * j * z * u + 4 * j * j * u * u)
            assert isclose(l, old / d, abs_tol=1.0e-11)
            assert isclose(h, (-z + 4 * j * u) / l, abs_tol=1.0e-11)
            diff = (-2 * j * z + 4 * j * j * u) / (1 + l)
            assert isclose(diff, old - d, abs_tol=1.0e-11)
            s -= 1.0001 * W(h) * exp(-5.44 * (old - d)) * (d / old) ** 7.5
        assert s > 0, (cut, x, y, s)
        return s

    n = 0
    worst = 1.0e99
    for i in range(1, 151):
        d = 150 * sqrt(cut) / i
        for k in range(-400, 401):
            x = d * k / 400
            y = sqrt(max(0.0, d * d - x * x))
            worst = min(worst, check_point(x, y))
            n += 1
    if cut == 14:
        for i in range(401):
            d2 = 14 + i / 100
            x = (d2 + 4 - 12) / 4
            worst = min(worst, check_point(x, sqrt(d2 - x * x), True))
            n += 1
    print(cut, n, "coordinate tests passed, minimum sampled slack", round(worst, 5))


test(16)
if (root / "short" / "coefficients.json").is_file():
    test(14)
