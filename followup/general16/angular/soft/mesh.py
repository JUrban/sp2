"""Exact checks for the soft transfer of the common-neighbor hat allowances."""

from fractions import Fraction as R
from pathlib import Path
import runpy

old = runpy.run_path(str(Path(__file__).resolve().parents[1] / "record/kr/upper_bounds/common.py"))
z = R(69, 128)
assert (8 - 7 * z) / (7 - 8 * z) < R(8, 5)
assert R(8, 5) ** 2 * R(21, 2) < 36 and 14 * (2 / (6 + R(1, 6))) ** 2 > 1
for e in (16, 64, 256):
    counts = [0, 0, 0]
    c = 1 - R(1, e)
    high = R(0)
    for i in range(-30, 23):
        a, b = R(i - 1, 64), R(i + 1, 64)
        P = c * c / (2 * (1 + b))
        D = (1 - c) ** 2 / (2 * (1 - b))
        M = R(1, 2) - P + D
        L = 1 - 1 / (2 * (1 + a)) - D
        if M < 0:
            assert b < 0
            k = min(15, int(1 - (1 - P) / M))
            counts[0] += 1
        elif L > 0 and 14 * M * M < L * L:
            assert L > R(1, 3)
            q = M / L
            p = (1 + q) / (1 + 14 * q)
            f = (2 * p - q) / 14 - q * p**2
            assert min(2 * p - q, R(3, 16) + p * p - 2 * p * q, f) > 0
            k = int((1 - q) * (1 + p) ** 2 / f)
            assert k < 6998
            high = max(high, 2 * (1 + b) * q / c)
            counts[1] += 1
        else:
            k = 6998
            counts[2] += 1
        assert old["capacity"](e, i, 16, 6998) == k
    print("slope", e, "obtuse cubic trivial", counts, "maximum theta", high)
