"""Alternate verification with affine lower bounds from exact incomplete beta integrals."""

from functools import cache
from pathlib import Path
from math import comb, isqrt
from fractions import Fraction as F
import json

root = Path(__file__).resolve().parent
rules = json.loads((root / "shift.json").read_text())
assert sum(t[2] for t in rules) <= 3560000
assert all(w > 0 and b >= 0 for x, b, w in rules)
table = json.loads((root.parents[3] / "solo16/annulus/wide/lines.json").read_text())
assert table["denom"] == 10**12 and table["n"] == 16
values = table["rows"]
assert len(values) == 97 and all(len(r) == 4 for r in values)
grid = 1 << 22
M = 2048
unit = 1 << 96


@cache
def tail(k):
    t = F(k, M)
    a = F(1, 2) - F(3003, 2048) * sum(
        (-1) ** i * comb(6, i) * t ** (2 * i + 1) / (2 * i + 1) for i in range(7)
    )
    b = F(3003, 2048) * (1 - t**2) ** 7 / 14
    assert 0 <= a <= 1 and b >= 0
    return (unit * a // 1, unit * b // 1)


def bound(j, a, A, u, v):
    # For every sphere choose a fixed cap. Its contribution is aD+bR, concave on the box.
    # In a box which meets the axis use zero as a lower bound for all transverse radii.
    # Use a common affine sum and minimize on the corners.
    radius = isqrt(max(0, (a + A) * 8 * grid - (u + v) ** 2 // 4))
    total = [0] * 4
    corners = ((a, u), (a, v), (A, u), (A, v))
    axis = 16 * a * grid < max(u * u, v * v)
    heights = [isqrt(16 * z * grid - t * t) if not axis else 0 for z, t in corners]
    for x, b, w in rules:
        q = 8 * j - x
        c = (32 - b * b - q * q) * grid
        d = c - 8 * (a + A) - q * (u + v)
        r = 2 * b * radius
        if d <= -r:
            continue
        L, R = tail(-M if d >= r else (-M * d) // r)
        for i, (s, t) in enumerate(corners):
            h = c - 16 * s - 2 * q * t
            total[i] += w * ((L + (h < 0)) * h + R * 2 * b * heights[i])
    return max(0, min(total))


@cache
def row(t):
    k, p = divmod(16 * t, grid)
    i = k - 160
    if not p:
        return [w * grid for w in values[i]]
    return [(grid - p) * w + p * v for w, v in zip(values[i], values[i + 1])]


def envelope(a, A, u, v):
    low = max(u, 0, -v) ** 2
    high = max(u * u, v * v)
    m = low + high
    r = high - low
    z = 128 * grid**2
    best = 0
    for t in (a, A, *range((16 * a // grid + 1) * grid // 16, A, grid // 16)):
        d, c, b, e = row(t)
        x = ((e * m + b * z) * m + c * z * z) * m + d * z**3
        y = x + r * (
            abs(3 * e * m * m + 2 * b * z * m + c * z * z)
            + r * (abs(3 * e * m + b * z) + r * abs(e))
        )
        best = max(best, y)
    return best


def test(j, a, A, u, v, level=0):
    global deepest
    deepest = max(level, deepest)
    if max(u, 0, -v) ** 2 > 16 * A * grid:
        return 0
    total = envelope(a, A, u, v)
    l = a + 4 * grid - v
    assert l >= 10 * grid
    if l <= 16 * grid:
        total += (2 - j) * envelope(l, min(16 * grid, A + 4 * grid - u), 8 * grid - v, 8 * grid - u)
    if total == 0 or total * (32 * grid * unit * 10**7) <= 4320 * bound(j, a, A, u, v) * (
        (128 * grid**2) ** 3 * grid * 10**12
    ):
        return 1
    assert level < 35, (j, level, a / grid, A / grid, u / grid, v / grid)
    # Weight a and u differently from the primary run.
    if v - u > 3 * (A - a):
        t = (u + v) // 2
        return test(j, a, A, u, t, level + 1) + test(j, a, A, t, v, level + 1)
    t = (a + A) // 2
    return test(j, a, t, u, v, level + 1) + test(j, t, A, u, v, level + 1)


if __name__ == "__main__":
    assert __debug__
    for j in (0, 1):
        deepest = 0
        count = 0
        for i in range(160, 256):
            for k in range(-4 if j else -16, 4):
                count += test(j, i * (grid // 16), (i + 1) * (grid // 16), k * grid, (k + 1) * grid)
        print(j, count, "subrectangles, maximum depth", deepest, flush=True)
    print("Fixed cap and Taylor inequalities passed")
