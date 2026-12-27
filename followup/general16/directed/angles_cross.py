"""Independent Fourier and angular check. Standard library only.
Use plain convexity of the decreasing amplitudes and orthogonality on the sphere.
"""

import json, sys
from pathlib import Path
from math import comb, isqrt
from functools import cache

root = Path(__file__).resolve().parent
ann = root.parents[1] / "solo16/annulus"
sys.path.insert(0, str(ann / "twelve"))
sys.path.insert(0, str(ann))
import fourier_cross as ft
from fourier_cross import sin_normalized
from scalar import F, B, up, pi, H, gegen
from cross import shift, average, scale, mul, add

ft.N = 65536
step = 64
split = 128
m = step * split
record = json.loads((root / "angular.json").read_text())
assert record["denom"] == 10**17 and record["n"] == 16 and len(record["rows"]) == 193
rows = record["rows"]
assert all(len(row) == 4 for row in rows)


def lo(z):
    return F(isqrt(z.numerator * 10**32 // z.denominator), 10**16)


def area(s, t, r):
    # Lower bound in (2-(R-d)^2)/(2Rd), independent numerator and denominator.
    a, b = lo(s), lo(t) + F(1, 10**16)
    u = (2 - max((a - r) ** 2, (b - r) ** 2)) / (2 * b * r)
    v = 1 / (a * r)
    assert 0 < u < v < 1
    poly = 0
    f = 1
    for i in range(4):
        poly += f * (u if f > 0 else v) ** i * F(4, (15 + 2 * i) * (17 + 2 * i))
        f *= F(2 * i - 13, 4 * (i + 1))
    value = 2**20 * lo(F(2)) * r * a * u**8 * lo(u) * poly * B / (pi[1] * comb(14, 7))
    assert value > 0
    return value


def coefficients():
    d = [F(1)]
    for i in (-3, -40, -2, -1, 0, 1, 2):
        d = mul(d, [-i, 4])
    wt = {}
    pol = [{} for _ in range(192)]
    for j in range(8):
        rows = record["odd" if j % 2 else "rows"]
        g = gegen(j)
        h = comb(15 + j, 15) - comb(13 + j, 15)
        assert not any(g[1 - j % 2 :: 2])
        power = shift(g[j % 2 :: 2], F(39, 47))
        assert min(power) > 0
        b = average(mul(d, g)) * h / average(d)
        assert b > 0
        if j:
            wt[j] = 1 / (h * b * power[0] ** 2 * F(39, 47) ** (j % 2) * (2 if j % 2 else 6))
        proj = [h * average([0] * (2 * k + j % 2) + g) / 4**k for k in range(4)]
        for i, (l, r) in enumerate(zip(rows, rows[1:])):
            s0 = 10 + F(i, 16)
            q = [F(0)]
            for k, (u, v) in enumerate(zip(l, r)):
                term = [u, 16 * (v - u)]
                for _ in range(k):
                    term = mul(term, [s0, 1])
                q = add(q, scale(term, proj[k] / 10**17))
            pol[i][j] = q
    return pol, wt


def check(curves, first=188, limit=420):
    assert 160 <= first < 256 and step % 16 == 0
    pol, wt = coefficients()
    sc = [sin_normalized(i, m) for i in range(m + 1)]

    def sine(j):
        k, t = divmod(j, m)
        x, y = sc[t] if k % 2 == 0 else sc[m - t]
        return (x, y) if k % 4 < 2 else (-y, -x)

    def ratio(c, s, j):
        # upper at the left endpoint, lower at the right by decrease.
        q = F(1, step)
        a, b = c[s]
        x, y = c[s + q]
        low = max(
            a + (j + 1) * (a - c[s - q][1]) // split,
            x + (split - j - 1) * (x - c[s + 2 * q][1]) // split,
        )
        high = b + up(j * (y - b), split)
        return low, high

    margin = 10**9
    cap = 0
    for i in range(first * step // 16, 22 * step):
        s = F(i, step)
        for j in range(split):
            left = i * split + j
            right = left + 1
            r, t = F(left, m), F(right, m)
            A = ratio(curves[0], s, j)
            C = ratio(curves[1], s, j)
            w = [*sine(left), *sine(right)]
            cost = F(
                max(v * u for v in (71 * A[0] - 100 * C[1], 71 * A[1] - 100 * C[0]) for u in w),
                100 * B**2,
            )
            h, k = divmod(left - 10 * m, m // 16)

            def span(p):
                # Signed terms at endpoints since distance to row start is nonnegative.
                x, y = F(k, m), F(k + 1, m)
                return (
                    sum(c * (x if c > 0 else y) ** d for d, c in enumerate(p)),
                    sum(c * (y if c > 0 else x) ** d for d, c in enumerate(p)),
                )

            q = pol[h]
            low, high = span(q[0])
            total = sum(
                a * (t / 4 if z % 2 else 1) * max(abs(v) for v in span(q[z])) ** 2
                for z, a in wt.items()
            )
            rad = (4 * area(r, t, F(169, 50)) + area(r, t, F(103, 25))) / 5
            assert high < limit * rad
            dif = low - cost - total / (4 * 4320 * rad)
            assert dif > 0, (i, j, float(dif), float(cost))
            cap = max(cap, up((high / rad).numerator, (high / rad).denominator))
            plus = dif * 10**6 * B / H(r)[1]
            margin = min(margin, plus.numerator // plus.denominator)
    print("Maximum q0 / B rounded up", cap, "minimum surplus / H (millionths)", margin)
    print("Direct angular check passed on", (352 - first) * (m // 16), "intervals")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    indices = [F(i, step) for i in range(47 * step // 4 - 1, 22 * step + 2)]
    check([ft.curve(*triple, indices) for triple in ft.data()])
