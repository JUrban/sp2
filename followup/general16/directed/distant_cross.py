"""Independent check at fixed argument. Monotonic radial factor, affine interpolation."""

import json, sys
from pathlib import Path
from math import isqrt, comb
from functools import cache

home = Path(__file__).resolve().parent
ann = home.parents[1] / "solo16/annulus"
sys.path.insert(0, str(ann / "twelve"))
from scalar import F, H, B

sys.path.insert(0, str(ann / "six"))
from cross import bern

r = json.loads((home / "angular.json").read_text())
assert r["denom"] == 10**17 and r["n"] == 16
p = json.loads((ann / "coefficients.json").read_text())
w = p["W_10000"]
assert len(w) == 8 and w[0] == 0 and min(w) >= 0 and p["a_1000"] == 965


@cache
def profile(b):
    h = F(H(b)[0], B)
    R = F(1 + isqrt(b.numerator * 10**26 // b.denominator), 10**13)
    assert R * R > b and 4 * R > 12 > 2 * R
    g = [
        h
        * F(55 * 10**17, 10**6)
        * sum(w[i] * F(-965, 1000) ** (i - j) * comb(i, j) for i in range(j, 8))
        / (2 * R) ** j
        for j in range(8)
    ]
    return R, bern(g, 12, 4 * R)


@cache
def coeffs(a, mode):
    i = min(191, int((a - 10) * 16))
    h = 16 * a - 160 - i
    assert 0 <= h <= 1
    v = []
    for j in range(8):
        A, C = r["odd" if j % 2 else "rows"][i : i + 2]
        v.append(F((1 - mode if j % 2 else 1 + mode), 8**j) * ((1 - h) * A[j // 2] + h * C[j // 2]))
    return v


def check(a, b, mode):
    R, high = profile(b)
    if all(
        all(l < u for l, u in zip(bern(coeffs(z, mode), 12, 4 * R), high, strict=True))
        for z in [a, b]
    ):
        return 1
    assert b - a > F(1, 10**8)
    m = (a + b) / 2
    return check(a, m, mode) + check(m, b, mode)


def main():
    for k in (0, 1):
        print(
            "Mode",
            k,
            "subintervals",
            sum(check(F(i, 16), F(i + 1, 16), k) for i in range(316, 352)),
            flush=True,
        )
    for s, target in [
        (F(79, 4), F("7.2")),
        (F(22), F("2.7")),
        (F(32), F(".051")),
        (F(56), F(".000021")),
    ]:
        r = F(isqrt(s.numerator * 10**24 // s.denominator), 10**12)
        rate = F("5.44") + F("7.5") / r
        bottom = F("5.44") + F("7.5") / (r + F(1, 10**12)) - 16 * (r + F(1, 10**12)) / (s + 2)
        assert 0 < bottom and F(H(s)[1], B) * 18 * (1 + s / 2) ** 8 * rate / bottom < target
    print("Radial tails passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
