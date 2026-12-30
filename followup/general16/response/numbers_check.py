"""Rational bounds used in response.pdf, including the dilation tests."""

from fractions import Fraction as Q
import json
from pathlib import Path
from math import factorial

here = Path(__file__).resolve().parent


def atan(d, n):
    return sum(Q((-1) ** k, (2 * k + 1) * d ** (2 * k + 1)) for k in range(n))


pi = 16 * atan(5, 20) - 4 * atan(239, 21)
assert pi > Q("3.141592653589793")
base = pi**8 / (16 * factorial(8))
factor = (pi / 2) ** 8 / 16


def ceil(x, d):
    t = -(-x * 10**d // 1)
    return f"{t // 10**d}.{t % 10**d:0{d}d}"


def radial(z, scale):
    return Q(5000 * sum(z), scale), Q(5000 * (sum(z[::2]) - sum(z[1::2])), scale)


def main():
    H = 4320
    K = H * 280
    # Squared lengths multiply by 1+epsilon. The short-edge coordinate is
    # 2 epsilon and only the old touching edges retain nonzero weights.
    dH = -8 * H
    dK = -Q("16.24") * K
    P, J = radial(json.loads((here / "pairs.json").read_text()), 10**14)
    assert J * factor - P > Q("4064.11") and J * factor > Q("5497.85")
    assert H + P > J * factor and dH + 8 * J * factor > 0
    print("pairs", float(J * factor - P), float(J * factor))
    print("M, upper density and ratio, excess lower bound at BW, dilation slack and slope")
    for path in sorted([*(here / "data").glob("*.json"), *(here / "extra").glob("*.json")]):
        d = json.loads(path.read_text())
        m = Q(d["M"])
        shift = d.get("shift", 0)
        N = d["scale"]
        h = Q(d["top"], N)
        p = Q(d["eta"], N)
        a, b = radial(d["z"], N)
        c = a + h
        gap = b * factor - c
        slack = p * (K - m * H) - shift * H - gap
        slope = p * (dK - m * dH) - shift * dH + 8 * b * factor
        assert p > 0 and slack > 0 and slope > 0
        if path.parent.name == "data":
            assert shift == 0 and b > 0
            den = Q(256, factorial(8)) * c / b
            print(
                d["M"],
                ceil(den, 12),
                ceil(den / base, 9),
                round(float(gap / p), 5),
                round(float(slack), 4),
                round(float(slope), 4),
            )
            if m == Q("275.191"):
                assert gap / p > Q("0.207")
            if m == 275:
                assert gap / p > Q("818.89")
            if m == 280:
                assert den < Q("0.0148838999563") and den / base < Q("1.011949")
                assert -gap / h < Q("0.1191") ** 2
            if m == Q("517.4"):
                assert (
                    den
                    < Q("0.022423179476")
                    < Q(2314526289602501488366702349, 103218727734258885385446485025)
                )
        else:
            print(
                path.stem,
                m,
                shift,
                "margin",
                round(float(gap), 7),
                "slope",
                round(float(b * factor), 6),
                "dilation",
                round(float(slack), 4),
                round(float(slope), 4),
            )
            if path.stem == "tmin":
                assert (
                    shift == 0 and m == 0 and gap / p > Q("1179642.5") and b * factor / p > 3138305
                )
                assert gap / p > K * Q(".9752")
            if path.stem == "l276":
                assert m == 276 and shift == -1 and gap > Q("4280.61")
            if path.stem == "l280":
                assert m == 280 and shift == -1 and gap > Q("4261.84") and b * factor > 6990
            if path.stem == "up276":
                assert m == 276 and shift == 1 and h < Q("4297.77")
            if path.stem == "up280":
                assert m == 280 and shift == 1 and h < Q("4349.061")
            if path.stem == "up320":
                assert m == 320 and shift == 1 and h < Q("4857.17")
            if path.stem == "up517":
                assert m == Q("517.4") and shift == 1 and h < Q("7207.91")
    print("all numerical comparisons passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
