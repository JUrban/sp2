"""Second arithmetic implementation for stability, after lattice/crosscheck.py."""

from fractions import Fraction as F
import sys, json
from pathlib import Path

top = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(top / "rounding"))
from estimates_cross import need, estimate, evaluate, L, U


def scores():
    D = F("16.013")
    need((D / 16) * F(9999, 10000) ** 8 > 1 and D * D < 257)
    for name, price, t in zip(
        "nrez", ["6", "145", ".003", ".003"], ["-2133", "4.23", "233380", "347473"]
    ):
        obj = json.loads((top / "rounding" / (name + ".json")).read_text())
        den = obj["scale"]
        need(F(obj["price"], den) == F(price))
        c = F(obj["G"][0][0][0], 131070 * den)
        h = F(obj["b"][0] + sum(obj["z"]), den) + c - F(t) * F(price) / 65535
        q = sum(F(a * (-1) ** i, den) for i, a in enumerate(obj["z"]))
        need(q > 0 and q * L**8 > 256 * D * h)
        print("Verified", name, "threshold", t)
    need(F(32 * 17 * 3, 64 * 4) * U**2 < 100)


def moments():
    p = [
        [0, F("19.73"), -65, 0],
        [-F(".001"), F("11.28"), F("-21.2"), F("7.39")],
        [-F(".001"), F("6.885"), F("-10.948"), F("2.925")],
    ]
    q = list(map(F, ["1/16", "1/8", "3/8", "3/4"]))

    def D(w):
        return [0, F(79, 25), -F(79, 25) * (w + F(1, 4)), F(79, 100) * w]

    C = [0, 1, -F(24, 19), F(5, 19)]
    C = [x / evaluate(C, F(1, 4)) for x in C]
    zs = list(map(F, ["4.65", "4.95", "5.25", "5.65", "6.1", "6.6", "7.1", "7.65"]))
    R = F("4.25")
    estimate(D(F(4, 5)), 1, 1, zs[-1], 4 * R, 2130)
    need(6000 * zs[-1] ** 2 > 348000)
    for z0, z, e, m in zip(
        [0] + zs,
        zs,
        [445, 436, 430, 420, 408, 370, 323, 274],
        [548, 522, 489, 457, 405, 359, 290, 188],
    ):
        need(e * (m - 5 * R) > min(234000, 348000 - 6000 * z0 * z0))
        need(2130 - m > 1479 + 8 * R and e <= 480)
        estimate(D(F(13, 20)), 1, 1, z, m + 4 * R, 2130)
        estimate(C, F(13, 20), F(19, 20), z, m + 6 * R, 2130)
        for i, k in enumerate([10, 17, 24]):
            need(k**2 > 4 * U**2 * q[i + 1] * R**2)
            estimate(p[i], q[i], q[i + 1], z, e + k, 2130)
    print("Verified all eight projection rows.")


if __name__ == "__main__":
    scores()
    moments()
