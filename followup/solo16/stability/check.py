"""Extra numerical inequalities for the stability paper, beyond lattice/check.py."""

import sys, json
from pathlib import Path

top = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(top / "rounding"), str(top)]
from projection import Q, LO, HI, require, A, B, C, U, V, T, moment

N = 65535
D = Q(16013, 1000)
R = Q(17, 4)


def scores():
    for name, target in zip("nrez", [-2133, Q(423, 100), 233380, 347473]):
        data = json.loads((top / "rounding" / (name + ".json")).read_text())
        z = data["z"]
        require(data["goal"] == name and data["scale"] == 10**14 and data["price"] > 0)
        sig = sum(z[::2]) - sum(z[1::2])
        require(sig > 0)
        bound = (
            N * (sum(z) + data["b"][0] - (LO / 2) ** 8 * sig / D) + Q(data["G"][0][0][0], 2)
        ) / data["price"]
        require(bound < target)
        print(name, "score below", target)
    require(32 * HI**2 * Q(3, 64) * R < 100 and D**2 < 257)
    require(16 / (1 - Q(1, 10000)) ** 8 < D)


def moments():
    rows = [
        (465, 445, 548),
        (495, 436, 522),
        (525, 430, 489),
        (565, 420, 457),
        (610, 408, 405),
        (660, 370, 359),
        (710, 323, 290),
        (765, 274, 188),
    ]
    prev = Q(0)
    for k, e, m in rows:
        z = Q(k, 100)
        cap = min(Q(234000), 348000 - 6000 * prev**2)
        require(cap / e + 5 * R < m and e < 480 and m <= 548)
        moment(A, 1, 1, z, m + 4 * R, 2130)
        moment(B, 1, 1, z, 4 * R, 2130)
        moment(C, U, V, z, m + 6 * R, 2130)
        for (l, r, p), allow in zip(T, [10, 17, 24]):
            require(allow**2 > 4 * HI**2 * r * R**2)
            moment(p, l, r, z, e + allow, 2130)
        print("z", z, "e", e, "m", m, "energy at most", cap)
        prev = z
    require(6000 * prev**2 > 348000)
    require(2130 - 548 > 1479 + 8 * R)


if __name__ == "__main__":
    scores()
    moments()
    print("All stability comparisons passed.")
