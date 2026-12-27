"""Independent arithmetic, using the standard-library polynomial routines."""

from pathlib import Path
import sys, json

here = Path(__file__).parent.resolve()
sys.path.insert(0, str(here.parent / "rounding"))
from estimates_cross import (
    F,
    need,
    sign,
    mul,
    add,
    checkbasis,
    estimate,
    alpha,
    E,
    fac,
    polynomials,
    L,
    U,
)


def scores():
    for name, value in [("z", 388890), ("h", -1220), ("e", 277890), ("n", -2107), ("r", 7)]:
        a = json.loads((here / (name + ".json")).read_text())

        def coef(k):
            d = a[k]
            p, q = polynomials(d)
            return p[0] * F(fac(7), fac(len(d) + 6)), q[0] * F(fac(7), fac(len(d) + 6))

        if name == "h":
            f, u = coef("plus")
            _, v = coef("minus")
            b = (u + v) * F(1, 2)
            need(F(a["gap"]) == F(5, 8))
        else:
            f, b = coef("z")
        need(b > 0)
        rhs = f + a["b"][0] + F(a["G"][0][0][0], 2 * 65535) - F(a["price"] * value, 65535)
        need(F(1611, 100) * rhs < (L / 2) ** 8 * b)
    need(7 * 32 * U**2 * F(3, 64) < 110 and F(1611, 100) ** 2 < 512)
    print("All five scores and diagonal residual pass")


def spectra():
    checkbasis()
    p = [
        [F(-1, 10**11), *(F(v, 100) for v in x)]
        for x in [
            (1969, -6314, 6214),
            (1935, -5765, 4383),
            (1620, -3762, 1771),
            (1251, -2446, 871),
            (1076, -1959, 623),
        ]
    ]
    q = [F(4, 49), F(9, 100), F(9, 50), F(39, 100), F(11, 20), F(5, 8)]
    c = [0] + [
        (-1) ** (j + 1) * (2 * (L if j % 2 else U)) ** (2 * j) / fac(2 * j) for j in range(1, 23)
    ]
    for i, b in enumerate((14, 19, 28, 33, 35)):
        need(b * b > 4 * U**2 * 49 * q[i + 1])
        sign(add((1, c), (-1, p[i])), 0, 4 * q[i + 1])
        for z, e in ((0, 695), (F(39, 5), 461), (F(53, 5), F(709, 5))):
            estimate(p[i], q[i], q[i + 1], z, e + b, 2107)
    a = [0, F(49, 16), -F(343, 128), F(245, 512)]
    sign(add((1, [1]), (-1, a)), 0, 4)
    for f, level, slope, scale in [
        (a, 840, F(177, 4), 1),
        ([0, 4, F(-8, 3), 0], 1170, 48, F(1, 2)),
    ]:
        w = [sum(r * s for r, s in zip(f, row)) for row in E]
        need(2107 * w[0] > level)
        need(scale * sum((v * v) / b for v, b in zip(w[1:], alpha[1:])) < slope**2)
    # P_2(1/2), P_4(1/2) by recurrence.
    a, b = 1, F(1, 2)
    for j in range(1, 4):
        a, b = b, ((2 * j + 14) * b / 2 - j * a) / (j + 14)
        if j % 2:
            need((1 + 2 * b) / 3 < F(1, 2))
    print("Directional inequalities pass")


def comparisons():
    need(F(2, 7) * (2 + F(3, 2)) == 1 and F(3, 2) ** 2 == 2 + F(2, 8))
    need(F(49, 16) * 4 * F(4, 49) == 1)
    sign(add((F(49, 16), [1, -8, 16]), (-1, mul([1, 1], [1, -F(9, 2)]))), 0, F(3, 16))
    need(F(49, 16) * 7 > 14)

    # Univariate inequalities via direct evaluation at endpoints and the critical point.
    def check(f, l, r):
        a, b, c = f
        need(c > 0 and l < r)
        for t in (l, r, max(l, min(r, -F(b) / (2 * c)))):
            need(a + b * t + c * t * t > 0)

    need(3500 * F(53, 5) ** 2 > 389000)
    for l, r, top, e in [
        (F(0), F(141, 25), [278000], [695, -30]),
        (F(141, 25), F(39, 5), [389000, 0, -3500], [695, -30]),
        (F(39, 5), F(53, 5), [389000, 0, -3500], [F(6751, 5), -114]),
    ]:
        need(e[0] + e[1] * r > 0)
        if r == F(53, 5):
            need(e[0] + e[1] * l == 461)
        for cap in ([610], [840 - F(343, 16), -F(177, 4)], [946, -48]):
            poly = add((1, mul(cap, e)), (-F(63, 2), e), (-1, top))
            if len(poly) < 3:
                need(poly[0] + poly[1] * r > 0 and poly[0] + poly[1] * l > 0)
            else:
                check(poly, l, r)
    print("Symmetry and energy comparisons pass")


if __name__ == "__main__":
    scores()
    spectra()
    comparisons()
