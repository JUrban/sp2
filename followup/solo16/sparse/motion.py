"""Exact comparisons in Sections 5 and 6, using the Python standard library."""

from fractions import Fraction as F


def check(condition):
    if not condition:
        raise ArithmeticError("failed comparison")


def vacancy():
    h = F("0.058")
    a = h**2 / 4
    eps = F(".06")
    c = F(".001622")
    check(2 * F(".029") == h and 2 * h == F(".116") and 3 * h / 2 == F(".087"))
    check(a == F(".000841") and (1 - h / 2) ** 16 > F(".62"))
    check(2 * F(".62") - 1 == F(".24"))
    check(((1 - a - eps / 4) / (1 + 4 * a / (16 * eps * F(".24")))) ** 8 > F(".78"))
    d = F(".013")
    for s in [d, F(".22")]:
        check((s - 8 * a) * (1 - 2 * s) > 8 * h * s)
    check(a + h * F(".22") / F(".56") < 1)
    check(h < (1 - 2 * d) * eps and a + eps * d < c)
    check(8 * eps < 1 - a and 16 < 16 / (1 - a) ** 8 < F("16.11"))
    print("Vacancy and covolume bounds pass.")
    return h, a, eps, c


def motion(h, a, eps, c):
    low, high, upper = F(".771"), F("1.30"), F(".0261")
    check(16 * c / (1 - c) < upper)
    check(2 * upper < min((1 - low) ** 2, (1 - 1 / high) ** 2))
    check(2 * upper * high**2 < F(".30") ** 2)
    tr, cone, b = F(".65"), F("2.92"), F(".055")
    check(2 * tr * low > 1 and 16 * eps < 2)
    check(240 * (1 + 2 * cone**2) > 4320)
    for t in (b, F(".30")):
        check(cone * (tr * t**2 + 16 * a) + 4 * c < t)
    check(4 * (tr * b**2 + 15 * a) < F(".059"))
    check(4320 * 4 == 1080 * 16 and 4320 * 4**2 == 240 * 16 * 18)
    check(F(1, 15) / (1 - F(7, 30)) == F(2, 23))
    check(4 * F(2, 23) * (1 - b) > F(".328"))
    top, bottom = F(".30"), F(".126")
    check(16 * (1 + b) * h**2 < (top - F(".059")) ** 2)
    check(4 * (1 + b) * h**2 < (bottom - 4 * c) ** 2 and bottom > 4 * c)
    check(top + h**2 < F(".304") < F(".328"))
    check(bottom * (top + bottom) < F(".054"))
    check(top * 1080 == 324 and 324 * tr < 480 and F(".054") * 8640 < 2 * 324)
    print("Eigenvalue, contact and final strict inequalities pass.")


if __name__ == "__main__":
    motion(*vacancy())
