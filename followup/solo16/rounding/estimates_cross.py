"""Independent arithmetic for the rounding and generation arguments. Standard library only."""

import json, sys
from fractions import Fraction as F
from pathlib import Path
from math import comb, factorial as fac, lcm

here = Path(__file__).parent
sys.path.insert(0, str(here.parent))
from even_check import need, positive_ray, polynomials, evaluate
from bridge_check import affine, asints, mul
from angle_check import add

L = F(3141592653589793, 10**15)
U = F(3141592653589794, 10**15)


def at(n, k):
    return sum(F((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)) for j in range(k))


need(16 * at(5, 14) - 4 * at(239, 5) > L)
need(16 * at(5, 15) - 4 * at(239, 4) < U)
R = F(9, 2)


def sign(p, l=0, h=None):
    if h is None:
        return positive_ray(asints(affine(p, l, 1)))[0]
    # Substitute (l+h*y)/(1+y), then prove nonnegativity on the positive ray.
    a = asints(affine(p, l, h - l))
    n = len(p) - 1
    return positive_ray(
        [sum(comb(n - i, j - i) * a[i] for i in range(j + 1)) for j in range(n + 1)]
    )[0]


# Coefficients in the harmonic expansion of 1,t,t^2,t^3, t=4 cos^2.
E = [
    [1, F(1, 4), F(1, 6), F(1, 6)],
    [0, F(15, 4), F(9, 2), F(135, 22)],
    [0, 0, F(34, 3), F(85, 3)],
    [0, 0, 0, F(323, 11)],
]
alpha = [F(1, 3072), F(255, 11264), F(85, 384), F(323, 704)]


def checkbasis():
    def P(j):
        return [
            F(
                (-1) ** (j - i) * fac(6 + j + i),
                fac(6) * fac(j - i) * fac(2 * i) * comb(13 + 2 * j, 13),
            )
            for i in range(j + 1)
        ]

    for i in range(4):
        need(add(*[(E[j][i], P(j)) for j in range(4)]) == [int(i == j) for j in range(4)])
    need(add(*[(alpha[j], P(j)) for j in range(4)]) == [0, F(16, 4096), F(-80, 4096), F(64, 4096)])
    need(sum(alpha[1:]) == F(2159, 3072))


def estimate(f, a, b, z, t, count):
    # Check via products of integer polynomials, with r in [a,b].
    c = [[v * w for v, w in zip(row, f)] for row in E]
    d = add((count, c[0]), (-t, [1]))
    q = add((1, mul(d, d)), *[(-z * z / alpha[i], mul(c[i], c[i])) for i in (1, 2, 3)])
    if a == b:
        need(evaluate(d, a) > 0 and evaluate(q, a) > 0)
    else:
        sign(add((1, d), (-F(1, 100), [1])), a, b)
        sign(add((1, q), (-1, [1])), a, b)


def projection(paper=False):
    n, r = (2130, F(7, 2)) if paper else (2100, R)
    checkbasis()
    p = [
        [0, F("19.73"), -65, 0],
        [F("-0.001"), F("11.28"), F("-21.2"), F("7.39")],
        [F("-0.001"), F("6.885"), F("-10.948"), F("2.925")],
    ]
    q = [F(1, 16), F(1, 8), F(3, 8), F(3, 4)]
    # Bound cosine from above through term 22, using pi bounds separately
    # according to each coefficient's sign.
    c = [0] + [
        (-1) ** (i + 1) * (2 * (L if i % 2 else U)) ** (2 * i) / fac(2 * i) for i in range(1, 23)
    ]
    for i, f in enumerate(p):
        sign(add((1, c), (-1, f)), 0, 4 * q[i + 1])
    U0 = F(13, 20)
    V = F(19, 20)

    def proj(w):
        return [0, F(79, 25), -F(79, 25) * (w + F(1, 4)), F(79, 100) * w]

    A = proj(U0)
    B = proj(F(4, 5))
    C = [0, 1, -1 - F(5, 19), F(5, 19)]
    C = [t / evaluate(C, F(1, 4)) for t in C]
    need(C[1] < 6 and C[1] + C[2] / 2 > 0)
    sign(add((1, [1]), (-1, A)), 0, 4)
    estimate(B, 1, 1, F(29, 4), 4 * r, n)
    need(6000 * F(29, 4) ** 2 > 315000)
    rows = [
        (430, 438, 532),
        (460, 435, 492),
        (490, 425, 465),
        (520, 415, 435),
        (550, 395, 410),
        (580, 370, 384),
        (610, 350, 346),
        (640, 330, 301),
        (670, 300, 254),
        (700, 280, 186),
        (725, 260, 104),
    ]
    if paper:
        rows = [(340, 474, 615), (500, 425, 521), (600, 390, 359), (700, 290, 249)]
    cap, energy = (283000, 283000) if paper else (223000, 315000)
    need(6000 * F(rows[-1][0], 100) ** 2 > energy)
    last = 0
    for z, e, m in rows:
        z = F(z, 100)
        need(min(cap, energy - 6000 * last**2) < e * (m - 5 * r))
        estimate(A, 1, 1, z, m + 4 * r, n)
        estimate(C, U0, V, z, m + 6 * r, n)
        for i in range(3):
            a = ([8, 14, 20] if paper else [10, 18, 25])[i]
            need(a * a > 4 * U**2 * q[i + 1] * r**2)
            estimate(p[i], q[i], q[i + 1], z, e + a, n)
        last = z
    print("Cosine minorants, projection polynomials and", len(rows), "rows PASS")


def checkshift(paper=False):
    n, r, D, loss = (2130, F(7, 2), F(159, 10), 620) if paper else (2100, R, F(319, 20), 532)
    h = F(3, 16)
    need(L**8 / F(fac(8)) > D * F("0.014743902978020"))

    def pair(z):
        need(all(type(v) == int for v in z))
        f, g = polynomials(z)
        a = F(fac(7), fac(6 + len(z)))
        return [a * 16**i * x for i, x in enumerate(f)], [a * y for y in g]

    E = [F((-8) ** i, fac(i)) for i in range(109)]
    t = [F(19, 3), F(-16, 3)]

    def test(a, b, l, r):
        # a(s) exp(-8s) + b(s) >= 0
        for C in [E[:-1], E]:
            sign(add((1, mul(a, C)), (1, b)), l, r)

    for i, v, limit in [(2, F(19, 20), 1479), (3, F(13, 20), 1349)]:
        f, g = pair(json.loads((here.parent / "characters" / f"index{i}.json").read_text()))
        need(g[0] > 0 and evaluate(f, 1) > 0)
        sign(f, 1)
        sign([-a for a in g], L**2 * v)
        # Lower bound f(1+u) exp(-8u) compared to f(1)(1-8u).
        poly = affine(f, 1, 1)
        test(poly, [-poly[0], 8 * poly[0]], 0, F(1, 8))
        need(g[0] * (U / 2) ** 8 / (D * i) - f[0] < limit * 2 * poly[0] * sum(E[:-1]))
        need(limit + 8 * r < n - loss)
    w = json.loads((here / "shift.json").read_text())
    f, F1 = pair(w["f"])
    g, G1 = pair(w["g"])
    a = w["scale"]
    need(type(a) == int and a > 0 and G1[0] > 0)
    sign([-v for v in F1], L**2 * F(3, 4))
    sign([-v for v in G1], L**2 * F(4, 5))
    for j in [1, -1]:
        p = add((1, g), (j, f))
        sign(p, 1 + h)
        test(p, [-j * a * v / 2 for v in t], 1, 1 + h)
    need(n * a + f[0] + g[0] - G1[0] * (U / 2) ** 8 / D > (480 if paper else 450) * a)
    need(32 * U**2 * h * r / 4 < 100)
    print("Shifted Poisson inequality, generation bounds and diagonal remainder PASS")


if __name__ == "__main__":
    projection()
    checkshift()
