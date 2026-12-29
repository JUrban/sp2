"""Rational covering by trapezoids of the necessary planar projections.

cos(q), sin(q) parametrize the first and second coordinates of the unit
vector in the chosen frame. Their arguments are rational parameters.
"""
from fractions import Fraction as Q
from math import isqrt


def cos(q):
    return 2 * q / (1 + q * q)


def sin(q):
    return (1 - q * q) / (1 + q * q)


def approx(a, up=False):
    h = 10**8
    n = isqrt(a.numerator * h * h // a.denominator)
    return Q(n + up, h)


beta = Q(1, 4)
slack = Q(1, 100)
gain = Q(1, 100)


def tiles(m, box, step=12):
    l, r, u, v = box
    A = approx(Q(2 * m), True)
    H = min(
        A,
        (max((m - 2) / l + l / 2, (m - 2) / r + r / 2) if l > 0 else A if m > 2 else r / 2)
        + slack / 2,
    )
    g = l + beta * cos(u)
    cuts = {A * i / step for i in range(step + 1)} | {H}
    if g > 0:
        cuts.add(Q(m) / g)

    def penalty(q):
        return r * (gain + cos(q)) / sin(q), -cos(q) / sin(q)

    if v == 1:
        z = r * (1 + gain)
    else:
        x1, x2 = penalty(u), penalty(v)
        z = (x2[0] - x1[0]) / (x1[1] - x2[1]) if v > u else Q(0)
    if z > H:
        cuts.add(z)
    dmin = min(sin(u), sin(v))
    dmax = Q(1) if u <= 0 <= v else max(sin(u), sin(v))
    z = sorted(x for x in cuts if 0 <= x <= A)
    for a, b in zip(z, z[1:]):
        if a == b:
            continue
        h = (a + b) / 2
        if 2 * m - h * b <= 0:
            disk = (approx(Q(2 * m) - a * a, True), Q(0))
        else:
            d = approx(Q(2 * m) - h * h)
            disk = (2 * m / d, -h / d)
        lines = [disk]
        bot = (-disk[0], -disk[1])
        d = dmin if m >= g * h else dmax
        if d > 0:
            lines.append((m / (beta * d), -g / (beta * d)))
        if h > H:
            if v < 1:
                lines.append(max([penalty(u), penalty(v)], key=lambda p: p[0] + p[1] * h))
            elif h > r * (1 + gain):
                lines.append(penalty(u))
        for p, t in sorted(set(lines)):
            x, y = a, b
            for c, d in lines + [(2 * p - bot[0], 2 * t - bot[1])]:
                if d > t:
                    x = max(x, (p - c) / (d - t))
                elif d < t:
                    y = min(y, (p - c) / (d - t))
                elif p > c:
                    x = b + 1
            if x <= y:
                yield x, y, bot, (p, t)


def skip(box):
    l, r, u, v = box
    return l * l + beta * beta + 2 * beta * (l if u >= 0 else r) * cos(u) > 3
