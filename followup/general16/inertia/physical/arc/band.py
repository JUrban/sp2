"""A simple pointwise lower bound on the continuous score in squared frequency."""

from nodes import *
from values import cR, cG
from common import q, bessel

arcs = [
    ("1.8769", "1.95", -145000000),
    ("1.95", "1.995", -2400000),
    ("1.995", "2.085", -94000),
    ("2.085", "2.35", None),
    ("2.35", "2.407", -29000),
    ("2.407", "2.595", -510000),
    ("2.595", "2.605", -114000),
    ("2.605", "2.7225", -33000000),
    ("2.095", "2.105", -11500),
]


def l1(p):
    return sum(map(abs, p.coeffs()))


def chebpoly(h):
    x = Poly([0, 1])
    v = [x**0, x]
    for j in range(2, len(h)):
        v.append(2 * x * v[-1] - v[-2])
    return sum(t * (R(a) / 10**7) for t, a in zip(v, h, strict=True))


def gaussian(name, S, n=90):
    # Approximate exp of the nonconstant part by Taylor at zero.
    a, h = kernel(name)
    y = S * a
    g = h(y) * (-y[0]).exp()
    d = y[0] - y
    t = l1(d)
    assert t / (n + 1) < R(".5")
    rem = 2 * l1(g) * t**n / factorial(n)
    assert rem < R("1e-60")
    return g * Poly([R(1) / factorial(i) for i in range(n)])(d) + R(0, "1e-60")


def disk(p, S, n=82):
    t = R.pi() ** 2 * l1(S)
    rem = 2 * integral(p) * t**n * 5040 / factorial(n) / factorial(n + 7)
    assert t / ((n + 1) * (n + 8)) < R(".5") and rem < R("1e-90")
    return Poly([x * moment(p, j) for j, x in enumerate(bessel(n).coeffs())])(S * R.pi() ** 2) + R(
        0, "1e-90"
    )


def enclosure(data):
    ctx.prec = 1050
    S = Poly([ball(center), ball(width)]) ** 2
    P, E, U, L = [gaussian(k, S) for k in names]
    u, v = map(chebpoly, data)
    u -= R(".02")
    v += R(".50")
    p, _, Qp = radialpoly()
    f = disk(p * p - alpha * p, S)
    z = disk(p * (H**2 + Qp), S)
    R0 = field("R")(0)
    y = E * (u + 2 * ball(gamma * r) * z - alpha * P) - E**2 * (v + R0 + ball(gamma) * H**2)
    y -= ball(r) * P * f + ball(cR) * P**2 + ball(cG) * ((U - E) ** 2 + (L - E) ** 2)
    return y, S, E, R0


def positive(p, a, b, depth=0):
    t = p(Poly([(a + b) / 2, (b - a) / 2]))
    if t[0] > sum(abs(x) for x in t.coeffs()[1:]):
        return 1
    assert depth < 19, (float(a), float(b), float(t[0]))
    return positive(p, a, (a + b) / 2, depth + 1) + positive(p, (a + b) / 2, b, depth + 1)


def score(s):
    if (center - width) ** 2 <= s <= (center + width) ** 2:
        return max(y if y is not None else central(s) for a, b, y in arcs if Q(a) <= s <= Q(b))
    raise ValueError(s)


def central(s):
    return 8177 - 60000 * (s - q) - 2100000 * (s - q) ** 2


def verify(workers):
    from split import rounded

    Y, S, E, R0 = enclosure(rounded(workers))
    assert Q(arcs[0][0]) == (center - width) ** 2 and Q(arcs[7][1]) == (center + width) ** 2
    assert all(a[1] == b[0] for a, b in zip(arcs[:7], arcs[1:8]))
    positive(E - R(".18"), R(-1), R(1))
    print("minimum E above .18")
    assert 6660 < R0 < 6661

    def x(s):
        return (ball(s).sqrt() - ball(center)) / ball(width)

    for a, b, target in arcs:
        if target is None:
            d = S - ball(q)
            target = 8177 - 60000 * d - 2100000 * d**2
        n = positive(Y - target, x(a), x(b))
        print("arc", a, b, "cells", n, flush=True)
    print("scores at six points", *[float(score(s)) for s in points])


if __name__ == "__main__":
    assert __debug__
    verify(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    print("PASS")
