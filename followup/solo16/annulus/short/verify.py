"""Exact rational and Arb checks for the squared cutoff 14 argument. Run without options."""

from pathlib import Path
import json
from math import comb, factorial
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_series as Series, arb as R, ctx

ctx.prec = 180
ctx.cap = 136
data = json.loads(Path(__file__).with_name("coefficients.json").read_text())
a = Q(data["a_1000"], 1000)
p = Poly([Q(z, 100000) for z in data["P_100000"]])
w = Poly([Q(z, 10000) for z in data["W_10000"]])
tc = [Q(z, 100000) for z in data["T_100000"]]
x = Poly([0, 1])
g = [Poly([1]), x]
for i in range(1, 10):
    g.append(((2 * i + 14) * x * g[-1] - i * g[-2]) / (i + 14))


def check(ok):
    if not ok:
        raise ArithmeticError("failed comparison")


def controls(y, left, right, deg):
    f = y(Poly([left, right - left]))
    return [sum(f[j] * Q(comb(k, j), comb(deg, j)) for j in range(k + 1)) for k in range(deg + 1)]


def split(row):
    l = [row[0]]
    r = [row[-1]]
    while len(row) > 1:
        row = [(x + y) / 2 for x, y in zip(row, row[1:])]
        l.append(row[0])
        r.append(row[-1])
    return l, r[::-1]


def positive(M, depth=0):
    if all(min(y) >= 0 for y in M):
        return 1
    check(depth < 40)
    if depth % 5 != 4:
        s = [split(y) for y in M]
        return sum(positive(list(L), depth + 1) for L in zip(*s))
    s = [split(y) for y in zip(*M)]
    return sum(positive([list(row) for row in zip(*L)], depth + 1) for L in zip(*s))


def angular():
    check(a > 0 and w[0] == 0 and min(w.coeffs()) >= 0)
    check(tc[0] == Q(696, 100) and len(tc) == 11)
    u = Q(185, 200)
    check(7 * u**2 < 6)
    v = [controls(f, u, 1, 10) for f in g]
    count = 0
    for left, right, h in [(-2, a, Poly([])), (a, 2, w(x - a))]:
        M = []
        for j in range(11):
            T = sum(tc[i] * v[i][j] * g[i](x / 2) for i in range(11)) - h
            M.append(controls(T, left, right, 10))
        count += positive(M)
    print("Angular majorant verified in", count, "rectangles.")


def expand(f):
    b = [Q(0)] * 8
    for i in range(7, -1, -1):
        b[i] = f[i] / g[i][i]
        f -= b[i] * g[i]
    check(not f)
    return b


def constants():
    # Contact polynomials in the variable t = s.s' and z = s.e.
    h = (x + 3) * (x + 40) * x * (x * x - 1) * (x * x - 4)
    b = expand(h(4 * x))
    pz = expand(p(2 * x))
    check(b[0] == Q(4 * 43, 3) and min(b) > 0)
    check(h(-4) / b[0] == Q(540 * 36, 43) and (h(4) + h(-4)) / b[0] == 4320)
    check(all(h(i) == 0 for i in range(-3, 3)))
    check(Q(979, 1000) < pz[0] < Q(981, 1000))
    total = 0
    for i in range(1, 8):
        c = controls(g[i], Q(185, 200), 1, i)
        check(min(c) > 0)
        size = comb(15 + i, 15) - comb(13 + i, 15)
        total += pz[i] ** 2 * b[0] / (size * b[i] * min(c) ** 2)
    check(total < 51)
    print("p0", pz[0], "moment coefficient", R(total).str(12))

    check(Q(34 * 51 * 100, 4 * 4320 * 15) < Q(67, 100))
    step = Q(10001, 10000) * 34 * Q(696, 100)
    frac = step / Q(540 * 36, 43)
    check(frac < Q(78, 100) * Q(68, 100))
    check(Q(67, 100) + step * 167 / (4320 * 80) < Q(785, 1000))
    check((Q(785, 1000) + Q(34, 4320)) / (Q(979, 1000) - Q(15, 100)) < Q(96, 100))
    check(14 * Q(26727, 100000) ** 2 > 1)


def angular_transfer():
    # Bound t_j from above at the upper corner. In s^2=1+2zh+4h^2
    # minimize the right side at z=left and h nearest -left/4. The
    # secant slope (s-1)/u is nondecreasing in both variables.
    ar = R(a)
    c = [R(x) for x in w.coeffs()]
    pols = [-p, w(x - a) - p]

    def upper(j, l, r, v, y):
        # l,r bound the NEGATIVE of the current dot product z, matching |y-js|.
        far_possible = not (1 + 2 * r * v - 10 * v * v < 0)
        twelve_possible = j == 2 and not (
            1 + 2 * r * v - 8 * v * v < 0 or 1 + 2 * l * y - 8 * y * y > 0
        )
        if not (far_possible or twelve_possible):
            return R(0)
        if j == 2 and 1 + 4 * r * v + 2 * v * v < 0 and 1 + 4 * r * y + 2 * y * y < 0:
            return R(0)
        t = j * y
        if r + 4 * t < 0:
            return R(0)
        h = (r + 4 * t) / (1 + 2 * r * t + 4 * t * t).sqrt()
        if h < ar:
            return R(0)
        step = (h - ar).max(0)
        out = R(0)
        for coeff in c[::-1]:
            out = out * step + coeff
        m = (-l / 4).max(j * v).min(t)
        s2 = (1 + 2 * l * m + 4 * m * m).max(14 * v * v)
        if not s2 > 0:
            return None
        a0 = 1 + 2 * l * j * v + 4 * j * j * v * v
        dv = (2 * j * l + 4 * j * j * v) / (1 + a0.max(0).sqrt())
        return out * (-R("5.44") * dv).exp() / (s2**3 * s2.sqrt().sqrt() ** 3)

    def recurse(left, right, lo, hi, bern, depth=0):
        check(depth < 60)
        if min(bern) > 0:
            l, r, v, y = map(R, [left, right, lo, hi])
            i = upper(1, -r, -l, v, y)
            j = upper(2, -r, -l, v, y)
            if i is not None and j is not None and 10001 * (i + j) < 10000 * R(min(bern)):
                return 1, depth
        if right - left > 4 * (hi - lo) or min(bern) <= 0:
            mid = (left + right) / 2
            x1, x2 = split(bern)
            n, b = recurse(left, mid, lo, hi, x1, depth + 1)
            m, d = recurse(mid, right, lo, hi, x2, depth + 1)
        else:
            mid = (lo + hi) / 2
            n, b = recurse(left, right, lo, mid, bern, depth + 1)
            m, d = recurse(left, right, mid, hi, bern, depth + 1)
        return n + m, max(b, d)

    boxes = 0
    deep = 0
    for (l, r), f in zip([(Q(-2), a), (a, Q(2))], pols):
        v, b = recurse(l, r, Q(0), Q(26727, 100000), controls(f, l, r, 7))
        boxes += v
        deep = max(deep, b)
    print("Transfer verified in", boxes, "rectangles, maximum depth", deep)


def contact_anomaly():
    # r(t) = R(-3-t)/R(-4), t in [0,1].
    h = (x + 3) * (x + 40) * x * (x * x - 1) * (x * x - 4)
    r = h(-x - 3) / h(-4)
    unit = Poly(r.coeffs()[1:])
    check(r[0] == 0 and unit(1) == 1 and min(controls(unit.derivative(), 0, 1, 5)) > 0)
    check(unit(Q(2, 5)) < Q(39, 100))
    check(Q(39, 100) * Q(4, 5) < Q(32, 100))
    for k in range(1, 8):
        f = R(8 * k * (k + 1)).sqrt() - 3 * k
        check(k * f < R("2.6") and (k <= 2 or f < R(".8")))
    check(2 * 32 * Q("13/5") < 167)
    # If two products with u are < -3.4 and < -3,
    # the product of those two vectors is > 1 by projection onto u.
    m = Q(17, 5)
    check(3 * m > 4 and (3 * m / 4 - 1) ** 2 > (4 - m**2 / 4) * (4 - Q(9, 4)))
    # Moments of Q(w.h)/q in the Gegenbauer basis, q=h.h.
    bs = expand(h(4 * x))
    c2, c4, c6 = [expand((2 * x) ** i) for i in [2, 4, 6]]
    hq = [4 * u - 5 * v * x + t * x * x for u, v, t in zip(c2, c4, c6)]
    check(hq[0] == (x - 2) * (x - 3) / 6)
    mean = hq[0] - Q(3, 4240)
    en = sum(bs[0] / bs[i] * hq[i] ** 2 for i in range(1, 8))
    test = 4240 * mean**2 - 80 * en
    check(min(controls(mean, 0, Q(6, 5), 2)) > 0)
    for k in range(12):
        check(min(controls(test, Q(k, 10), Q(k + 1, 10), 4)) > 0)
    print("Pair defect estimates pass.")


def shells():
    # Lower bound for the average of the Blichfeldt function on a sphere.
    pi = R.pi()
    H = lambda t: R(2500000) * (-R("5.44") * t).exp() / (t**7 * t.sqrt())
    m = R(13) / 2
    mult = R(2) ** 14 / (pi * comb(14, 7)) * R(2) ** 6 * R(2).sqrt()

    def cap(s, t):
        a = (2 - (s - t) ** 2).max(0) / (2 * s * t)
        b = R(0)
        coef = R(1)
        for k in range(4):
            b += coef * a**k / ((m + 1 + k) * (m + 2 + k))
            coef *= -(m - k) / (2 * (k + 1))
        return mult * s * t * a**8 * a.sqrt() * b

    z = [(R("3.52"), R(32)), (R("4.30"), R("1.5")), (R("5.03"), R(".1"))]
    # The average is monotone in a. Use interval endpoints for s,t.
    for j in range(37416, 55000):
        lo, hi = R(j) / 10000, R(j + 1) / 10000
        val = R(0)
        for s, b in z:
            tt = lo.union(hi)
            if 2 - (s - tt) ** 2 > 0:
                val += b * cap(s, tt)
        check(val > H(lo))
    check(Q(37416, 10000) ** 2 < 14)
    d = R("5.5")
    tail = (
        H(d)
        * 18
        * (1 + d * d / 2) ** 8
        * (R("5.44") + R(15) / (2 * d))
        / (R("5.44") - R(17) / (2 * d))
    )
    check(tail < R(".11") and tail + sum(w for _, w in z) < 34)
    # Sign of K uses two harmless extra estimates.
    check(Q(512, 175) - (Q(2048, 225) + Q(63, 10)) * Q(208, 1000) ** 2 > 2)
    print("Spherical averages pass, tail", tail.str(12))


if __name__ == "__main__":
    contact_anomaly()
    shells()

    constants()
    angular()
    angular_transfer()
    print("All checks pass.")
