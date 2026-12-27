"""Exact rational and Arb checks for the two-diameter argument. Run without options."""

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


def kernel():
    # Bound C_* at the transformed cusp. Series in q = exp(pi*i*w).
    q = Series([0, 1])
    b = (1 + sum(2 * q ** (i * i) for i in range(1, 12))) ** 4
    c = (1 + sum(2 * (-q) ** (i * i) for i in range(1, 12))) ** 4
    u = b - c
    C = (((b + c) * (c / b).log() + 2 * u) * (b * c + u**2 / 10) + u**3 / 6) / (b * c * u**4)
    check(C.prec >= 120 and C.valuation() == 3 and C[3] == -Q(512, 175) and C[5] == -Q(2048, 225))
    check(all(C[j] == 0 for j in range(0, 120, 2)))
    d = Q(208, 1000)
    check(sum(abs(C[j]) * d ** (j - 5) for j in range(7, 120)) < Q(63, 10))
    # Cauchy bound on |q|=3/10.
    t = Q(3, 10)
    check(2 * t / (1 - t) == Q(6, 7))
    check((1 - Q(6, 7)) ** 4 > Q(38, 100000) and (1 + Q(6, 7)) ** 4 < 12)
    check(
        16 * t * (1 - t * t / (1 - t * t)) ** 4 > 3 and 16 * t * (1 + t * t / (1 - t * t)) ** 4 < 8
    )
    check(R(7).log() < 2)
    lo = Q(38, 100000)
    check(17 * (24 * 16 + 16) / (lo**2 * 9) + 1 / (18 * lo**2) < 10**10)
    check(10**10 * (d / t) ** 120 / ((1 - d / t) * d**3) < Q(1, 1000000))
    check(Q(512, 175) > Q(2048, 225) * d**2 and Q(2048, 225) > Q(63, 10))
    check(64 * (Q(512, 175) + Q(1, 1000000)) < 188)
    pi = R.pi()
    check((-pi / 2).exp() < R(d))
    v = 8 * (1 - d**2 - d**6 / (1 - d**6)) ** 4
    norm = ((1 + 2 * d**4 / (1 - d**4)) ** 2 + (2 * d / (1 - d**8)) ** 2) ** 2
    check((pi + 1) * norm / (4 * v**4) < R(".00075"))
    # Subtraction at the frequency-side pole.
    check((-R(2) - R(16).log() - R(5) / 3).exp() < R(".002"))
    check(
        12 / (1 - R(".002") ** 2) < R("12.1") and R("12.1") / (1 - R("12.1") * R(".002") ** 2) < 13
    )
    # Large-w polar coefficient at contact.
    M = (b + c) * (b * c + u * u / 10)
    check(2 * M[0] / Q(u[1]) ** 4 == Q(1, 16384))
    # Envelope at 4. Both bounds after division are nonincreasing thereon.
    alpha = R("5.44")
    target = 2500000
    check(pi * R(3).sqrt() > alpha and 4 * pi - alpha > R(15) / 8)
    # Integrate t^(n-1/2), exponential removed. Integration by parts.
    r = R(4)
    prev, now = 2 / R(3).sqrt(), 1 / r
    for j in range(7):
        prev, now = now, (prev * 3 / 4 + (R(j) + R(1) / 2) * now / pi) / r**2
    v = (2 * r / R(3).sqrt()).sqrt()
    first = 94 * (prev / v + now * v)
    second = R(".00075") * (alpha * r - pi * (r * r - 4) / 2).exp() / (pi * (r * r - 4))
    amp = (first + second) * 32768 / pi * r**7 * r.sqrt()
    check(amp < target)
    e = target * (-alpha * r).exp() * 18 * (1 + r * r / 2) ** 8 / (r**7 * r.sqrt())
    e *= (alpha + R(15) / 8) / (alpha - R(121) / 72)
    check(e < 41)
    print("Cusp amplitude", amp.str(12), "annular sum", e.str(12))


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
    check(tc[0] == Q(66, 10) and len(tc) == 11)
    u = Q(187, 200)
    check(8 * u**2 < 7)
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
        c = controls(g[i], Q(187, 200), 1, i)
        check(min(c) > 0)
        size = comb(15 + i, 15) - comb(13 + i, 15)
        total += pz[i] ** 2 * b[0] / (size * b[i] * min(c) ** 2)
    check(total < 43)
    print("p0", pz[0], "moment coefficient", R(total).str(12))
    check(Q(41 * 43, 4 * 4320) * 5 < Q(55, 100))
    check(Q(41 * 66 * 43, 5400 * 36) * Q(10001, 10000) < Q(63, 100))
    check((Q(63, 100) + Q(41, 4320)) / (Q(979, 1000) - Q(1, 5)) < Q(83, 100))


def angular_transfer():
    # Bound t_j from above at the upper corner. In s^2=1+2zh+4h^2
    # minimize the right side at z=left and h nearest -left/4. The
    # secant slope (s-1)/u is nondecreasing in both variables.
    ar = R(a)
    c = [R(x) for x in w.coeffs()]
    pols = [-p, w(x - a) - p]

    def upper(j, l, r, v, y):
        # l,r bound the NEGATIVE of the current dot product z, matching |y-js|.
        if 1 + 2 * j * r * v + (4 * j * j - 16) * v * v < 0:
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
        s2 = (1 + 2 * l * m + 4 * m * m).max(16 * v * v)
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
        v, b = recurse(l, r, Q(0), Q(1, 4), controls(f, l, r, 7))
        boxes += v
        deep = max(deep, b)
    print("Transfer verified in", boxes, "rectangles, maximum depth", deep)


if __name__ == "__main__":
    kernel()
    constants()
    angular()
    angular_transfer()
    print("All checks pass.")
