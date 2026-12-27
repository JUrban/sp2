"""Independent check using Python integers and fractions. No packages required."""

import json
from fractions import Fraction as F
from math import comb, factorial, isqrt
from pathlib import Path
from functools import lru_cache

record = json.loads(Path(__file__).with_name("coefficients.json").read_text())
knee = F(record["a_1000"], 1000)
p = [F(i, 10**5) for i in record["P_100000"]]
w = [F(i, 10**4) for i in record["W_10000"]]
T = [F(i, 10**5) for i in record["T_100000"]]


def demand(condition):
    if not condition:
        raise ValueError("unsuccessful comparison")


def mul(a, b, cap=10000):
    c = [0] * min(len(a) + len(b) - 1, cap)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[: max(0, cap - i)]):
                if y:
                    c[i + j] += x * y
    return c


def scale(a, t):
    return [t * x for x in a]


def add(*a):
    f = [0] * max(map(len, a))
    for arg in a:
        for i, x in enumerate(arg):
            f[i] += x
    return f


def sub(a, b):
    return add(a, scale(b, -1))


def shift(a, h):
    return [sum(a[k] * comb(k, i) * h ** (k - i) for k in range(i, len(a))) for i in range(len(a))]


def times(*args):
    v = [1]
    for a in args:
        v = mul(v, a, 124)
    return v


def e_minus(x):
    demand(x > 0)
    return 1 / sum(x**j / factorial(j) for j in range(120))


def gegen(n):
    v = [0] * (n + 1)
    for k in range(n // 2 + 1):
        m = n - 2 * k
        v[m] = F((-1) ** k * comb(6 + n - k, n - k) * comb(n - k, k) * 2**m, comb(n + 13, n))
    demand(sum(v) == 1)
    return v


def average(f):
    m = F(1)
    v = F(0)
    for i in range(0, len(f), 2):
        v += f[i] * m
        m *= F(i + 1, i + 16)
    return v


def integrate():
    # Compute harmonic coefficients by spherical quadrature of monomials.
    D = times([3, 4], [40, 4], [0, 4], [-1, 0, 16], [-4, 0, 16])
    Z = [q * 2**i for i, q in enumerate(p)]
    c0 = average(D)
    p0 = average(Z)
    demand(c0 == F(172, 3) and F(".979") < p0 < F(".981"))
    demand(sum(D) + sum(D[::2]) - sum(D[1::2]) == 4320 * c0)
    demand(sum(D[::2]) - sum(D[1::2]) == F(540 * 36, 43) * c0)
    total = 0
    for i in range(1, 8):
        g = gegen(i)
        h = F(1, average(mul(g, g)))
        demand(h == comb(i + 15, i) - comb(i + 13, 15))
        b = h * average(mul(g, D)) / c0
        q = h * average(mul(g, Z))
        z = shift(g, F("0.925"))
        demand(b > 0 and min(z) > 0)
        total += q * q / (b * h * z[0] ** 2)
    demand(total < 51 and F("0.925") ** 2 < F(6, 7))
    # Norm bound, unpaired expense and surplus.
    cov = F(34 * 51, 4 * 4320) / F(".15")
    fee = F("6.96") * 34 * F("1.0001")
    demand(cov < F(".67") and fee < F(".78") * F(".68") * F(540 * 36, 43))
    demand(F(".67") + 167 * fee / (80 * 4320) < F(".785"))
    demand((p0 - F(".15")) * F(".96") > F(".785") + F(34, 4320))
    print("Harmonic moment bound 51 and total expense < .96.")


def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def remainder(f, g):
    r = list(f)
    while len(r) >= len(g):
        a = F(r[-1], g[-1])
        r = trim(sub(r, [0] * (len(r) - len(g)) + scale(g, a)))
    return r


def at(f, t):
    v = 0
    for x in reversed(f):
        v = v * t + x
    return v


def sturmpositive(f, lo, hi):
    demand(at(f, lo) > 0 and at(f, hi) > 0)
    f = trim(f)
    g = [k * f[k] for k in range(1, len(f))]
    chain = [f]
    while g:
        chain.append(g)
        r = remainder(f, g)
        if not r:
            break
        f, g = g, scale(r, -1 / abs(F(r[-1])))

    def changes(x):
        signs = [v > 0 for h in chain if (v := at(h, x))]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    demand(changes(lo) == changes(hi))


def angle_test():
    demand(len(T) == 11 and T[0] == F("6.96") and w[0] == 0 and min(w) >= 0 and knee == F(".94"))

    # v=(.925+s)/(1+s). Prove positivity coefficientwise for s>=0,
    # applying Sturm's theorem in the other variable.
    def power(lo, hi, n):
        return [comb(n, j) * lo ** (n - j) * hi**j for j in range(n + 1)]

    rows = []
    for i, c in enumerate(T):
        g = gegen(i)
        rows.append(
            add(
                *(
                    scale(mul(power(F(".925"), 1, j), power(1, 1, 10 - j)), c * t)
                    for j, t in enumerate(g)
                )
            )
        )
    for j in range(11):
        f = add(
            *(scale([z / F(2**k) for k, z in enumerate(gegen(i))], rows[i][j]) for i in range(11))
        )
        sturmpositive(f, F(-2), knee)
        sturmpositive(sub(f, scale(shift(w, -knee), comb(10, j))), knee, F(2))
    print("All 22 angular Sturm tests pass.")


# Fixed-point calculation of the reflection weights. All z,u,t,s and
# function values here are represented in units of 10^-28.
B = 10**28


def up(a, b):
    return -((-a) // b)


Wc = [int(t * B) for t in w]
demand(all(i == B * t for i, t in zip(Wc, w)))


def growth(x):
    # exp(x) <= (1-x/2^28)^(-2^28). Round each squaring up.
    k = 28
    t = B << k
    demand(x < t)
    h = up(B * t, t - x)
    for i in range(k):
        h = up(h * h, B)
    return h


def term(j, L, R, V, Y):
    v = V * j
    y = Y * j
    # Interval bounds for s^2, t and (s-1)/u, without monotonicity arguments.
    hi = B * B + 2 * max(R * v, R * y) + 4 * y * y
    if hi < 14 * V * V or R + 4 * y <= 0:
        return 0
    lo = max(14 * V * V, B * B + 2 * min(L * v, L * y) + 4 * v * v)
    minmid = B * B + 2 * min(L * V, L * Y)
    maxmid = B * B + 2 * max(R * V, R * Y)
    if maxmid < 10 * V * V and (j == 1 or maxmid < 8 * V * V or minmid > 8 * Y * Y):
        return 0
    if lo <= 0:
        return None
    h = isqrt(lo)
    d = up(B * (R + 4 * y), h) - int(B * knee)
    if d <= 0:
        return 0
    val = 0
    for b in reversed(Wc):
        val = b + up(val * d, B)
    diff = 2 * j * (L + 2 * v)
    slope = diff * B // (B + (isqrt(hi) + 1 if diff >= 0 else h))
    e = growth(up(-136 * slope, 25))
    ratio = isqrt(B**17 // h**15) + 1
    return up(val * e * ratio, B * B)


def transfer():
    demand(int(knee * B) == knee * B)
    demand(14 * F(26727, 100000) ** 2 > 1)
    total = 0
    depth = 0
    for alp, bet, f in [(-2, knee, scale(p, -1)), (knee, 2, sub(shift(w, -knee), p))]:
        # Taylor expansion at left endpoint, retaining negative terms.
        deg = len(f) - 1
        g = [int(t * B) * B ** (deg - k) for k, t in enumerate(f)]
        demand(all(t * B == int(t * B) for t in f))

        @lru_cache(maxsize=8192)
        def lower(left, right):
            y = g.copy()
            for j in range(len(y) - 1):
                for i in range(deg - 1, j - 1, -1):
                    y[i] += left * y[i + 1]
            return (
                y[0] + sum(min(t, 0) * (right - left) ** i for i, t in enumerate(y) if i)
            ) // B**deg

        tasks = [(int(alp * B), int(bet * B), 0, 26727 * B // 100000, 0)]
        while tasks:
            l, r, v, y, n = tasks.pop()
            depth = max(n, depth)
            demand(n < 70 and r > l and y > v)
            slack = lower(l, r)
            if slack > 0:
                # The previous origin at j*s approaches along -s.
                u = term(1, -r, -l, v, y)
                t = term(2, -r, -l, v, y)
                if u is not None and t is not None and 10000 * slack > 10001 * (u + t):
                    total += 1
                    continue
            if slack <= 0 or (r - l) > 6 * (y - v):
                m = (l + r) // 2
                tasks.extend([(l, m, v, y, n + 1), (m, r, v, y, n + 1)])
            else:
                m = (v + y) // 2
                tasks.extend([(l, r, v, m, n + 1), (l, r, m, y, n + 1)])
    print("Fixed-point check passes on", total, "boxes, maximum depth", depth)


def defects():
    r = times([0, 1], [37, -1], [3, 1], [8, 6, 1], [5, 6, 1])
    u = scale(r[1:], F(1, 36 * 720))
    sturmpositive([k * u[k] for k in range(1, len(u))], F(0), F(1))
    demand(at(u, F(1)) == 1 and at(u, F(2, 5)) < F(39, 100))
    for k in range(1, 8):
        demand(8 * k * (k + 1) < (3 * k + F(13, 5 * k)) ** 2)
        demand(k <= 2 or 8 * k * (k + 1) < (3 * k + F(4, 5)) ** 2)
    demand(F(4, 5) * F(39, 100) < F(32, 100) and F(13, 5) * 64 < 167)
    demand((F(34, 10) * 3 - 4) ** 2 > (16 - F(34, 10) ** 2) * 7)
    D = times([3, 4], [40, 4], [0, 4], [-1, 0, 16], [-4, 0, 16])
    # Compute harmonic norm squared in the parameter |u+v|^2.
    tot = [0]
    for i in [2, 4, 6]:
        g = gegen(i)
        h = F(1, average(mul(g, g)))
        b = h * average(mul(g, D)) / average(D)
        z = [h * c * average(mul(g, [0] * j + [2**j])) for j, c in zip((2, 4, 6), (4, -5, 1))]
        tot = add(tot, scale(mul(z, z), 1 / b))
    m = [1 - F(3, 4240), -F(5, 6), F(1, 6)]
    sturmpositive(m, 0, F(6, 5))
    sturmpositive(sub(scale(mul(m, m), 4240), scale(tot, 80)), 0, F(6, 5))
    print("Exceptional contact graph and projection comparisons pass.")


def shells():
    # Bound a circle integral using the binomial polynomial and
    # a rational interval of length .001 in the distance.
    def root(x):
        demand(x >= 0)
        return F(isqrt(int(x * 10**24)), 10**12)

    alpha = F("5.44")
    pi = F(22, 7)
    base = F(13, 2)
    const = 2**20 * root(F(2)) / (pi * comb(14, 7))
    poly = [1, -F(13, 4), F(13 * 11, 2 * 16), -F(13 * 11 * 9, 6 * 64)]
    for i in range(4):
        poly[i] /= (base + i + 1) * (base + i + 2)

    def val(d, r):
        return max(0, (2 - (r - d) ** 2) / (2 * r * d))

    def cap(s, t, r):
        # The minimum of a(d) on the interval occurs at an endpoint.
        x = min(val(s, r), val(t, r))
        if not x:
            return 0
        return s * r * const * x**8 * root(x) * at(poly, x)

    R = [F("3.52"), F("4.30"), F("5.03")]
    J = [32, F(3, 2), F(1, 10)]
    demand(F(3741, 1000) ** 2 < 14)
    # Round exp down on the equally spaced grid.
    bound = F(int(10**12 / e_minus(alpha * F(3741, 1000))), 10**12)
    r = alpha / 1000
    for j in range(3741, 5500):
        s, t = F(j, 1000), F(j + 1, 1000)
        y = sum(m * cap(s, t, z) for m, z in zip(J, R))
        demand(y * bound * s**7 * root(s) > 2500000)
        bound = F(int(10**12 * bound * (1 + r + r * r / 2)), 10**12)
    end = F(11, 2)
    tail = 2500000 * 18 * (1 + end * end / 2) ** 8 / (bound * end**7 * root(end))
    tail *= (alpha + 15 / (2 * end)) / (alpha - 17 / (2 * end))
    demand(tail < F(".11") and tail + sum(J) < 34)
    demand(F(512, 175) - (F(2048, 225) + F(63, 10)) * F(208, 1000) ** 2 > 2)
    print("Spherical averages pass on 1759 radial intervals.")


if __name__ == "__main__":
    defects()
    shells()
    integrate()
    angle_test()
    transfer()
    print("Independent verification passed.")
