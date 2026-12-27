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


def fourth(a):
    s = mul(a, a, 124)
    return mul(s, s, 124)


def divide(top, bottom):
    i = next(i for i, t in enumerate(bottom) if t)
    demand(not any(top[:i]) and i == 4)
    out = []
    for n in range(i, 124):
        u = top[n] - sum(v * bottom[n - k] for k, v in enumerate(out))
        out.append(F(u, bottom[i]))
    return out


def times(*args):
    v = [1]
    for a in args:
        v = mul(v, a, 124)
    return v


def cusp_checks():
    # Use theta_2 directly, and Jacobi's product for the logarithm.
    q3 = [0] * 124
    q2 = [0] * 124
    for i in range(-11, 12):
        if i * i < 124:
            q3[i * i] += 1
    for i in range(12):
        if i * (i + 1) < 124:
            q2[i * (i + 1)] = 2
    b = fourth(q3)
    c = [t * (-1) ** k for k, t in enumerate(b)]
    a = [0] + fourth(q2)[:123]
    demand(sub(b, c) == a)
    ell = [0] * 124
    for m in range(1, 124, 2):
        for j in range(1, 124 // m + 1, 2):
            if m * j < 124:
                ell[m * j] -= F(16, j)
    numerator = add(
        times(a, a, a, [F(1, 6)]),
        times(
            add(times(ell, add(b, c)), scale(a, 2)), add(times(b, c), scale(times(a, a), F(1, 10)))
        ),
    )
    denominator = times(a, a, a, a, b, c)
    coef = divide(numerator, denominator)
    demand(coef[:7] == [0, 0, 0, F(-512, 175), 0, F(-2048, 225), 0])
    demand(not any(coef[::2]))
    d = F(26, 125)
    demand(sum(abs(q) * d ** (i - 5) for i, q in enumerate(coef) if i >= 7) < F(63, 10))
    # Coefficients of -2 w^6 Phi_* in powers q^{-4},q^{-2},1.
    polar = scale(times(add(b, c), add(times(b, c), scale(times(a, a), F(1, 10)))), 2)
    pole = []
    for i in range(5):
        val = polar[i] - sum(pole[j] * denominator[4 + i - j] for j in range(i))
        pole.append(F(val, denominator[4]))
    demand(pole == [F(1, 16384), 0, F(21, 10240), 0, F(93, 2560)])
    demand(pole[4] * 16384 + 4320 == F(24, 5) * 1024)
    # Estimate the analytic remainder on the circle.
    r = F(3, 10)
    bottom = F(38, 100000)
    demand(bottom < (1 - 2 * r / (1 - r)) ** 4 and (1 + 2 * r / (1 - r)) ** 4 < 12)
    demand(
        16 * r * (1 - r * r / (1 - r * r)) ** 4 > 3 and 16 * r * (1 + r * r / (1 - r * r)) ** 4 < 8
    )
    demand(sum(F(2**i, factorial(i)) for i in range(7)) > 7)
    demand(
        (16 + F(1, 10)) * (24 * 16 + 16) / (9 * bottom * bottom) + 1 / (18 * bottom * bottom)
        < 10**10
    )
    demand(10**10 * d**117 / r**120 / (1 - d / r) < F(1, 10**6))
    demand(F(2048, 225) > F(63, 10) and F(2048, 225) * d**2 < F(512, 175))
    demand(64 * (F(512, 175) + F(1, 10**6)) < 188)
    print("Cusp power series and all three polar terms pass.")


def e_minus(x):
    demand(x > 0)
    return 1 / sum(x**j / factorial(j) for j in range(120))


def arctan_inv(j, m):
    return sum(F((-1) ** i, (2 * i + 1) * j ** (2 * i + 1)) for i in range(m))


def envelope():
    pi = F("3.14159")
    demand(pi < 16 * arctan_inv(5, 6) - 4 * arctan_inv(239, 3))
    demand(16 * arctan_inv(5, 7) - 4 * arctan_inv(239, 2) < F("3.14160"))
    d = F("0.208")
    demand(e_minus(pi / 2) < d and e_minus(F(11, 3)) / 16 < F(1, 500))
    demand(12 / (1 - F(1, 250000)) < F("12.1") and F("12.1") / (1 - F("12.1") / 250000) < 13)
    v = 8 * (1 - d * d / (1 - d**4)) ** 4
    # Compare also to the weaker estimate used in the paper.
    vv = 8 * (1 - d * d - d**6 / (1 - d**6)) ** 4
    l = (1 + 2 * d**4 / (1 - d**4)) ** 2 + (2 * d / (1 - d**8)) ** 2
    demand(F("4.1416") * l * l / (4 * min(v, vv) ** 4) < F("0.00075"))
    a = F("5.44")
    t = F("1.73206") / 2
    demand((2 * t) ** 2 > 3 and a * a < 3 * pi * pi and 4 * pi - a > F(15, 8))

    # Closed Gaussian moments after extracting exp(-pi*sqrt(3)*r).
    def moment(n):
        h = sum(
            F(factorial(n + j), factorial(j) * factorial(n - j)) / (2 * a * 4) ** j
            for j in range(n + 1)
        )
        return (t / 4) ** n * h / 4

    demand(F("2.149") ** 2 * F("1.73206") < 8 and (F("2.150") ** 2) ** 2 * 3 > 64)
    k = 94 * (moment(6) / F("2.149") + moment(7) * F("2.150"))
    demand(4 * a - 6 * pi < 3 and F(10, 9) ** 30 < 24)
    k += F(".00075") * 24 / (12 * pi)
    demand(k * 32768 * 2**15 / pi < 2500000)
    E = 2500000 * e_minus(4 * a) / 2**15 * 18 * 9**8 * (a + F(15, 8)) / (a - F(121, 72))
    demand(E < 41)
    print("Gaussian moments yield amplitude < 2500000 and annular sum < 41.")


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
        z = shift(g, F("0.935"))
        demand(b > 0 and min(z) > 0)
        total += q * q / (b * h * z[0] ** 2)
    demand(total < 43 and F("0.935") ** 2 < F(7, 8))
    # Norm bound, unpaired expense and surplus.
    demand(43 * 41 < 4 * F(1, 5) * 4320 * F(55, 100))
    demand(F(10001, 10000) * F("6.6") * 41 < F(63, 100) * F(540 * 36, 43))
    demand(F(41, 4320) + F(63, 100) < (p0 - F(1, 5)) * F(83, 100))
    print("Spherical integrals give harmonic coefficient < 43 and expenditure < 83/100.")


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
    demand(len(T) == 11 and T[0] == F("6.6") and w[0] == 0 and min(w) >= 0 and knee == F(".965"))

    # v=(.935+s)/(1+s). Prove positivity coefficientwise for s>=0,
    # applying Sturm's theorem in the other variable.
    def power(lo, hi, n):
        return [comb(n, j) * lo ** (n - j) * hi**j for j in range(n + 1)]

    rows = []
    for i, c in enumerate(T):
        g = gegen(i)
        rows.append(
            add(
                *(
                    scale(mul(power(F(".935"), 1, j), power(1, 1, 10 - j)), c * t)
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
    if hi < 16 * V * V or R + 4 * y <= 0:
        return 0
    lo = max(16 * V * V, B * B + 2 * min(L * v, L * y) + 4 * v * v)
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

        tasks = [(int(alp * B), int(bet * B), 0, B // 4, 0)]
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


if __name__ == "__main__":
    cusp_checks()
    envelope()
    integrate()
    angle_test()
    transfer()
    print("Independent verification passed.")
