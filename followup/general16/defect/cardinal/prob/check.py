"""Rigorous Laplace comparison for the two modular pairs and the signed field.

Python 3.10+ and python-flint. Run without -O. No input files are required.
"""

import argparse
from flint import fmpq_series as series, arb, arb_poly, ctx


def ratio(a, b=1):
    return arb(a) / b


def interval(a, b):
    return (a + b) / 2 + arb(0, (b - a) / 2)


def coefficients(n):
    """Exact power series at both cusps. The variable of the last two is z, with q=z^2."""
    ctx.cap = 2 * n + 8
    L = ctx.cap
    x = series([0, 1])
    W = sum(x ** (i * (i + 1)) for i in range(L) if i * (i + 1) < L) ** 4
    a = 16 * x * W
    b = (1 + 2 * sum(x ** (i * i) for i in range(1, L) if i * i < L)) ** 4
    c = b - a
    u = (b / W).log()
    v = (b / c).log()
    A = (a + b) / (16 * W * b * c**2)
    B = A * u - 2 / (16 * W * b * c)
    C = ((c + b) * v - 2 * a) / (256 * W**2 * b * c)
    A2 = (a**2 + 4 * a * b + b**2) / (48 * W * b * c**3)
    B2 = A2 * u - (b**2 - a**2) / (16 * W * b * c**3)
    C2 = ((c**2 + 4 * c * b + b**2) * v - 3 * (b**2 - c**2)) / (12288 * W**3 * b * c)

    def re(f):
        return series([(-1) ** (j // 2) * f[j] if j % 2 == 0 else 0 for j in range(L)])

    def im(f):
        return series([(-1) ** (j // 2) * f[j] if j % 2 else 0 for j in range(L)])

    U = re(b)
    V = im(b)
    alpha = im(b.log())
    R = U**2 + V**2
    J = U / (re(W) ** 2 * R)
    T = (V - U * alpha) / (64 * re(W) ** 2 * R) - x**2 * V / (3 * R**2)
    assert 16 * A[0] == 48 * A2[0] == 1 and A[1] == A2[1] == 2 and J[0] == 1 and J[2] == -32
    assert C[0] == C[1] == C[2] == C2[0] == C2[1] == C2[2] == C2[3] == C2[4] == 0
    assert T[1] == T[3] == 0 and T[5] * 15 == 1024
    assert C[3] * 3 == 8 and C2[5] * 45 == 128
    return [[arb(f[j]) for j in range(n)] for f in (A, B, C, A2, B2, C2)] + [
        [arb(J[2 * j]) for j in range(n)],
        [arb(T[2 * j + 1]) for j in range(n)],
    ]


X = arb_poly([0, 1])


def small_terms(alpha, h, deriv):
    # Exp(-alpha/x) x^6, differentiated k times.
    R = [arb_poly([1])]
    for k in range(4):
        R.append((alpha + (6 - 2 * k) * X) * R[k] + X**2 * R[k].derivative())
    if h:
        return 2 / arb.pi() ** 7 * (R[1 + deriv] - X**2 * R[deriv])
    return (R[3 + deriv] - 2 * X**2 * R[2 + deriv] + X**4 * R[1 + deriv]) * (
        1 / (2 * arb.pi() ** 6)
    )


def transpose(polys):
    return [arb_poly([f[j] for f in polys]) for j in range(max(map(len, polys)))]


def prepare(n):
    pi = arb.pi()
    A, B, C, D, E, F, J, T = coefficients(n)
    # Error in each of the normalized scalars, including after dividing by x at infinity.
    assert n >= 200
    err = 2 * 10**32 * (n + 1) ** 4 * ratio(9, 23) ** n
    print("Cusp series", n, "terms, truncation below", err.str(8), flush=True)
    lo = {}
    hi = {}
    for deriv in (0, 1):
        for i, k, c in [(1, 3, C), (2, 5, F), (3, 2, T)]:
            lo[i, deriv] = transpose(
                [
                    c[j]
                    * small_terms(
                        pi**2 * (i if i < 3 else ratio(3, 2)) + pi**2 * (j - k), i == 3, deriv
                    )
                    for j in range(k, n)
                ]
            )
        # Large side uses the upper tail and the density.
        op = X * (X - 1) ** 2 * ratio(1, 2)
        if deriv:
            op *= X
        else:
            op = -op
        for i, a, b in [(1, A, B), (2, D, E)]:
            coeff = []
            for j in range(2, n):
                z = arb(1 - j)
                u = op(z)
                coeff.append(
                    arb_poly(
                        [u * (b[j] - arb(16).log() * a[j]) + op.derivative()(z) * a[j], u * a[j]]
                    )
                )
            hi[i, deriv] = transpose(coeff)
        # Exponents are j-1 and j-1/2.
        op = 2 / pi * (X - 1) * (X if deriv else -1)
        hi[3, deriv] = [
            arb_poly([op(arb(1 - j)) * J[j] * pi / 64 for j in range(2, n)]),
            arb_poly([op(ratio(1, 2) - j) * T[j] for j in range(2, n)]),
        ]
    return lo, hi, arb(0, err)


def low(i, x, q, deriv):
    p = lo[i, deriv]
    y = p[-1](q)
    for a in reversed(p[:-1]):
        y = y * x + a(q)
    return y + error


def high(i, x, z, deriv, infinity=False):
    a, b = hi[i, deriv]
    q = z**2
    if i == 3:
        return a(q) + z * b(q) + error
    return (x * a(q) + b(q) if infinity else a(q) + x * b(q)) + error


def leading(i):
    return [0, ratio(4, 3), ratio(512, 45), 1024 / (5 * arb.pi() ** 5)][i]


def quotient(i, x, q, q_over_x):
    # Remove the leading constant from the normalized CDF, divide by x.
    p = lo[i, 0]
    assert p[0][0].overlaps(leading(i))
    y = p[-1](q)
    for a in reversed(p[1:-1]):
        y = y * x + a(q)
    return y + q_over_x * arb_poly(p[0].coeffs()[1:])(q) + error


def verify_interval(left, right, small, depth=0):
    # Certify positive densities and simple CDF bounds on finite intervals.
    x = interval(left, right)
    ok = True
    if small:
        if left == 0:
            q = interval(arb(0), (-(arb.pi() ** 2) / right).exp())
            q_over_x = interval(arb(0), (-(arb.pi() ** 2) / right).exp() / right)
        else:
            q = (-(arb.pi() ** 2) / x).exp()
            q_over_x = q / x
        for i in [1, 2, 3]:
            a = quotient(i, x, q, q_over_x)
            b = low(i, x, q, 1)
            ok &= b > 0 and (a > 0 if i < 3 else a < leading(i))
    else:
        z = (-x / 2).exp()
        for i in [1, 2, 3]:
            a = high(i, x, z, 0)
            b = high(i, x, z, 1)
            ok &= b > 0 and 0 < a < 200 * x
    if ok:
        return 1
    assert depth < 24, (left, right, small)
    mid = (left + right) / 2
    return verify_interval(left, mid, small, depth + 1) + verify_interval(
        mid, right, small, depth + 1
    )


def cdf(i, x):
    if x == 0:
        return arb(0)
    if x < arb.pi():
        q = (-(arb.pi() ** 2) / x).exp()
        p = low(i, x, q, 0)
        return p * q**i if i < 3 else p * x**4 * q * q.sqrt()
    assert x > arb.pi()
    z = (-x / 2).exp()
    return 1 - z**2 * high(i, x, z, 0)


def shape():
    pi = arb.pi()
    n = verify_interval(arb(0), pi, True)
    m = verify_interval(pi, arb(12), False)
    z = interval(arb(0), arb(-6).exp())
    inv = interval(arb(0), ratio(1, 12))
    for i in (1, 2, 3):
        a = high(i, inv, z, 0, True)
        b = high(i, inv, z, 1, True)
        assert 0 < a < 200 and b > 0
    # Extend CDF lower and upper bounds to the ray.
    for i in (1, 2):
        v = low(i, pi, (-pi).exp(), 0) * (-pi * i).exp()
        assert v > leading(i) * (-2 * pi * arb(i).sqrt()).exp()
    assert leading(3) * pi**4 * (-pi / 2).exp() > 1
    print("Verified densities, CDFs,", n, m, "leaves and the ray", flush=True)


def tilted_moments(i, m, T):
    """Integrate powers of X-u against exp(-sX) for small s. X in the i-th law."""
    center = [0, 4, 5, 4][i]
    h = ratio(1, m)
    points = [cdf(i, j * h) for j in range(T * m + 1)]
    weights = [b - a for a, b in zip(points, points[1:])]
    # Last bin [T,infinity) is bounded separately.
    rem = 1 - points[-1]
    eps = 200 * (T**3 + 3 * T**2 + 6 * T + 6) * arb(-T).exp()
    assert 0 < rem < eps
    mass = arb_poly(weights)
    # Given j, the j-th bin has location h*(j+[0,1]).
    unit = interval(arb(0), arb(1))
    v = [(j + unit) * h - center for j in range(m * T)]
    # A common intra-bin exponential can be factored out only for terms of one sign.
    cut = m * center
    single_neg = arb_poly([x * w for x, w in zip(v[:cut], weights[:cut])])
    single_pos = arb_poly([x * w for x, w in zip(v[cut:], weights[cut:])])
    double = arb_poly([x**2 * w for x, w in zip(v, weights)])

    def moments(s):
        q = (-h * s).exp()
        correction = interval(q.lower(), arb(1))
        p0 = mass(q) * correction + arb(0, eps)
        p1 = single_neg(q) * correction + single_pos(q) * q**cut * correction + arb(0, eps)
        p2 = double(q) * correction + arb(0, eps)
        assert p0 > 0
        return center + p1 / p0, p2 / p0 - (p1 / p0) ** 2

    # Lower and upper bounds on the full transform at one s.
    def value(s):
        q = (-h * s).exp()
        return mass(q) * q, mass(q) + q ** (m * T) * rem

    return moments, value


def test_small(moments, T):
    mean = [f(arb(0))[0] for f in moments]
    slope = [2 * mean[-1] - v for v in mean[:2]]
    print("Means", *[s.str(7) for s in mean], "log slopes", *[s.str(7) for s in slope], flush=True)
    lo = [arb(10), arb(10)]
    for j in range(T):
        s = interval(ratio(j, 4 * T), ratio(j + 1, 4 * T))
        v = [f(s)[1] for f in moments]
        for i in [0, 1]:
            q = v[i] - 2 * v[2]
            assert q > 0, (j, i, v, q)
            lo[i] = min(q.lower(), lo[i])
    print(
        "Log convexity on 0 to 1/4,",
        T,
        "intervals, lower bounds",
        *[v.str(8) for v in lo],
        flush=True,
    )
    return slope


def constants(i, m):
    pi = arb.pi()
    a = pi**2 * i
    b = pi**2 * ratio(3, 2)
    beta = 4 * b.sqrt() - 2 * a.sqrt()
    power = ratio(15, 4)
    assert m > ratio(5, 8)
    d = beta / (2 * m - ratio(5, 4))  # sqrt(c)
    k = (
        (leading(i) * a ** ratio(1, 4) / (leading(3) ** 2 * pi.sqrt() * b ** ratio(9, 2))).log()
        + beta * d
        + power * arb(6).log()
    )
    assert k > 0
    return a, b, beta, power, d, k


def ends(i, m, S):
    a, b, beta, power, d, k = constants(i, m)
    B = arb(S)
    print(
        "Index",
        i,
        "sqrt(c) and limit constant bounds",
        d.lower().str(7),
        d.upper().str(7),
        k.lower().str(7),
        k.upper().str(7),
        flush=True,
    )
    # Strict concavity of log W near zero.
    assert (
        -power / ratio(25, 4) ** 2 - beta / (4 * (d**2 + ratio(1, 4)) ** ratio(3, 2)) + k / 50 < 0
    )
    # Compare error coefficients after multiplication by sqrt(s) for s>=S.
    u = B / (B - 1)
    cost = (
        beta * d**2 / 2
        + a.sqrt()
        + u.sqrt() * (2 * b.sqrt() + 25 / (2 * b.sqrt()))
        + (power * 6 + ratio(3, 4) + ratio(11, 2) * u) / B.sqrt()
    )
    gain = k * (2 * (5 * B / (B + 5)).sqrt() - 5 / B.sqrt())
    print("Scaled tail slack", (gain - cost).lower().str(7), flush=True)
    assert gain > cost


def weight(i, m):
    # For larger m the root c^1/2 decreases and the corresponding first exponential grows.
    # Bound k using the opposite endpoint.
    a, b, beta, power, d, k = constants(i, m)
    z = d.lower()

    def logw(s):
        return (
            power * (1 + s / 6).log()
            + beta * s / ((s + z**2).sqrt() + z)
            + k.upper() * (1 - (5 / (5 + s)).sqrt()) ** 2
        )

    return logw


def compact(slope, values, S, steps):
    ws = [weight(i, slope[i - 1]) for i in [1, 2]]
    base = ratio(1, 4)
    inc = ratio(steps + 1, steps)
    lower = arb(10)
    j = 0
    while base < S:
        top = base * inc
        H = values[2](base)[1]
        assert H > 0
        for i in (0, 1):
            G = values[i](top)[0]
            assert G > 0
            slack = G.log() - 2 * H.log() - ws[i](top)
            assert slack > 0, (i + 1, base, slack)
            lower = min(lower, slack.lower())
        j += 1
        base = top
    assert base >= S
    print(
        "Compact interval,", j, "subintervals, log ratio slack at least", lower.str(7), flush=True
    )


def derivative_bound(i, m, steps):
    """Deduce the polynomial weight (1+s/a)^32."""
    a = 5 * (i + 1)
    _, _, beta, power, d, k = constants(i, m)
    u = ratio(1, 16)
    assert power / (6 + u) + beta / (2 * (d**2 + u).sqrt()) > ratio(32, a)
    assert beta**2 * 121**2 > 64**2 * (121 + d**2)
    start = u
    inc = ratio(steps + 1, steps)
    n = 0
    while start < 121:
        end = start * inc
        v = (
            power * (1 + start / 6).log()
            + beta * start / ((start + d**2).sqrt() + d)
            + k * (1 - (5 / (5 + start)).sqrt()) ** 2
        )
        w = 32 * (1 + end / a).log()
        assert v > w, (i, start, v, w)
        start = end
        n += 1
    assert start >= 121
    print("Index", i, "32 derivatives with a =", a, "checked", n, "intervals plus ends", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--strict", action="store_true", help="higher precision and finer grids")
    cfg = parser.parse_args()
    global lo, hi, error
    if cfg.strict:
        ctx.prec = 300
        n, m, T, L, S, steps = 300, 256, 50, 100, 64, 280
    else:
        ctx.prec = 230
        n, m, T, L, S, steps = 248, 160, 40, 64, 48, 180
    print("Precision", ctx.prec, "mesh", m, "moment cutoff", T, "large s from", S, flush=True)
    lo, hi, error = prepare(n)
    shape()
    mom, val = zip(*(tilted_moments(i, m, T) for i in (1, 2, 3)))
    slopes = test_small(mom, L)
    for i in (1, 2):
        ends(i, slopes[i - 1], S)
        derivative_bound(i, slopes[i - 1], steps)
    compact(slopes, val, S, steps)
    print("PASS")


if __name__ == "__main__":
    main()
