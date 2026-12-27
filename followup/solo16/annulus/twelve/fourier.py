"""Modular Fourier envelopes for the signed two-shell test.
Python-flint, exact series and Arb at 130 bits.
"""

import json
from pathlib import Path
from flint import fmpq as Q, fmpq_series as S, arb as A, arb_poly as AP, ctx

ctx.prec = 130
ctx.cap = 232
pi = A.pi()
P0 = Q(208, 1000)
J = 208
eps = Q(1, 10**13)
N = 32768
M = 16


def common():
    r = Q(3, 10)
    bottom = Q(38, 100000)
    assert (1 - 2 * r / (1 - r)) ** 4 > bottom and (1 + 2 * r / (1 - r)) ** 4 < 12
    assert (1 - r * r / (1 - r * r)) ** 4 * 16 * r > 3 and (
        1 + r * r / (1 - r * r)
    ) ** 4 * 16 * r < 8
    assert A(7).log() < 2
    assert (400 * 260 + 8 * 3) / (9 * bottom**2) < 10**12
    assert (48 * 260) / (9 * bottom**2) < 10**12
    z = P0 / r
    assert (-pi / 2).exp() < P0
    assert 10**12 * z**J / P0**5 * (J / (1 - z) + z / (1 - z) ** 2) < eps
    assert (-A(16).log() - 2 - A(77) / 30).exp() < A(".002")
    assert Q(2, 9) * Q(77, 30) - (1 + 13 * Q(2, 1000) ** 2) / 6 > Q(4, 10)
    assert Q(11, 540) * Q(13, 16) * Q(2, 1000) < Q(4, 10)


def series(k):
    q = S([0, 1])
    b = (1 + sum(2 * q ** (n * n) for n in range(1, 16))) ** 4
    c = (1 + sum(2 * (-q) ** (n * n) for n in range(1, 16))) ** 4
    a = b - c
    p = 2 * k + 2
    bc = b * c
    if k == 1:
        pol = bc + a * a / 10
        rem = a * a / 6
    else:
        pol = bc**2 + 2 * a * a * bc / 9 + a**4 / 126
        rem = a * a * bc / 6 + 11 * a**4 / 540
    C = (((b + c) * (c / b).log() + 2 * a) * pol + a * rem) / (bc * a**p)
    D = 2 * (b + c) * pol / (bc * (a / q) ** p)
    assert C.prec >= J and D.prec >= J
    assert C.valuation() == p - 1 and all(C[i] == 0 and D[i + 1] == 0 for i in range(0, J, 2))
    amp = 2 ** (6 + 8 * k)
    ratios = [amp * D[j] for j in range(p, -1, -2)]
    if k == 1:
        assert ratios == [Q(2976, 5), Q(168, 5), 1]
    else:
        assert ratios == [Q(243200, 21), Q(17540, 21), Q(368, 9), 1]
        assert (
            ratios[0] + 4320 * ratios[2] + 61440
            == Q(5242880, 21)
            == Q(amp, 4) * (Q(2, 126) + Q(2, 9))
        )
    # Low t kernel after removing 64*t^6 and the sign (-1)^k.
    low = [(-1) ** (1 + k + (i - 1) // 2) * C[i] for i in range(p - 1, J, 2)]
    assert low[0] > 0
    tail = sum((p - 1 + 2 * i) * abs(w) * P0 ** (2 * i) for i, w in enumerate(low) if i)
    assert (p - 1) * low[0] > tail + eps
    v = 64 * (sum(abs(w) * P0 ** (2 * i) for i, w in enumerate(low)) + eps)
    # Large t signed kernel times q0^p, q0=exp(-pi*t)
    d = [A(0) for _ in range(J + p)]
    for j in range(J):
        if j % 2:
            d[j + p] = A((-1) ** (k + (j + 1) // 2) * C[j])
        else:
            d[j] = pi * A((-1) ** (j // 2) * D[j])
    r = 5 * A(eps)
    cost = sum(abs(w) * P0**j for j, w in enumerate(d)) + r
    print("k", k, "physical", *ratios, "vertical bounds", float(v), cost.str(10), flush=True)
    if k == 2:
        assert v < 260 and cost < A(".0001")
    return low, d


def H(s):
    d = A(s).sqrt()
    return 2500000 * (-A("5.44") * d).exp() / (d**7 * d.sqrt())


def tail(k):
    p = 2 * k + 2
    # Fit the low part by half-integral Gaussian moments and integrate the high exponential.
    d = A(6)
    h = A(p - 1).sqrt() / (2 * d)
    a, b = 1 / (d * h), 1 / d
    for j in range(7):
        a, b = b, ((p - 1) * a / 4 + (A(j) + A(".5")) * b / pi) / (d * d)
    c, e = (A(188), A(".00075")) if k == 1 else (A(260), A(".0001"))
    s = d * d
    v = c / 2 * (a * h.sqrt() + b / h.sqrt()) * (-pi * A(p - 1).sqrt() * d).exp()
    v += e * (-pi * (s - p) / 2).exp() / (pi * (s - p))
    v *= 2 ** (7 + 8 * k) / pi
    if k == 1:
        v *= A(".71")
    assert v < A(".48") * H(s)
    assert pi * A(p - 1).sqrt() > A("5.44") and pi * d > A("5.44") + A("7.5") / d
    print("Tail bound at 6, k", k, (v / H(s)).str(10))


def poly(k, low):
    p = 2 * k + 2
    f = AP([A(low[0], eps)] + list(map(A, low[1:])))
    y = [A(0)]
    for i in range(1, N + 1):
        t = A(i) / (2 * N)
        q = (-pi / (4 * t)).exp()
        y.append(64 * t**6 * q ** (p - 1) * f(q * q))
    return AP(y), y[-1]


def evaluate(k, low, d):
    f, end = poly(k, low)
    p = 2 * k + 2
    amp = 2 ** (7 + 8 * k) / pi
    vals = {}
    for j in range(12 * M - 1, 36 * M + 2):
        s = Q(j, M)
        v = (-pi * A(s) / (2 * N)).exp()
        y = f(v)
        # Right endpoints of K with left endpoints of exp for the upper bound.
        lo = y * v - end * v ** (N + 1)
        hi = y / v
        integral = lo.union(hi) / (2 * N)
        big = sum(
            w * (-pi * A(s + n - p) / 2).exp() / (pi * A(s + n - p)) for n, w in enumerate(d) if w
        )
        big += A(0, 5 * eps) * (-pi * A(s - p) / 2).exp() / (pi * A(s - p))
        z = amp * (integral + big)
        assert z > 0
        vals[j] = z.log()
    print(
        "Amplitude at 14 and 18, k",
        k,
        vals[14 * M].exp().str(7),
        vals[18 * M].exp().str(7),
        flush=True,
    )
    return vals


def certify(a, b):
    # Interpolate log A by convexity and -log H by concavity.
    q = Q(1, M)
    assert Q(15, 4) / 12**2 + A("1.36") / (12 * A(12).sqrt()) < Q(1, 16)
    rec = json.loads(Path(__file__).with_name("flow.json").read_text())
    high = A(0)
    slack = A(1)
    for j in range(12 * M, 36 * M):
        h = [H(Q(j + t, M)).log() for t in range(2)]

        def fit(L):
            v = [L[j + t] - h[t] for t in range(2)]
            diff = max((L[j + t - 1] + L[j + t + 1] - 2 * L[j + t]).upper() for t in range(2))
            assert 0 < diff < A(".02")
            return v, A(-diff / 2).union(A(q * q / 128))

        V, R = fit(a)
        W, T = fit(b)
        for t in range(32):
            u = A(t).union(A(t + 1)) / 32
            r = (V[0] + u * (V[1] - V[0]) + R).exp()
            v = (W[0] + u * (W[1] - W[0]) + T).exp()
            s = (A(j) + u) / M
            price = (A(".71") * r - v) * (s * pi / 2).sin()
            if j < 16 * M:
                index = int((32 * j + t) // M)
                upper = Q(next(row[2] for row in rec if row[0] <= index < row[1]), 1000)
                assert price < upper, (j, t, index, price, upper)
                slack = slack.min((A(upper) - price).lower())
            else:
                assert price < A(".48"), (j, price)
                high = high.max(price.upper())
    print("Minimum price slack", slack.str(10), "upper above squared radius 16 to 36", high.str(10))


if __name__ == "__main__":
    common()
    curves = []
    for k in (1, 2):
        p = series(k)
        tail(k)
        curves.append(evaluate(k, *p))
    certify(*curves)
    print("Fourier checks passed")
