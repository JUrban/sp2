"""Directed harmonic inequalities and the high-distance radial costs."""

import json, sys
from pathlib import Path
from math import comb
from flint import fmpq as Q, fmpq_poly as P, arb as A, arb_poly as AP, ctx

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parents[1] / "solo16/annulus/twelve"))
from flow import g, controls, x
import fourier as ft
from fourier import pi, H, eps

N = 65536
ft.N = N
M = 64
ctx.prec = 130
start = 47 * M // 4
end = 22 * M


def evaluate(k, low, d):
    f, last = ft.poly(k, low)
    p = 2 * k + 2
    amp = 2 ** (7 + 8 * k) / pi
    vals = {}
    for j in range(start - 1, end + 2):
        s = Q(j, M)
        v = (-pi * A(s) / (2 * N)).exp()
        y = f(v)
        # Right endpoints of K with left endpoints of exp for the upper bound.
        lo = y * v - last * v ** (N + 1)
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
        "Amplitude at 12 and 14, k",
        k,
        vals[12 * M].exp().str(7),
        vals[14 * M].exp().str(7),
        flush=True,
    )
    return vals


def weights():
    R = Q(3, 172) * (x + 3) * (x + 40) * x * (x * x - 1) * (x * x - 4)
    t = R(4 * x)
    b = [Q(0)] * 8
    for j in reversed(range(8)):
        b[j] = t[j] / g[j][j]
        t -= b[j] * g[j]
    assert not t and b[0] == 1 and min(b) > 0
    wt = {}
    for j in range(1, 8):
        d = comb(15 + j, 15) - comb(13 + j, 15)
        odd = j % 2
        u = P([g[j][i] for i in range(odd, j + 1, 2)])
        assert u(x * x) * x**odd == g[j]
        threshold = Q(39, 47)
        low = u(threshold)
        assert low > 0 and min(controls(u, threshold, Q(1))) == low
        price = 2 if odd else 6
        wt[j] = 1 / (price * b[j] * d * low**2 * threshold**odd)
    return wt


def expansion(data, i):
    n = data["n"]
    s = x + 10 + Q(i, n)
    ans = {}
    for odd, name in enumerate(["rows", "odd"]):
        rows = data[name]
        terms = [
            (a + n * (b - a) * x) * (s / 4) ** j / data["denom"]
            for j, (a, b) in enumerate(zip(rows[i], rows[i + 1]))
        ]
        for j in range(6 + odd, -1, -2):
            p = terms[j // 2] / g[j][j]
            for k in range(j // 2 + 1):
                terms[k] -= g[j][2 * k + odd] * p
            ans[j] = AP([A(q) for q in p])
        assert not any(terms)
    return ans


def area(s, r):
    d = A(s).sqrt()
    r = A(r)
    a = (2 - (d - r) ** 2) / (2 * r * d)
    p = A(13) / 2
    total = A(0)
    c = A(1)
    for i in range(4):
        total += c * a**i / ((p + 1 + i) * (p + 2 + i))
        c *= -(p - i) / (2 * (i + 1))
    value = 2**20 * A(2).sqrt() / (A.pi() * comb(14, 7)) * d * r * a**8 * a.sqrt() * total
    assert 0 < a < 1 and value > 0
    return value


def certify(a, b, data):
    n = data["n"]
    assert n in (8, 16, 32) and M % n == 0 and data["denom"] == 10**17
    for name in ("rows", "odd"):
        assert len(data[name]) == 12 * n + 1
        assert all(len(r) == 4 and all(type(z) is int for z in r) for r in data[name])
    wt = weights()
    cs = [expansion(data, i) for i in range(12 * n)]
    slack = A(1)
    large = A(0)
    count = 0
    for j in range(start, end):

        def fit(L):
            v = [L[j + t] for t in range(2)]
            diff = max((L[j + t - 1] + L[j + t + 1] - 2 * L[j + t]).upper() for t in range(2))
            assert 0 < diff < A(".05")
            return v, A(-diff / 2).union(A(0))

        v, r = fit(a)
        w, t = fit(b)
        row = (j - 10 * M) // (M // n)

        def check(k, parts):
            nonlocal count, slack, large
            u = A(k).union(A(k + 1)) / parts
            s = (A(j) + u) / M
            h = (A(j % (M // n)) + u) / M
            price = (
                A(".71") * (v[0] + u * (v[1] - v[0]) + r).exp()
                - (w[0] + u * (w[1] - w[0]) + t).exp()
            ) * (s * pi / 2).sin()
            q = {i: f(h) for i, f in cs[row].items()}
            rad = (4 * area(s, "3.38") + area(s, "4.12")) / 5
            err = sum(z * q[i] ** 2 * (s / 4 if i % 2 else 1) for i, z in wt.items())
            cost = q[0] / rad
            dif = q[0] - price - err / (4 * 4320 * rad)
            if not (cost < 420 and dif > 0):
                if parts >= 4096:
                    raise AssertionError(
                        (j, k, float(s.mid()), cost, dif / H(s), q[0] / H(s), price / H(s))
                    )
                check(2 * k, 2 * parts)
                check(2 * k + 1, 2 * parts)
                return
            slack = slack.min((dif / H(s)).lower())
            large = large.max(cost.upper())
            count += 1

        for k in range(8):
            check(k, 8)
    print("Minimum surplus / H", slack.str(8), "upper q0 / B", large.str(8), "pieces", count)


def high():
    # Bound using the logarithmic derivative of r^(-15/2) M(r).
    for q, bound in [(Q(79, 4), "7.2"), (22, "2.7"), (32, ".051"), (56, ".000021")]:
        r = A(q).sqrt()
        d = A("5.44") + A("7.5") / r
        z = H(q) * 18 * (1 + A(q) / 2) ** 8 * d / (d - 16 * r / (q + 2))
        assert z < A(bound)
        print("Tail from", q, z.str(10))
    assert Q(55, 100) ** 2 * 43 * Q(27, 10) / (4 * 4320 * Q(5, 100)) < Q(5, 100)
    assert 420 + Q(55, 100) * Q(27, 10) < 432
    assert (2 * Q(27, 10) + 2 * Q(72, 10) + Q(51, 1000) + Q(21, 10**6)) * Q(55, 100) * Q(66, 10) * (
        1 + Q(1, 10**13)
    ) < Q(17, 1000) * 4320


def curves():
    ft.common()
    return [evaluate(k, *ft.series(k)) for k in [1, 2]]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    high()
    certify(*curves(), json.loads((home / "angular.json").read_text()))
