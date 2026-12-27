"""Compare the modular Fourier pair with the angular coefficients for 10 <= s <= 16.
Uses the series and vertical integration of the four-distance check.
"""

import json, sys
from pathlib import Path
from math import comb
from flint import fmpq as Q, fmpq_poly as P, arb as A, arb_poly as AP, ctx

root = Path(__file__).resolve().parent
wide = __name__ == "__main__" and sys.argv[1:] == ["--wide"]
if wide:
    root = root.parent / "wide"
sys.path.insert(0, str(root.parent / "twelve"))
from flow import g, controls, x
import fourier as ft
from fourier import pi, H, eps

N = 65536
ft.N = N
M = 64
ctx.prec = 130
rows = json.loads((root / "lines.json").read_text())
assert rows["n"] == 16 and rows["denom"] == 10**12 and len(rows["rows"]) == 97
rows = rows["rows"]


def evaluate(k, low, d):
    f, end = ft.poly(k, low)
    p = 2 * k + 2
    amp = 2 ** (7 + 8 * k) / pi
    vals = {}
    for j in range(10 * M - 1, 16 * M + 2):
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
        "Amplitude at 10 and 14, k",
        k,
        vals[10 * M].exp().str(7),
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
    for j in [2, 4, 6]:
        d = comb(15 + j, 15) - comb(13 + j, 15)
        u = P([g[j][i] for i in range(0, j + 1, 2)])
        assert u(x * x) == g[j]
        low = u(Q(4, 5))
        assert low > 0 and min(controls(u, Q(4, 5), Q(1))) == low
        wt[j] = 1 / (b[j] * d * low**2)
    return wt


def expansion(i):
    s = x + 10 + Q(i, 16)
    # Use x for the difference from the beginning of a row.
    terms = [
        (a + 16 * (b - a) * x) * (s / 4) ** j / 10**12
        for j, (a, b) in enumerate(zip(rows[i], rows[i + 1]))
    ]
    ans = {}
    for j in [6, 4, 2, 0]:
        p = terms[j // 2] / g[j][j]
        for k in range(j // 2 + 1):
            terms[k] -= g[j][2 * k] * p
        ans[j] = AP([A(q) for q in p])
    assert not any(terms)
    return ans


def area(s):
    d = A(s).sqrt()
    r = A("3.38")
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


def certify(a, b, first=160, limit=2200 if wide else 2800):
    assert 160 <= first < 256 and M % 16 == 0
    wt = weights()
    cs = [expansion(i) for i in range(96)]
    slack = A(1)
    large = A(0)
    parts = 64
    for j in range(first * M // 16, 16 * M):

        def fit(L):
            v = [L[j + t] for t in range(2)]
            diff = max((L[j + t - 1] + L[j + t + 1] - 2 * L[j + t]).upper() for t in range(2))
            assert 0 < diff < A(".05")
            return v, A(-diff / 2).union(A(0))

        v, r = fit(a)
        w, t = fit(b)
        row = (j - 10 * M) // (M // 16)
        for k in range(parts):
            u = A(k).union(A(k + 1)) / parts
            s = (A(j) + u) / M
            h = (A(j % (M // 16)) + u) / M
            amp1 = (v[0] + u * (v[1] - v[0]) + r).exp()
            amp2 = (w[0] + u * (w[1] - w[0]) + t).exp()
            price = (A(".71") * amp1 - amp2) * (s * pi / 2).sin()
            q = {i: f(h) for i, f in cs[row].items()}
            rad = area(s)
            err = sum(z * q[i] ** 2 for i, z in wt.items())
            cost = q[0] / rad
            dif = q[0] - price - err / (24 * 4320 * rad)
            assert cost < limit, (j, k, cost)
            assert dif > 0, (j, k, dif, q[0], price, err / (24 * 4320 * rad))
            slack = slack.min((dif / H(s)).lower())
            large = large.max(cost.upper())
    print("Minimum surplus / H", slack.str(8), "upper q0 / B", large.str(8))
    print(
        "Comparison with angular coefficients passed on",
        (256 - first) * (M // 16) * parts,
        "intervals",
    )


if __name__ == "__main__":
    ft.common()
    certify(*(evaluate(k, *ft.series(k)) for k in (1, 2)))
