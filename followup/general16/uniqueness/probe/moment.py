"""Exact interval test of a mark on seven spherical counts.

No numerical input besides ../cyclic/data.txt. Python 3.10+ and python-flint.
"""

from flint import arb, arb_poly, ctx
from pathlib import Path
from math import comb, factorial
from itertools import combinations_with_replacement
import argparse

mark = (100, -2, -28, -27, -9, -14, 4)
here = Path(__file__).resolve().parent


def setup(prec, name=None):
    global pi, C, d, a, m, W, R
    ctx.prec = prec
    pi = arb.pi()
    C = 2**14 / (pi * comb(14, 7))
    R = arb(16) / 5
    lines = (name or here.parent / "cyclic" / "data.txt").read_text().splitlines()
    d = arb(int(lines[0])) / 10**12
    a = [arb(int(v)) / 25 for v in lines[1].split()]
    m = [arb(int(v)) / 10**6 for v in lines[2].split()]
    W = dict(
        zip(
            combinations_with_replacement(range(7), 3),
            (1 + arb(int(v)) / 10**10 for v in " ".join(lines[3:]).split()),
            strict=True,
        )
    )


def cap(t):
    assert -1 < t < 1
    s = (1 - t * t).sqrt()
    y = t.acos()
    for j in range(2, 15, 2):
        y = ((j - 1) * y - s ** (j - 1) * t) / j
    return C * y


def A(i, j):
    p, q = a[i], a[j]
    v = (p * p + q * q - R * R) / (2 * p * q)
    y = -cap(v)
    for k, b in enumerate(a):
        u = (p * p + q * q - b * b) / (2 * p * q)
        assert abs(u) < 1
        y += W[tuple(sorted([i, j, k]))] * m[k] * C * (1 - u * u).sqrt() ** 13 / (p * q * d * b**14)
    return m[i] * (int(i == j) + m[j] * y)


def interval_moments(p, q, N):
    top = (p + q) ** 2
    low = (p - q) * (p - q)
    x = R * R
    cut = (x - p * p - q * q) / (2 * p * q)
    F = (top - x) * (x - low)
    out = [(2 * p * q) ** 14 * cap(cut) / C]
    c = F.sqrt() ** 15
    for j in range(N):
        out.append(
            (c + arb(2 * j + 15) / 2 * (top + low) * out[-1] - j * top * low * out[j - 1])
            / (j + 15)
        )
        c *= x
    return out


def shell(N, print=print):
    # Diagonal and inner.
    single = [sum(mark[i] * A(i, j) for i in range(7)) for j in range(7)]
    var = sum(s * x for s, x in zip(mark, single))
    assert var > 0
    print("Centered mark variance", var.str(11))
    moments = [sum(s * b ** (2 * j) for s, b in zip(single, a)) for j in range(N)]
    # Exterior from the atoms and the cap. The covariance density vanishes beyond R+p.
    for i, p in enumerate(a):
        if mark[i] == 0:
            continue
        u = [interval_moments(p, b, N) for b in a]
        y = interval_moments(p, R, N)
        f = cap(p / (2 * R))
        z = C / (2 * p) ** 14
        for j in range(N):
            h = 16 + 2 * j
            pos = z * sum(x * row[j] / b**14 for x, row, b in zip(m, u, a))
            neg = d / h * (R**h * f - z / 2 * (y[j + 1] + (R * R - p * p) * y[j]))
            moments[j] += mark[i] * m[i] * (pos + neg)
    print("First moments", *(v.str(11) for v in moments[:5]))
    return var, moments


def series(b, N):
    # Coefficients in k squared for Omega_(2b)(k)
    z = [arb(1)]
    for j in range(1, N):
        z.append(-z[-1] / (4 * j * (b + j - 1)))
    return z


def primitive(v):
    # Antiderivative against k^15 dk, as a polynomial of k^2.
    return arb_poly([0] * 8 + [f / (16 + 2 * i) for i, f in enumerate(v)])


def verify(strict=False):
    setup(520 if strict else 384)
    N = 208 if strict else 180
    assert (arb(256) / 10) ** (2 * N) / factorial(N) ** 2 < arb("1e-130")
    variance, mu = shell(N)
    q = series(8, N)
    S = [
        p * sum(x * b ** (2 * j) for x, b in zip(m, a)) - d * R ** (16 + 2 * j) * p / (16 + 2 * j)
        for j, p in enumerate(q)
    ]
    S[0] += 1
    hat0 = arb_poly([x * y for x, y in zip(q, mu)])
    hat1 = arb_poly([x * 2**j for j, x in enumerate(series(10, N))])
    f, g = primitive(S), primitive((hat0 * hat1).coeffs())
    factor = (2 * pi**8 / factorial(7)) / (2 * pi) ** 16 * (256 * pi**8 / (9 * factorial(8)))
    for n in (14, 112, 224):
        value = arb(0)
        x = arb(1)
        for j in range(1, n + 1):
            y = (1 + arb(7 * j) / n) ** 2
            # Include the Bessel series tails in each integral.
            den = f(y) - f(x) + arb(0, arb("1e-70"))
            num = g(y) - g(x) + arb(0, arb("1e-70"))
            assert den > 0
            value += num**2 / den
            x = y
        target = {14: "1.25", 112: "1.492", 224: "1.495"}[n]
        test = value * factor / variance
        print(n, "intervals, ratio", test.str(11))
        assert test > arb(target)
    print("PASS")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--strict", action="store_true")
    verify(p.parse_args().strict)
