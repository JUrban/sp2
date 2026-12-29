"""Simultaneous spectral inequalities for the adjusted triangle profile.

Analytic estimates in probe.tex. The parent cyclic certificate is also needed.
"""

import argparse
from flint import arb, arb_poly, ctx
from math import factorial, comb

import moment as base


def spherical():
    # Normalized Bessel average is positive up to 10, by Bernstein coefficients at order 37.
    q = base.series(8, 38)
    assert all(
        sum(comb(j, k) * q[k] * 100**k / comb(37, k) for k in range(j + 1)) > 0 for j in range(38)
    )
    a = 2**7 * factorial(7)
    v = a * arb(10).bessel_j(7) / 10**7
    d = -a * arb(10).bessel_j(8) / 10**7
    assert v * v + d * d < arb(1) / 40**2
    assert base.pi**8 / factorial(8) * (arb(13) / 10) ** 16 < 16


def envelope(k):
    if k == 0:
        return arb(16)
    u = arb(13) * k / 10
    x = u * u / 32
    T = 8 * factorial(7) / x**8 * (1 - (-x).exp() * sum(x**j / factorial(j) for j in range(8)))
    return min(
        (16 * (T + arb(1) / 40)).upper(), (arb(16 * 16 * 645120) / (9 * u**7)).upper(), arb(16)
    )


def density_polynomials(N):
    q = base.series(8, N)
    S = [
        p * sum(x * b ** (2 * j) for x, b in zip(base.m, base.a))
        - base.d * base.R ** (16 + 2 * j) * p / (16 + 2 * j)
        for j, p in enumerate(q)
    ]
    S[0] += 1
    C = []
    for i in range(7):
        base.mark = tuple(int(j == i) for j in range(7))
        _, mu = base.shell(N, print=lambda *args: None)
        C.append(arb_poly([x * y for x, y in zip(mu, q)]))
    return S, C


def uppers(N, M, S):
    assert arb("102.4") ** (2 * N) / factorial(N) ** 2 < arb("1e-125")
    delta = arb(1) / (2 * M)
    # Taylor coefficients at midpoint up to degree five.
    sums = [arb_poly([q * comb(2 * j, t) for j, q in enumerate(S)]) for t in range(6)]
    assert 1 + sum(base.m) + base.d * base.R**16 / 16 < 10**7
    rem = 10**7 * (base.R * delta) ** 6 / factorial(6) + arb("1e-80")
    a = arb(0)
    weights = []
    for j in range(32 * M):
        mid = a + delta
        z = mid * mid
        y = (
            sums[0](z)
            - sum(abs(p(z)) * (delta / mid) ** t for t, p in enumerate(sums[1:], 1))
            - rem
        )
        low = max(y.lower(), (arb(3) / 20).lower())
        weights.append((envelope(a) / low).upper())
        a = arb(j + 1) / M
    assert a == 32
    # Integrate the upper step function against the powers k^(15+2j).
    moments = [arb(0)] * (2 * N - 1)
    for i, w in enumerate(weights):
        b = arb(i + 1) / M
        step = w - (weights[i + 1] if i + 1 < len(weights) else 0)
        x = b * b
        t = step * x**8
        for j in range(2 * N - 1):
            moments[j] += t
            t *= x
    return [v / (16 + 2 * j) for j, v in enumerate(moments)]


def check(strict):
    N, M, bits = (448, 96, 1320) if strict else (412, 48, 1024)
    base.setup(bits, base.here / "adjusted.txt")
    spherical()
    print("Terms", N, "grid", M, "bits", bits, flush=True)
    A = [[base.A(i, j) for j in range(7)] for i in range(7)]
    pi = base.pi
    factor = 2 * pi**8 / (factorial(7) * (2 * pi) ** 16)
    b = sum(
        abs(A[i][j]) / (base.a[i] * base.a[j]) ** (arb(15) / 2) for i in range(7) for j in range(7)
    )
    print("Inner and outer tail coefficients", b.sqrt().str(7), (2 * base.d * base.R).sqrt().str(7))
    tail = (
        factor
        * 645120**2
        * (b.sqrt() + (2 * base.d * base.R).sqrt()) ** 2
        * (arb(256 * 645120) / (9 * (arb(13) / 10) ** 7))
        * 20
        / (3 * 6 * 32**6)
    )
    assert tail < arb(3) / 100
    print("Tail bound", tail.str(8), flush=True)
    S, C = density_polynomials(N)
    mu = uppers(N, M, S)
    left = [[0] * 7 for _ in range(7)]
    for i in range(7):
        for j in range(i + 1):
            v = factor * sum(z * t for z, t in zip((C[i] * C[j]).coeffs(), mu))
            assert v.is_finite()
            left[i][j] = left[j][i] = arb(4) / 5 * A[i][j] - v + arb(0, arb("1e-32"))
    for j in range(7):
        pivot = left[j][j]
        print("Pivot", j + 1, pivot.str(10), flush=True)
        assert pivot > 0
        for i in range(j + 1, 7):
            for k in range(j + 1, 7):
                left[i][k] -= left[i][j] * left[j][k] / pivot
    print("PASS")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--strict", action="store_true")
    check(p.parse_args().strict)
