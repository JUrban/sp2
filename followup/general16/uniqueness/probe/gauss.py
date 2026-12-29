"""Separate physical-space test using only (4 s^2 - 33 s + 56) exp(-s)."""

from pathlib import Path
from math import comb, factorial
from itertools import permutations
from flint import arb, arb_poly, ctx
import argparse

score = (-12, 2, 1, 3, 2, 1, 1)


def read():
    global radii, masses, adj, d, R, c
    numbers = iter(
        map(int, (Path(__file__).parent.parent / "cyclic" / "data.txt").read_text().split())
    )
    d = arb(next(numbers)) / 10**12
    R = arb(16) / 5
    radii = [arb(next(numbers)) / 25 for _ in score]
    masses = [arb(next(numbers)) / 10**6 for _ in score]
    adj = {}
    for i in range(7):
        for j in range(i, 7):
            for k in range(j, 7):
                x = 1 + arb(next(numbers)) / 10**10
                for p in permutations((i, j, k)):
                    adj[p] = x
    assert next(numbers, None) is None
    c = 2**14 / (arb.pi() * comb(14, 7))


def cap(t):
    angle = t.acos()
    z = angle / arb.pi()
    for j in range(1, 8):
        z += c * ((2 * j * angle).sin() / j) * ((-1) ** j * comb(14, 7 - j)) / 2**14
    return z


def clipped(b, q):
    # Powers of the cosine in the part with |b e + q u| >= R.
    h = b * b + q * q
    p = 2 * b * q
    cut = (R * R - h) / p
    assert -1 < cut < 1
    powers = [cap(cut)]
    y = c * (1 - cut * cut).sqrt() ** 15
    for j in range(N + 1):
        powers.append((y + j * powers[j - 1]) / (15 + j))
        y *= cut
    # (h+p t)^j by multiplication of exponential generating series.
    u = arb_poly([h**n / fac[n] for n in range(N + 2)])
    v = arb_poly([t * p**n / fac[n] for n, t in enumerate(powers)])
    w = u * v
    return [w[j] * fac[j] for j in range(N + 2)]


def covariance():
    # The seven inner covariances by conditional probabilities.
    entered = []
    for j, a in enumerate(radii):
        u = arb(0)
        for i, b in enumerate(radii):
            S = a * a + b * b
            P = 2 * a * b
            q = -cap((S - R * R) / P)
            for k, x in enumerate(radii):
                t = (S - x * x) / P
                q += adj[i, j, k] * masses[k] * (2 * c / d) * (1 - t * t).sqrt() ** 13 / (x**14 * P)
            u += score[i] * masses[j] * (int(i == j) + q * masses[i])
        entered.append(u)
    var = sum(x * s for x, s in zip(entered, score))
    mu = [sum(x * r ** (2 * k) for x, r in zip(entered, radii)) for k in range(N + 1)]
    # The exterior part by the divergence theorem.
    for b, m, s in zip(radii, masses, score):
        parts = [clipped(b, q) for q in radii]
        sec = clipped(b, R)
        rim = cap(b / (2 * R))
        for j in range(N + 1):
            outer = (sec[j + 1] + (R * R - b * b) * sec[j]) / (2 * R)
            removed = d * R**15 * (outer - R ** (2 * j + 1) * rim) / (16 + 2 * j)
            mu[j] += s * m * (sum(t * A[j] for t, A in zip(masses, parts)) - removed)
    print("Variance", var.str(11), "covariance mass", mu[0].str(11))
    return var, mu


def integrate(mu):
    # Average the test polynomial and exponential over the fractional volume.
    # (8)_j and (10)_j are the rising factorials.
    a = arb_poly([v * fac[7] / (fac[j] * fac[j + 7]) for j, v in enumerate(mu)])
    b = arb_poly([arb(2**j * fac[9]) / (fac[j] * fac[j + 9]) for j in range(N + 1)])
    P = a * b
    ans = arb(0)
    for j in range(N + 1):
        ans += (-1) ** j * (4 * j * (j - 1) + 33 * j + 56) * P[j] * fac[j + 7] / fac[7]
    assert arb(62) ** (N - 1) / fac[N - 1] < arb("1e-70")
    return ans + arb(0, arb("1e-32"))


def baseline():
    c = [178 * 16, -69 * 4, 121, -10, 1]

    def G(x):
        return arb_poly(c)(x) * (-x / 2).exp() / 16

    # Integrals of r^(15+2j) exp(-r^2/2).
    v = R * R / 2
    ex = (-v).exp()
    rem = 1 - ex * sum(v**j / fac[j] for j in range(8))
    whole = G(arb(0)) + sum(m * G(a * a) for m, a in zip(masses, radii))
    for j, y in enumerate(c):
        whole -= d * y * 2 ** (j + 7) * fac[j + 7] * rem / 16
        rem -= ex * v ** (j + 8) / fac[j + 8]
    return d * fac[7] * whole / 2**9


def main(strict=False):
    global N, fac
    ctx.prec = 640 if strict else 480
    N = 380 if strict else 340
    fac = [factorial(i) for i in range(N + 13)]
    read()
    var, mu = covariance()
    x = integrate(mu)
    y = baseline()
    rho_H = d * 256 / (16 * 9)
    ratio = rho_H * x * x / (var * y)
    print("Cross term", x.str(12), "pair", y.str(12), "ratio", ratio.str(12))
    assert y > 0 and var > 0 and ratio > arb("1.065")
    print("PASS")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--strict", action="store_true")
    main(p.parse_args().strict)
