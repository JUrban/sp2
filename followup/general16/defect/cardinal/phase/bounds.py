"""Deep-phase costs and the cubic stress at the lattice, with Arb.

Run with Python, python-flint and assertions enabled. Uses the identical
theta series and monotonicity arguments as ../bend/check.py. The independent
flag uses the coordinate description of the reciprocal lattice instead.
"""

from flint import fmpz_poly, arb, ctx
import argparse


def verify(q, *data):
    if not q:
        raise ArithmeticError(*data)


def shells(second):
    z = fmpz_poly([0, 1])
    if second:
        # G = D16 + R/2. Track 4 times the square and alternating integral sum.
        x = sum(z ** (4 * j * j) for j in range(-10, 11))
        y = sum((-1) ** (j % 2) * z ** (4 * j * j) for j in range(-10, 11))
        h = sum(z ** ((2 * j + 1) ** 2) for j in range(-10, 10))
        theta = x**16 + y**16 + 30 * (x * h) ** 8 + h**16
        N = {n: int(theta[4 * n]) for n in range(3, 100, 2)}
        E = {n: int(theta[2 * n]) // 2 for n in range(4, 100, 2)}
        divisor = 240
    else:
        # L is similar to sqrt(2)G. Hamming code weight enumeration.
        dist = [0] * 17
        for word in range(1 << 16):
            if word.bit_count() % 2:
                continue
            mask = 0
            for i in range(16):
                if (word >> i) & 1:
                    mask ^= i
            if mask == 0:
                dist[word.bit_count()] += 1
        verify(sum(dist) == 2048, dist)
        even = sum(z ** (x * x) for x in range(-14, 15, 2))
        odd = sum(z ** (x * x) for x in range(-13, 15, 2))
        half = sum(z ** (4 * x * x + 2 * x) for x in range(-8, 8))
        theta = sum(k * even ** (16 - i) * odd**i for i, k in enumerate(dist) if k)
        theta += 2048 * z**4 * half**16
        N = {n: int(theta[2 * n]) for n in range(3, 100, 2)}
        E = {n: int(theta[n]) for n in range(4, 100, 2)}
        divisor = 120
    verify(all(v > 0 and v % divisor == 0 for v in N.values()))
    N = {n: v // divisor for n, v in N.items()}
    verify([N[n] for n in (3, 5, 7)] == [512, 18432, 193536])
    verify([E[n] for n in (4, 6, 8)] == [4320, 61440, 522720])
    return N, E


def R(j, m, K):
    t = arb(j) / m
    v = 1 / t if j < m else t
    q = (-arb.pi() * v).exp()
    verify(q < arb(1) / 20)
    a = (
        16
        * q
        * (sum(q ** (k * (k + 1)) for k in range(K)) + arb(0, (2 * q ** (K * (K + 1))).upper()))
        ** 4
    )
    rem = arb(0, (4 * q ** (K * K)).upper())
    b = (1 + 2 * sum(q ** (k * k) for k in range(1, K)) + rem) ** 4
    c = (1 + 2 * sum((-1) ** k * q ** (k * k) for k in range(1, K)) + rem) ** 4
    if j < m:
        a, b, c = c / t**2, b / t**2, a / t**2
    r = c / (6 * (a * b) ** 2) - ((a + b) * (b / a).log() - 2 * c) / (a * b * c**2)
    verify(r > 0, j)
    return r


def main(second):
    ctx.prec = 336 if second else 256
    m, K = (1024, 14) if second else (512, 11)
    print(
        "counts via",
        "D16 + R/2" if second else "Hamming code",
        "mesh",
        m,
        "precision",
        ctx.prec,
        "order",
        K,
    )
    N, E = shells(second)
    cost = {n: N[n] * (n - 2) ** 2 for n in range(5, 100, 2)}
    deriv = {n: N[n] * n for n in cost}
    cubic = {n: E[n] * n * n for n in range(6, 100, 2)}
    pi = arb.pi()
    T = 10
    q0 = m // 8
    first = R(q0, m, K) / 8
    P, D = first * sum(cost.values()) / (2 * pi), first * sum(deriv.values()) / 32
    verify(P < arb(1) / 10**12 and D < arb(1) / 10**12)
    for n in cost:
        b = pi * (n - 4) / 2
        f = (-T * b).exp() / (1536 * b)
        P += f * cost[n] / (2 * pi)
        D += f * deriv[n] * (T + 1 / b) / 32
    print("path and slope contributions outside [1/8,10]", P, D)
    third = 3 * pi * pi / 8
    tail = third * first * sum(cubic.values())
    for n in cubic:
        b = pi * (n - 4) / 2
        tail += third * cubic[n] * (-T * b).exp() * (T + 1 / b) / (1536 * b)
    slope3 = 1 / (1536 * pi * pi)
    d3 = pi * pi / 12288
    for j in range(q0 + 1, T * m + 1):
        left = arb(j - 1) / m
        right = arb(j) / m
        r = R(j, m, K)
        y = (-pi * left / 2).exp()
        z = y * y
        p = arb(cost[99])
        d = arb(deriv[99])
        for n in range(97, 4, -2):
            p = p * z + cost[n]
            d = d * z + deriv[n]
        mult = r * y**5 / m
        P += mult * p / (2 * pi)
        D += mult * d * right / 32
        v = arb(cubic[98])
        for n in range(96, 5, -2):
            v = v * z + cubic[n]
        tail += third * mult * y * right * v
        if j <= 4 * m:
            Nlower = (2 * pi * left).exp() / 1536 - r
            if Nlower > 0:
                d3 -= third * left * Nlower * (-2 * pi * right).exp() / m
                slope3 -= left * Nlower * (-3 * pi * right / 2).exp() / (4 * m)
    print("path cost through 99, upper", P)
    print("positive slope through 99, upper", D)
    print("c'(3), upper", slope3)
    verify(P < arb(93) / 100, P)
    verify(D < arb(21) / 100, D)
    verify(slope3 < -arb(4) / 1000, slope3)
    print("c'''(4), upper", d3)
    print("third derivative cost through 98, upper", tail / 72)
    verify(tail / 72 < arb(4) / 10, tail)
    verify(d3 < -arb(3) / 1000, d3)
    print("PASS")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--independent", action="store_true")
    main(p.parse_args().independent)
