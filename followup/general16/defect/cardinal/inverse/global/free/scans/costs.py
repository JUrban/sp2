"""Rigorous upper bounds for the signed interaction on the 256-word example."""

from collections import Counter
import sys
from flint import arb, arb_poly, ctx, fmpz_poly

strict = "--strict" in sys.argv
ctx.prec = 352 if strict else 256
pi = arb.pi()
grid = 3600 if strict else 2000
terms = 15 if strict else 12
stop = 24 if strict else 20
limit = 384 if strict else 256
c = arb(45) / 128


def binary():
    mon = [(0, 1), (0, 2), (0, 3), (2, 3), (1, 3), (1, 2)]

    def val(i, j, k, w):
        return (
            (k & w).bit_count()
            + j
            + sum(
                (i >> h & 1) * (w >> u & 1) * (w >> v & 1)
                for h, (u, v) in enumerate(mon)
            )
        ) % 2

    code = [
        sum(val(i, j, k, w) << w for w in range(16))
        for i in [0, 9, 19, 30, 39, 44, 53, 58]
        for j in [0, 1]
        for k in range(16)
    ]
    assert len(set(code)) == 256
    H = {0: 1, 6: 112, 8: 30, 10: 112, 16: 1}
    for x in code:
        assert Counter((x ^ y).bit_count() for y in code) == H
    q = fmpz_poly([0, 1])
    assert sum(
        v * (1 + q) ** (16 - h) * (1 - q) ** h for h, v in H.items()
    ) == 256 * sum(v * q**h for h, v in H.items())
    even = sum(
        q ** (i * i)
        for i in range(-2 * limit, 2 * limit + 1)
        if i % 2 == 0 and i * i < 2 * limit
    )
    odd = sum(
        q ** (i * i)
        for i in range(-2 * limit, 2 * limit + 1)
        if i % 2 == 1 and i * i < 2 * limit
    )
    series = sum(v * even ** (16 - h) * odd**h for h, v in H.items())
    N = [int(series[2 * i]) for i in range(limit)]
    assert N[:6] == [1, 0, 32, 7168, 8160, 258048]
    print(
        "Binary distance counts and reciprocal identity checked. First six shells:",
        N[:6],
        flush=True,
    )
    return N


def theta(t):
    small = t < 1
    w = 1 / t if small else t
    q = (-pi * w).exp()
    n = terms
    a = (
        16
        * q
        * (
            sum(q ** (j * (j + 1)) for j in range(n))
            + arb(0, q ** (n * (n + 1)) / (1 - q))
        )
        ** 4
    )
    b = (
        1
        + 2 * sum(q ** (j * j) for j in range(1, n))
        + arb(0, 2 * q ** (n * n) / (1 - q))
    ) ** 4
    h = b - a
    if small:
        a, b, h = h / t**2, b / t**2, a / t**2
    psi = (-(a + b) * (a / b).log() - 2 * h) / (a * b * h**2)
    J = h / (a * b) ** 2
    return psi, 1 - 256 * (-2 * pi * t).exp() * (J - 6 * psi)


def coefficients():
    P = [arb(0)]
    R = [arb(1)]
    for j in range(1, stop * grid + 1):
        if j * 10 < grid:
            v = arb(j) / grid
            P.append(12 * v**6 * (-pi / v).exp())
            R.append(arb(1))
        else:
            p, r = theta(arb(j) / grid)
            P.append(p)
            R.append(r)
    return arb_poly(R[:-1]), arb_poly(P[1:])


def tail(b):  # Integral stop to infty of t exp(-bt).
    assert b > 0
    return (-b * stop).exp() * (stop + 1 / b) / b


def signed(R, s):
    if s == 4:
        return 0
    k = pi * (4 - s) / 2
    h = (k / grid).exp()
    rest = 10000 * tail(pi - k)
    return (
        (4 - s) / 6144 * ((s - 4) / 2).sinc_pi() ** 2 * (1 + (h - 1) * R(h) + k * rest)
    )


def first(N, R):
    for a in [arb(4) / 3, arb(11) / 8, arb(15) / 11]:
        rho = 16 / a**8
        values = [N[i] * signed(R, a * i) for i in range(2, 11)]
        val = c + sum(values)
        print(
            "scale",
            a.str(9),
            "shell two upper",
            values[0].str(10),
            "one-shell ratio",
            ((c + values[0]) / (rho * c)).str(10),
            "energy upper",
            val.str(10),
            "ratio",
            (val / (rho * c)).str(10),
            flush=True,
        )
        if a < arb(134) / 100:
            assert c + values[0] < rho * c
        if a > arb(137) / 100:
            assert val < arb(88) / 100 * rho * c
    return val


def spectral(N, P):
    a = arb(15) / 11
    rho = 16 / a**8
    first = 1
    for j in range(2, limit):
        s = arb(j) / a
        h = (-pi * s / grid).exp()
        ampl = (1 - h) / (pi * s) * P(h) + 4 * tail(pi * (s - 1))
        first += N[j] * s.sin_pi() * s.sin_pi() / (2 * pi) * ampl
        assert first.is_finite(), (j, s, h, P(h), ampl, s.sin_pi())
    u = arb(limit) / a
    assert u > 180
    assert 2**8 * (-2 * pi * u.sqrt() * (arb(2).sqrt() - 1)).exp() < arb(1) / 2
    tailmass = 2 * 8 * (1 + 2 * arb(limit).sqrt()) ** 16 * (-2 * pi * u.sqrt()).exp()
    assert tailmass < arb(1) / 10**9
    M = rho * (first + tailmass)
    print("M upper", M.str(10), "tail upper", tailmass.str(7), flush=True)
    return M


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    N = binary()
    print(
        "precision",
        ctx.prec,
        "mesh",
        grid,
        "theta terms",
        terms,
        "stop",
        stop,
        flush=True,
    )
    R, P = coefficients()
    E = first(N, R)
    a = arb(15) / 11
    rho = 16 / a**8
    M = spectral(N, P)
    print(
        "excess over target at cost 1/4 at most",
        (E + M / 4 - rho * (c + arb(1) / 4)).str(10),
    )
    print("critical t lower", ((rho * c - E) / (M - rho)).str(10))
    assert M > rho
    assert E + M / 4 < rho * (c + arb(1) / 4)
    assert E + M * arb(257) / 1000 < rho * (c + arb(257) / 1000)


if __name__ == "__main__":
    main()
