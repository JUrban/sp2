"""Rigorous derivatives of the modular contact function using real Taylor bounds."""

from fractions import Fraction as Q
from flint import ctx, arb, arb_series as Series

ORDER = 8
p = arb.pi


def seed(t):
    # Coefficients through order eight, including the tail of each theta series.
    pi = p()
    e = (-2 * pi * t).exp()
    assert e[0] < arb(68) / 100
    tail = Series([arb(0, arb(10) ** -90)] * (ORDER + 1))
    u, r, h = e, e**3, e**2
    a = c = Series([1])
    v = h
    for i in range(1, 28):
        c += 2 * (-1) ** i * u
        a += v
        u *= r
        r *= h
        v *= h ** (i + 1)
    a = 16 * e * (a + tail) ** 4
    c = (c + tail) ** 4
    r = a + c
    z = 2 * (c / a).sqrt().atan()
    v = 2 * (a * c).sqrt() / r
    U = v + z * (c - a) / r
    D = 256 * e * e * r * (U * (1 - 2 * v**2 / 5) - v**3 / 3) / (pi * (a * c) ** 2)
    return D, D * e


def integrate(a, b, depth=0):
    m, h = (a + b) / 2, (b - a) / 2
    try:
        J = seed(Series([arb(m, h), 1]))
    except ValueError:
        J = [Series([arb("nan")] * 9)]
    # Taylor's theorem on the whole interval. Even order retains both remainder signs.
    err = [A[ORDER] * h**ORDER / (ORDER + 1) for A in J]
    if any(not (abs(z) < arb(10) ** -10) for z in err):
        assert depth < 24
        l = integrate(a, m, depth + 1)
        r = integrate(m, b, depth + 1)
        return l[0] + r[0], l[1] + r[1], l[2] + r[2]
    F = seed(Series([m, 1]))
    I = [
        2 * h * (sum(f[i] * h**i / (i + 1) for i in range(0, ORDER, 2)) + w) for f, w in zip(F, err)
    ]
    return I[0], I[1], 1


def main():
    assert __debug__
    ctx.prec = 270
    ctx.cap = ORDER + 1
    assert 2 * (7 * 28 * 29) ** ORDER * Q(68, 100) ** (28**2) < Q(1, 10**90)
    assert Q(30, 28) ** (2 * ORDER) * Q(68, 100) ** 57 < Q(1, 2)
    a, b = arb(1) / 16, arb(5)
    L = seed(Series([a]))[0][0]
    # The increasing seed j bounds 0 <= t < a. D(2 pi t)=j(t) exp(-4 pi t)/2.
    e0 = (4 * p() * a).exp() * L * a
    assert e0 > 0
    I, J, n = integrate(a, b)
    e = (-2 * p() * b).exp()
    d4 = p() * (I - b) + arb(0, p() * e0 + 50 * e)
    d6 = -p() * J + arb(0, p() * e0 + e)
    print("Taylor order", ORDER, "pieces", n)
    print("Derivative at four", d4.str(13))
    print("Derivative at six", d6.str(13))
    c = arb(24576) / 5
    inner = 17280 * d4
    loss = 8 * c + inner
    assert -arb("2.040317") < d4 < -arb("2.040316")
    assert -arb("0.015101") < d6 < -arb("0.015100")
    assert arb("4064.93685") < loss < arb("4064.93686")
    assert arb("17.00395") < 69120 / loss < arb("17.00396")
    for msg, z in [
        ("First shell", inner),
        ("Tail loss", loss),
        ("Cost to tail", 69120 / loss),
        ("Uncorrected", (69120 - loss) / (8 * c)),
        ("After majorant credit", (69120 - loss + inner + 34452) / (8 * c)),
        ("Hypothetical extra 34452", (69120 - loss - 34452) / (8 * c)),
    ]:
        print(msg, z.str(12))


if __name__ == "__main__":
    main()
