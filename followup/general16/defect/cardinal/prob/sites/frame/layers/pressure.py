"""Outward-rounded sign of the first variation in the layer height squared."""

from flint import arb, ctx
import argparse


def compact(t):
    # Half of the real-axis theta sums.
    u = -pi * t
    q = u.exp()
    r = q * q
    eig = [r ** (n * n) for n in range(1, N + 1)]
    b = 1 + 2 * sum(eig) + err
    c = 1 + 2 * sum((-1) ** n * f for n, f in enumerate(eig, 1)) + err
    a = 2 * (u / 2).exp() * sum(r ** (n * (n + 1)) for n in range(N)) + err
    even = (b**15 + c**15 + 15 * a**8 * c**7) / 2
    odd = (10 * a**6 * c**9 - 6 * a**10 * c**5) / 2
    s0 = sum(n * n * q ** (3 * n * n) for n in range(2, N + 1, 2)) + err
    s1 = sum(n * n * q ** (3 * n * n) for n in range(1, N + 1, 2)) + err
    phi = s1 * odd - s0 * even
    # U+iV is the fourth power of theta_4(-1/2+i/(4t)).
    r = (-pi / (4 * t)).exp()
    x = 1 + 2 * sum(r ** (n * n) for n in range(2, N + 1, 2)) + err
    y = 2 * sum(r ** (n * n) for n in range(1, N + 1, 2)) + err
    U = x**4 + y**4 - 6 * x * x * y * y
    V = 4 * x * y * (x * x - y * y)
    assert V > 0
    if t < arb(1) / 6:
        assert U > 0
        # Integral on [0,1] of z^2/(1+(Vz/U)^2), alternating bounds.
        f = -((V / U) ** 2)
        g = sum(f**n / (2 * n + 3) for n in range(8))
        g = g.union(g + f**8 / 19)
        ker = 64 * t**6 * V * g / (U**2 * (U**2 + V**2))
    else:
        alpha = arb.atan2(V, U)
        ker = 64 * t**6 * (V - U * alpha) / (V**2 * (U**2 + V**2))
    return 2 * pi * ker * phi


def main():
    global N, pi, err
    parser = argparse.ArgumentParser()
    parser.add_argument("--strict", action="store_true")
    args = parser.parse_args()
    ctx.prec = 185 if args.strict else 128
    N = 46 if args.strict else 38
    m = 32768 if args.strict else 16384
    pi = arb.pi()
    err = arb(0, arb(2) ** (-160 if args.strict else -110))
    # For all theta sums the first omitted terms have n>=N,
    # magnitude at most 2 n^2 exp(-pi n^2/32), ratio below 1/2.
    assert 4 * N * N * (-pi * N * N / 32).exp() < err.rad()
    assert (arb(N + 1) / N) ** 2 * (-pi * (2 * N + 1) / 32).exp() < arb(1) / 2
    # Absolute bound on the integral up to 1/64.
    z = 16 * pi
    low = 2 * pi * 6000 * 16 * 2**15 * (4 / pi) ** 2 * (z + 1) * (-z).exp()
    assert low < arb(1) / 10**8
    print("Precision", ctx.prec, "truncation", N, "grid", m, flush=True)
    total = arb(0)
    for k in range(m // 64, m):
        t = arb(2 * k + 1, 1) / (2 * m)
        total += compact(t) / m
    print("Compact lower", total.lower().str(7), "upper", total.upper().str(7), flush=True)
    assert total - low > arb(1) / 10000
    print("PASS")


if __name__ == "__main__":
    main()
