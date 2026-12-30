"""Other check using an explicit Taylor error and positive coefficients after substitution."""

from flint import fmpq as Q, fmpq_poly, fmpz_poly, arb, ctx
from math import factorial
from pathlib import Path


def read_num(s):
    l, r = s.split(".")
    return Q(int(l + r), 10 ** len(r))


def check(F, l, h):
    # Transform X=(l+h*y)/(1+y), with positive factor (1+y)^D.
    n = F.degree()
    G = F(fmpz_poly([l, h - l]))
    H = fmpz_poly(list(reversed(G.coeffs())))(fmpz_poly([1, 1]))
    assert H.degree() == n
    if all(t > 0 for t in H.coeffs()):
        return 1
    assert h > l + 1 and H[0] > 0
    m = (l + h) // 2
    return check(F, l, m) + check(F, m, h)


if __name__ == "__main__":
    assert __debug__
    with open(Path(__file__).with_name("profile.txt")) as inp:
        radius, density = map(read_num, inp.readline().split())
        points = [tuple(map(read_num, line.split())) for line in inp]
    assert radius == Q(13, 2) and density == Q(299, 20000)
    assert len(points) == 32 and all(6 < r <= radius**2 and w > 0 for r, w in points)
    ctx.prec = 160
    assert 16 * density * factorial(8) > Q(10164, 10000) * arb.pi() ** 8
    T, D = 52, 512
    terms = [(r, w, 7) for r, w in points] + [
        (Q(4), Q(4320), 7),
        (Q(16, 3), Q(4096), 7),
        (radius**2, -density * radius**16, 8),
    ]
    arr = [Q(1)] + [Q(0)] * D
    err = Q(0)
    tail = arb(0)
    for x, b, m in terms:
        tail += abs(b) * factorial(m) * (2 / (T * arb(x).sqrt())) ** m
        t = -x * T**2 / 4
        for j in range(D + 1):
            arr[j] += b
            b *= t / ((j + 1) * (m + j + 1))
        assert -2 * t < (D + 2) * (D + m + 2)
        err += 2 * abs(b)
    assert err < Q(1, 10**18) and tail < arb(1) / 2
    eps = Q(7, 1000)
    arr[0] -= eps + err
    scale = 2**20
    f = fmpq_poly([v / scale**i for i, v in enumerate(arr)]).numer()
    print("Tail < 1/2, error < 1e-18. Ratio > 1.0164.")
    print("Positive beyond", eps, "on", check(f, 0, scale), "intervals and the tail.")
