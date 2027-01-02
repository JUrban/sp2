"""Rigorous radial and spherical estimates in inverse.tex.
Requires python-flint. Run with assertions enabled.
"""

from fractions import Fraction as Q
import sys
from flint import arb, ctx
from angles import first, second, ends

strict = "--strict" in sys.argv
ctx.prec = 320 if strict else 256
pi = arb.pi()
unit = 2 ** (126 if strict else 112)
mesh = 450 if strict else 300


def ceil(z):
    return int(z.upper().ceil().unique_fmpz())


def cdf(t):
    """Enclose 256 exp(-2 pi t) J (1-6 psi/J)."""
    small = t < 1
    w = 1 / t if small else t
    q = (-pi * w).exp()
    n = 14 if strict else 12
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
    c = b - a
    if small:
        a, b, c = c / t**2, b / t**2, a / t**2
    J = c / (a * b) ** 2
    psi = (-(a + b) * (a / b).log() - 2 * c) / (a * b * c**2)
    return 256 * (-2 * pi * t).exp() * (J - 6 * psi)


def masses():
    """Stochastic lower bound on the distribution, on j/mesh for j>=0."""
    grid = [0]
    for j in range(1, (6 if strict else 5) * mesh + 1):
        if j * 10 < mesh:
            val = 1  # 1/unit upper bound by the analytic small t estimate
        else:
            val = ceil(unit * cdf(arb(j) / mesh))
        assert 0 <= val <= unit
        grid.append(max(grid[-1], val))
    grid.append(unit)
    return [b - a for a, b in zip(grid, grid[1:])]


def point(m, l, h):
    """Upper bound times unit on -C(sqrt(4+u)) for l/1000<=u<=h/1000."""
    assert l >= 0 and h > l and l // 1000 == (h - 1) // 1000
    z = ceil(unit * (-pi * l / (2000 * mesh)).exp())
    y = 0
    for v in reversed(m):
        y = v + (y * z + unit - 1) // unit
    if l < 2000:
        t = pi * l / 2000
        sinc = t.sin() / t if l else arb(1)
        pre = arb(h) / 6144000 * sinc**2
    else:
        # sin^2(pi u/2) is monotone on each integer interval
        j = h if (l // 1000) % 2 == 0 else l
        pre = (pi * j / 2000).sin() ** 2 * 1000 / (1536 * pi**2 * l)
    return ceil(y * pre)


def radial(m, a, b, step):
    if strict and step > 1:
        step = 1 if step <= 5 else step // 2
    return Q(
        max(point(m, i - 4000, min(i + step, b) - 4000) for i in range(a, b, step)),
        unit,
    )


def ray():
    # Twice the first dyadic term of the estimate in the paper
    r = 40
    u = arb(r - 4)
    dyadic = 18 * (2 * r + 2) ** 8 / arb(256)
    value = (
        2**24 * 720 / (3072 * pi) * (4 / (pi * u)) ** 7 * (-pi * (3 * u).sqrt()).exp()
    )
    assert 2 * dyadic * value < arb(1) / 5000
    return Q(1, 5000)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert 2**24 * (-30 * pi).exp() / 10**6 < arb(1) / unit
    b = first()
    a1, a2 = second()
    m = masses()
    assert sum(m) == unit and min(m) >= 0
    worst = Q(0)
    print("upper bounds rounded up in units of 10^-15 and 10^-6")
    print("    bin   kernel         contribution")
    for a, z, f in zip((4000,) + ends[:-1], ends, b):
        g = radial(m, a, z, 1)
        worst = max(worst, g * f)
        print("%7d %12d %12d" % (z, -(-(10**15) * g // 1), -(-(10**6) * g * f // 1)))
    # Bound [6,7.2] and (7.2,7.75] with a shared cumulative count.
    h = radial(m, 6000, 7200, 5)
    j = radial(m, 7200, 7750, 5)
    assert h >= j
    mid = a1 * h + (a2 - a1) * j
    print(
        "upper bounds on two middle weights",
        -(-(10**15) * h // 1),
        -(-(10**15) * j // 1),
    )
    far = Q(0)
    a = 7750
    for r in range(10, 41, 2):
        step = 10 if r <= 16 else 50
        g = radial(m, a, 1000 * r, step)
        price = g * Q(18, 256) * (r + 2) ** 8
        far += price
        print(
            "%7d %12d %12d"
            % (1000 * r, -(-(10**15) * g // 1), -(-(10**6) * price // 1))
        )
        a = 1000 * r
    total = worst + mid + far + ray()
    print("near middle far ray total, upper bounds times 10^6")
    print(*[-(-(10**6) * v // 1) for v in [worst, mid, far, ray(), total]])
    assert (
        worst <= Q(416913, 10**6) and mid <= Q(41498, 10**6) and far <= Q(22470, 10**6)
    )
    assert total < Q(482, 1000)
    print("row bound passed")


if __name__ == "__main__":
    main()
