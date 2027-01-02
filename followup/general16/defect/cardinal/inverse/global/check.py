"""Verify the global minorants in global.tex. Run with assertions enabled."""

from math import comb, factorial
from pathlib import Path
import sys
from flint import arb, arb_poly, ctx

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import audit as cdf

strict = "--strict" in sys.argv
pi = arb.pi()
a = arb(11) / 5
t = arb(9) / 2
b = arb(1) / 5000
log16 = arb(16).log()
grid = 1350 if strict else 900


def laguerre(data, sign):
    f = arb_poly()
    for k, j in enumerate(data):
        poly = arb_poly(
            [comb(k + 7, k - h) * (-2 * a) ** h / factorial(h) for h in range(k + 1)]
        )
        f += poly * (arb(j * sign**k) / 10**21)
    return f


def bounds(f, left, right):
    m = (left + right) / 2
    g = f(arb_poly([m, 1]))
    return g(arb(0, (right - left) / 2))


def tail(f, s, d):
    shift = f(arb_poly([s, 1]))
    if not all(d * c > 0 for c in shift.coeffs()):
        print(
            "shift failed",
            s,
            d,
            [i for i, c in enumerate(shift.coeffs()) if not d * c > 0],
            flush=True,
        )
        return False
    return True


def upper_law():
    cdf.mesh = grid
    assert 2**24 * (-30 * pi).exp() / 10**6 < arb(1) / cdf.unit
    m = cdf.masses()
    assert sum(m) == cdf.unit and min(m) >= 0
    return arb_poly([arb(v) / cdf.unit for v in m])


def c0(s):
    z = s / 2
    return (
        (z.sinc_pi()) ** 2
        * (-2 * pi * z).exp()
        * (1 + (2 * pi - log16 - arb(1) / 6) * z)
        + (z - 1).sinc_pi() ** 2 / 32 * (1 - (log16 + arb(7) / 4) * (z - 1))
        + (2 - z) / 3072 * (z - 2).sinc_pi() ** 2
    )


def price(x):
    return b * (1 - t * x / 16) * (-t * x).exp()


def ray(s):
    u = arb(s) - 4
    old = 2**24 * 720 / (3072 * pi) * (4 / (pi * u)) ** 7 * (-pi * (3 * u).sqrt()).exp()
    assert pi * arb(3).sqrt() > t and price(arb(s).sqrt()) < -old


def boxes(left, right, check, k=0):
    if check(left, right):
        return 1
    if k >= 24:
        print("failed", left, right, flush=True)
        check(left, right, True)
        raise ValueError("subdivision")
    m = (left + right) / 2
    return boxes(left, m, check, k + 1) + boxes(m, right, check, k + 1)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    print("precision", ctx.prec, "cdf step 1/", grid, flush=True)
    F = upper_law()

    def rhs(l, r):
        s = l.union(r)
        if r <= 2.25:
            return c0(s)
        assert l >= 2.25 and (r <= 4 or l >= 4)
        x = l if l >= 4 else r
        v = F((-pi * (x - 4) / (2 * grid)).exp())
        return (4 - s) / 6144 * ((s - 4) / 2).sinc_pi() ** 2 * v

    ray(30)
    ps = []
    for name in ("small", "large"):
        data = [int(q) for q in (here / (name + ".txt")).read_text().splitlines()]
        assert len(data) == 20
        p = laguerre(data, 1)
        q = laguerre(data, -1)
        value = p(0) + b
        mass = q(0) * (pi / a) ** 8
        print(name, "value", value.str(11), "mass", mass.str(11), flush=True)
        if name == "small":
            assert value < arb(45) / 256 and mass > arb(1) / 25
        else:
            assert value < arb(45) / 128 and mass > arb(5) / 2
        assert tail(p, 30, -1) and tail(q, 30, 1)

        def transform(l, r, show=False):
            if show:
                print(q(l), q(r), bounds(q, l, r))
            return bounds(q, l, r) > 0

        count = boxes(arb(0), arb(30), transform)
        print("frequency", count, flush=True)
        ps.append(p)

    def phys(l, r, show=False):
        cap = rhs(l, r)
        exp = (-a * l.union(r)).exp()
        penalty = price(l.sqrt().union(r.sqrt()))
        for i, p in enumerate(ps):
            result = bounds(p, l, r) * exp + penalty
            if show:
                print("cap", cap, "poly", i, result, flush=True)
            if not result < cap:
                return False
        return True

    ends = [0, 2.25, 4, 6, 9, 13, 20, 30]
    for left, right in zip(ends, ends[1:]):
        print("physical", left, right, boxes(arb(left), arb(right), phys), flush=True)
    print("both global minorants passed")


if __name__ == "__main__":
    main()
