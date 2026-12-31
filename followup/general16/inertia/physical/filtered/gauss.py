"""A smoothing bound valid at every point by the quadratic form on a packing."""

from pathlib import Path
from flint import arb as R, ctx, fmpq as Q, fmpq_poly as Poly
from math import factorial, comb
import json

here = Path(__file__).resolve().parent


def positive(p, low):
    assert p(low) > 0
    roots = p.complex_roots()
    assert sum(m for _, m in roots) == p.degree()
    for a, _ in roots:
        assert a.real < low or not a.imag.contains(0), (a, low)
    print("degree", p.degree(), "strictly positive from", low)


def verify():
    ctx.prec = 370
    z = json.loads((here / "frame.json").read_text())
    assert len(z) == 44 and all(type(u) == int for u in z)

    def lag(sign):
        return Poly(
            [
                Q(5040 * (-1) ** i, factorial(7 + i))
                * sum(c * comb(j, i) * sign**j for j, c in enumerate(z))
                for i in range(len(z))
            ]
        )

    t = Poly([0, 1])
    p = lag(1)
    g = lag(-1)
    positive(-p, 16)
    positive(g * (1 + Q(3, 400) * t) ** 24 - 10**20, 0)
    # h = exp(-|x|^2/128), squared and normalized.
    # (1+3x/400)^(-24) >= exp(-.18 x)
    rate = R(68) / 100
    a = R(1) / 128
    u = R(Q(p(0), 10**20)) * (2 / R.pi()) ** 8
    print("F(0) after spectral normalization", float(u))
    bound = u / (1 - rate * a / 2) ** 8
    print("normalized Gaussian sum", float(bound))
    assert 0 < bound < R(".1097")
    r = R("0.09487804109699087")
    assert R(".1097") < r * R("1.157")
    print("PASS")


if __name__ == "__main__":
    assert __debug__
    verify()
