"""Fixed Gaussian times a polynomial of degree at most 129 in squared frequency."""

from pathlib import Path
import json
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "broad"))
import robust
from common import Q, ball, Poly, R, ctx, model, volume, r, factorial


def polynomial():
    data = json.loads((here / "polynomial.json").read_text())
    a, w, c, d = [list(map(ball, data[k])) for k in ("nodes", "weights", "values", "slopes")]
    assert len(a) == len(w) == len(c) == len(d) == 65
    t = Poly([0, 1])
    out = Poly([])
    for i, x in enumerate(a):
        u = Poly([1])
        for j, y in enumerate(a):
            if i != j:
                u *= t - y
        out += u**2 * (c[i] + d[i] * (t - x)) * w[i]
    assert out.degree() == 129
    return out


def target(p):
    u = R.pi() ** 2 / 2
    total = sum(ball(m) * p(ball(s)) * (-u * ball(s)).exp() for s, m in model())
    print("short model", float(total), "origin", float(p(0)))
    # Optional continuum with uncorrelated density beyond s=32.42
    T = ball("32.42")
    x = Poly([0, 1])
    coeff = (x**7 * p)(Poly([T, 1])).coeffs()
    tail = (
        sum(v * factorial(j) / u ** (j + 1) for j, v in enumerate(coeff))
        * (-T * u).exp()
        * 8
        * volume()
        / ball(r)
    )
    print("smooth tail", float(tail), "full model", float(total + tail))
    return total, tail


def norm(f):
    return sum(map(abs, f.coeffs()))


def check_tail(p, start="32.4185", end=60, step=12):
    c = ball(".22")
    u = R.pi() ** 2 / 2 - c
    lo = ball(start)
    bound = ball("5e-6")
    # Check -P and its size on all finite bins, including the last partial one.
    j = 0
    hi = lo
    while not hi >= end:
        hi = lo + R(1) / step
        g = -p(Poly([(hi + lo) / 2, (hi - lo) / 2]))
        assert 2 * g[0] > norm(g), (j, float(lo), float(g[0]), float(norm(g)))
        assert norm(g) * (-u * lo).exp() < bound, (j, float(lo), float(norm(g) * (-u * lo).exp()))
        j += 1
        lo = hi
    # In the infinite bin bound by an exponential series shifted to end.
    y = -p(Poly([end, 1]))
    assert all(v >= 0 for v in y.coeffs())
    rem = max(
        (v * factorial(k) / u**k * (-u * end).exp()).upper() for k, v in enumerate(y.coeffs())
    )
    assert rem < bound
    print("tail sign bins", j, "end cap", float(rem), "global tail factor", float(bound))
    g = (R.pi() / c) ** 8 / ball(r) * bound
    print("tail Gaussian charge before shell adjustment", float(g))
    assert R.pi() ** 2 / c > 40 and g < 91122


if __name__ == "__main__":
    assert __debug__
    ctx.prec = 1200
    u = polynomial()
    target(u)
    check_tail(u)
