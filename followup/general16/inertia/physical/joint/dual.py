"""Independent check of the continuum by inverse Gaussian transforms."""

from values import *
from space import eval_pair, packed, audit


def verify(vertex):
    x, y = map(packed, data(vertex))
    h, k = audit.solve(x, y)
    ctx.prec = 3900
    f, z, a2, cap = physical_terms()
    parts = []
    s = Poly([0, 1])
    for name in names:
        a, p = kernel(name)
        poly = p(a * s)
        parts.append(eval_pair(poly**2, 2 * a, x, h, k))
        if name == "R":
            inner = eval_pair(poly * f, a, x, h, k)
            # Absolute cosine remainder integrated termwise from zero to infinity.
            den = factorial(n) * factorial(n + 7)
            v = (R.pi() ** 2 / a) ** n * 5040 / (den * a**8)
            v *= sum(abs(t) * factorial(n + 7 + i) for i, t in enumerate(p.coeffs()))
            density = 1 + R(10**10) + audit.volume(False) * (R("1e-32") + sum(abs(t) for t in h))
            u = common.profile()
            err = 8 * volume() * density * integral(u**2 - alpha * u) * v
            print("product error below", float(err.abs_upper()))
            assert err < R("1e-18")
            inner += R(0, "1e-18")
    val = sum(t * ball(c) for t, c in zip(parts, (cR, cE, cG, cG))) + ball(r) * inner
    print("exterior cost", vertex, val.str(16), flush=True)
    return val


if __name__ == "__main__":
    assert __debug__
    for v in range(4):
        assert abs(verify(v) - R(exterior_costs[v])) < R(".00001")
    print("PASS")
