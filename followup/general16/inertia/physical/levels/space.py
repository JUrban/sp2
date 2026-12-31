"""Independent integration of the continuous term via both ball corrections."""

from math import comb, factorial
from waves import R, Q, Poly, ctx, ball, names, D, C1, C2, r, profiles, here, kernel
from common import integral, volume
from deform import different, check
from spatial_pair import audit, moment


def eval_pair(poly, rate, physical, h, k):
    # Evaluate the spatial inverse kernel by differentiating the Gaussian.
    # No quadrature of the exterior and no Jacobi coefficients are used.
    s = Poly([0, 1])
    v = R.pi() ** 2 / rate
    A = audit.volume(False)
    B = audit.volume(True)
    p = [(R.pi() / rate) ** 8 * t * factorial(7 + j) / rate**j for j, t in enumerate(poly.coeffs())]
    inv = Poly(
        [
            (-v) ** i * sum(p[j] * comb(j, i) for j in range(i, len(p))) / factorial(7 + i)
            for i in range(len(p))
        ]
    )
    use = inv(0)
    for x, w in audit.vals(physical):
        use += w * inv(4 * x) * (-4 * v * x).exp()
    v1 = inv(4 * s)
    v2 = poly(R(19) / 2 * s)
    use += A * moment(v1 * Poly(h), 4 * v) + B * moment(v2 * Poly(k), R(19) / 2 * rate)
    err = R("1e-32") * (A * moment(v1**2, 8 * v).sqrt() + B * moment(v2**2, 19 * rate).sqrt())
    return use + R(0, err.abs_upper())


def packed(L):
    out = []
    for x, w in L:
        i, j = x * 760000000, w * 10**50
        assert i.denominator == j.denominator == 1
        out.append((int(i), int(j)))
    return out


def verify(vertex, mass):
    x, y = check.read()
    if vertex == 1:
        x, y = different(x, y, mass)
    if vertex == 2:
        x, y = different(x, y, mass, here.parent / "filtered" / "move2.txt", Q(".02"))
    x, y = packed(x), packed(y)
    h, k = audit.solve(x, y)
    ctx.prec = 3000
    prof, b, _, _ = profiles()
    s = Poly([0, 1])
    value = R(0)
    for name, c in zip(names, (D, C1, C2, C2)):
        rate, p = kernel(name)
        poly = p(rate * s)
        value -= c * eval_pair(poly**2, 2 * rate, x, h, k)
        if name == "R":
            value -= ball(r) * eval_pair(poly * b, rate, x, h, k)
            # Absolute Taylor remainder of cosine on the entire real line.
            n = 140
            den = factorial(n) * factorial(n + 7)
            v = (R.pi() ** 2 / rate) ** n * 5040 / (den * rate**8)
            v *= sum(abs(t) * factorial(n + 7 + i) for i, t in enumerate(p.coeffs()))
            # Bound on the continuous density by the shell list and L1 of h.
            density = 1 + R(10**10) + audit.volume(False) * (R("1e-32") + sum(abs(t) for t in h))
            assert 8 * volume() * density * integral(prof**2) * v * ball(r) < R("1e-20")
            value += R(0, "1e-20")
    targets = ["-12785.131", "-12785.112", "-12785.096"]
    print("continuous", vertex, value.str(16), flush=True)
    assert abs(value - R(targets[vertex])) < R(".001")


if __name__ == "__main__":
    assert __debug__
    for v, m in enumerate([0, 10000, 20000]):
        verify(v, m)
    print("PASS")
