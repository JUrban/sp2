"""Evaluate the affine score on the four positive spectra."""

from six import *
from angles import linear, charge
from gaps import pair
from deform import different
from pair_value import exterior, integrate
from minorant import disk_poly
from math import factorial

start = Q(19, 2)
end = 90
n = 240
error = "1e-80"
exterior_costs = ["16832.45751", "16832.42407", "16832.39501", "17096.71157"]
d1 = Q(".000003")
d2 = Q(".001")
k1 = 2 * B + alpha
k2 = B + Iplus + 7384 + alpha
cR = 1 / (4 * gamma) + (k1 * d1 + k2 * d2) / 2
cE = C + k1 / (2 * d1)
cG = k2 / (2 * d2)


def data(vertex):
    x, y = check.read()
    if vertex == 0:
        return x, y
    if vertex == 1:
        return different(x, y, 10000)
    if vertex == 2:
        return different(x, y, 20000, here.parent / "filtered" / "move2.txt", Q(".02"))
    assert vertex == 3
    return pair()


def physical_terms():
    p, _, Qp = radialpoly()
    Z = H**2 + Qp
    a = p**2 - alpha * p
    b = p * Z
    cap = ball(gamma * r * r) * integral(Z * p**2) + charge
    # a and b are nonnegative on the unit ball by the profile check
    assert 0 < alpha < 225
    for func in [a, b]:
        t = R.pi() ** 2 * end
        assert t / ((n + 1) * (n + 8)) < R(".5")
        assert 2 * integral(func) * t**n * 5040 / factorial(n) / factorial(n + 7) < R(error)
    return disk_poly(a, n), disk_poly(b, n), integral(a**2), cap


def spectrum(x, U, f, a2):
    # Return the four square integrals, plus the product Rhat*(hat(p^2)-alpha*phat).
    spec, err, sup = exterior(x, U)
    assert err > 0
    s = Poly([0, 1])
    jac = 8 * volume() * s**7
    vals = []

    def cont(p, a):
        return integrate(jac * p * spec, a, start) - integrate(jac * p * spec, a, end)

    for name in names:
        a, p = kernel(name)
        p = p(s * a)
        norm = integrate(jac * p**2, 2 * a, start)
        tail = integrate(jac * p**2, 2 * a, end)
        assert tail > 0 and norm > tail
        vals.append(cont(p**2, 2 * a) + R(0, (err * norm + sup * tail).abs_upper()))
        if name == "R":
            loss = err * (norm * a2).sqrt()
            loss += sup * (R(error) * (norm * volume() * end**8).sqrt() + (tail * a2).sqrt())
            prod = cont(p * f, a) + R(0, loss.abs_upper())
    return vals, prod


def score(vertex, continuum=spectrum):
    aa, bb = data(vertex)
    U, _ = check.finite(aa, bb)
    ctx.prec = 3900
    f, z, a2, cap = physical_terms()
    ff = list(map(field, names))
    R0 = ff[0](0)
    rho = ball(check.RHO)
    b = rho / ball(r)
    W = dict(zip(points, list(map(ball, selector)), strict=True))
    Y = dict(zip(points, linear, strict=True))
    val = M = prod = R(0)
    costs = [R(0)] * 4
    for x, mass in bb:
        t = x * start
        assert 0 < t < end
        y, m = ball(t), ball(mass)
        w = W.get(t, R(0))
        v = [g(y) for g in ff]
        h = v[0]
        prod += m * h * (f(y) + R(0, error))
        costs[0] += m * h**2
        for k in range(1, 4):
            costs[k] += m * (v[k] - w) ** 2
        M += m * w * w
        val += m * w * (Y.get(t, 0) + 2 * ball(gamma * r) * (z(y) + R(0, error)) - alpha * h)
    val -= M * (R0 + ball(gamma) * H**2)
    ext, add = continuum(aa, U, f, a2)
    net = val - cap - ball(r) * (prod + add)
    totals = [x + y for x, y in zip(costs, ext)]
    cont = ball(r) * add + sum(ball(v) * u for u, v in zip(ext, (cR, cE, cG, cG)))
    print("exterior cost", cont.str(11))
    assert abs(cont - R(exterior_costs[vertex])) < R("0.001")
    print("vertex", vertex, "S", M.str(11), "cap", cap.str(13), "raw margin", net.str(12))
    print("exterior", *[x.str(10) for x in ext], add.str(10))
    print("norms", *[x.sqrt().str(11) for x in totals])
    margin = net - sum(ball(v) * u for u, v in zip(totals, (cR, cE, cG, cG)))
    print(
        "margin ignoring density gain",
        margin.str(12),
        "with gain",
        (margin + M * (1 - b) * R0).str(12),
        flush=True,
    )
    return margin, M


if __name__ == "__main__":
    assert __debug__
    for v in [int(sys.argv[1])] if len(sys.argv) > 1 else [3, 0, 1, 2]:
        margin, M = score(v)
        assert 700 < M < 701
        assert margin > (65892 if v == 3 else 240925)
    print("PASS")
