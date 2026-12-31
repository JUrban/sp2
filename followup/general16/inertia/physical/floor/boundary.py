"""Test the constant-harmonic estimate with a selector using the next atom."""

from radial import *


def boundary():
    ctx.prec = 1200
    data0, t = data()
    terms = [(s, ball(u) * w) for (s, u), w in zip(data0, [1, 1, -R(9) / 100])]
    assert terms[2][0] == S and len(terms) == 3
    norm = sum(ball(m) for s, m in data0[:2]) + ball(data0[2][1] * Q(9, 100) ** 2)
    p = common.profile()
    c = core()
    u = sum(a * Poly([h * ball(s / S) ** i for i, h in enumerate(c)]) for s, a in terms)
    q = integral(4 * p**2 * u**2)
    assert sum(abs(a) for s, a in terms) < 1200
    assert integral(4 * p**2) < 1e7
    g = ball(Q(".00073"))
    for j in range(2):
        common.raw["R"] = models[j]
        a, h = kernel("R")
        v = R(0)
        e = R(0)
        for s, m0 in terms:
            for z, m1 in terms:
                x = a * ball(s + z)
                y = 2 * a * ball(s * z).sqrt()
                F = h(Poly([x, -y]))
                exp = [(-x).exp()]
                for i in range(1, 600):
                    exp.append(exp[-1] * y / i)
                assert y < 300
                e += abs(m0 * m1) * sum(abs(t) for t in F.coeffs()) * 2 * exp[-1] * y / 600
                b = R(1)
                for k, f in enumerate((F * Poly(exp)).coeffs()[::2]):
                    v += m0 * m1 * b * f
                    b *= R(2 * k + 1) / (2 * k + 16)
        assert e < R("1e-10")
        gap = field("R")(0) * ball(rho / r) * norm - v / ball(r) + g * q
        print(j, "quadratic term", gap.str(12))
        assert gap < -20000


if __name__ == "__main__":
    assert __debug__
    boundary()
    print("PASS")
