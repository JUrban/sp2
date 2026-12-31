"""Dominance of the first eleven spectral atoms in the linear term."""

from radial import *

g = Q(".0007")


def tail(x):
    a, P = kernel("R")
    y = 2 * a * ball(x)
    c = R(1)
    v = R(1)
    s = R(0)
    for k, j in enumerate([0] * 7 + (P * P).coeffs()):
        if k:
            c *= y / k
            v += c
        s += v * j * factorial(k) / 2 ** (k + 1)
    return s * (-y).exp() * (R.pi() / a) ** 8 / 5040


def transform(f, s):
    t = R.pi() ** 2 * ball(s)
    assert t < 94
    assert 2 * 5040 * 94**m * 10**60 < factorial(m) * factorial(m + 7)
    return integral(f * bessel(m)(Poly([0, t]))) + R(0, R("1e-60")) * integral(f)


def test():
    atoms, factor = data()
    ctx.prec = 1270
    p = common.profile()
    # p is positive, as needed for the signed transform errors.
    assert p(1) > 225
    J = 64
    for i in range(J):
        q = p(Poly([R(i) / J, R(1) / J])).coeffs()
        assert q[0] > 200 + sum(abs(x) for x in q[1:])
    f = 4 * p**3
    inner = [(s, t) for s, t in atoms if s <= Q("9.5")]
    assert len(inner) == 11
    assert sum(s < S for s, t in inner) == 2
    X = ball(g * r * r) * integral(f * p)
    Y = (
        2
        * ball(g * r)
        * (
            sum(ball(t) * transform(f, s) ** 2 for s, t in inner[:2])
            + ball(1 - factor) * integral(f**2)
        ).sqrt()
    )
    print("constant", X.str(11), "linear", Y.str(11))
    assert X > 1149000 and Y < 89000
    rest = (
        integral(p**4)
        - ball(rho) * integral(p**2) ** 2
        - sum(ball(t) * transform(p**2, s) ** 2 for s, t in inner)
    ).sqrt()
    print("remaining norm", rest.str(11))
    assert rest < 14700
    for i, model in enumerate(models):
        common.raw["R"] = model
        Rf = field("R")
        main = ball(r) * sum(ball(t) * Rf(ball(s)) * transform(p**2, s) for s, t in inner)
        D2 = sum(ball(t) * Rf(ball(s)) ** 2 for s, t in inner)
        outside = sum(ball(t) * Rf(ball(s)) ** 2 for s, t in atoms if s > Q("9.5"))
        outside += ball(1 - factor) * tail(0) + 4 * ball(factor) * tail(Q("9.5"))
        total = (D2 + outside).sqrt()
        low = main - ball(r) * rest * outside.sqrt()
        print(
            i,
            "main",
            main.str(11),
            "remainder norm",
            outside.sqrt().str(11),
            "all",
            total.str(11),
            "lower",
            low.str(11),
        )
        assert low > 2170000 and total < [2581, 3826][i]
        assert main > [2471500, 2592600][i] and outside.sqrt() < [132, 305][i]
    # Robust version
    d = Q(".00073")
    scale = Q(".99")
    assert d * scale**3 >= g
    e = 1000
    charge = 4 * d * 99 * r * r * e**2
    loss = 4000 * r * e
    assert 2170000 - loss - charge + 1149000 - Q(89000**2, 4 * 735) > 240000
    assert 2170000 - loss - 980 * 41**2 > 140000
    print("residual", float(2170000 - loss - charge + 1149000 - Q(89000**2, 4 * 735)))


if __name__ == "__main__":
    assert __debug__
    test()
    print("PASS")
