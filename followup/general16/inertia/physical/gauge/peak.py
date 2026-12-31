"""An explicit quadratic minorant in the middle of the band."""

from pathlib import Path
import sys
from math import factorial

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "levels"))
from waves import (
    R,
    Poly,
    ctx,
    ball,
    q,
    r,
    delta,
    field,
    kernel,
    names,
    T,
    D,
    C2,
    H,
    gamma,
    entries,
    profiles,
)


def norm(p):
    return sum(map(abs, p.coeffs()))


def exact_field(name, s, n=64):
    a, p = kernel(name)
    h = a * (s - ball(q))
    z = norm(h)
    assert z < 1
    # Mean-centred argument, including power polynomial.
    t = h + a * ball(q)
    v = p(t) * (-a * ball(q)).exp()
    err = norm(v) * 2 * z**n / factorial(n)
    assert err < R("1e-70")
    return v * Poly([R((-1) ** i) / factorial(i) for i in range(n)])(h) + Poly(
        [R(0, err.abs_upper())]
    )


def minor():
    ctx.prec = 1200
    x = Poly([0, R(".19")])
    s = ball(q) * (1 + x * ball(delta)) ** 2
    d = s - ball(q)
    assert d(-1) < R("-.015") < R(".015") < d(1)
    # P and ZP here are already radial transforms.
    _, p, z, cap = profiles()
    assert cap * ball(r) < 5328914 and 0 < ball(q) - norm(d) and norm(s) < 38
    p = p(s) + R(0, "1e-80")
    z = z(s) + R(0, "1e-80")
    f, e, u, l = [exact_field(k, s) for k in names]
    assert 2 * e[0] - norm(e) > R(".94") and norm(e) < R("1.06")
    base = Poly(entries()[0])(x) - R("1e-10")
    cost = Poly([61, R("1404.28"), 24700, 0, 89000])(x)
    y = (
        2 * T * e * base
        - (cost + field("R")(0) + ball(gamma) * H**2) * e**2
        + 2 * ball(gamma * r) * e * z
        - ball(r) * f * p
        - D * f**2
        - C2 * ((u - e) ** 2 + (l - e) ** 2)
    )
    t = y - 8105 + 58000 * d + 6500000 * d**2
    # coefficients past degree 32 simply contribute their norm.
    err = sum(map(abs, t.coeffs()[33:]))
    t = Poly(t.coeffs()[:33])
    print(
        "first four difference coefficients",
        *[float(x) for x in t.coeffs()[:4]],
        "tail",
        float(err),
    )
    N = 64
    best = R("1e12")
    for j in range(N):
        cell = t(Poly([R(2 * j + 1 - N) / N, R(1) / N]))
        lower = 2 * cell[0] - norm(cell) - err
        assert lower > 0, (j, lower)
        best = best.min(lower)
    print("minimum surplus at least", float(best.lower()), "allowance", float(cap * ball(r)))
    for sigma, mean in [(".006", ".00005"), (".003", ".003")]:
        net = R("700.5") * (8105 - 58000 * R(mean) - 6500000 * R(sigma) ** 2) - 180000 - 5328914
        print("rms", sigma, "upper mean", mean, "surplus", float(net))
        assert net > 2600


if __name__ == "__main__":
    assert __debug__
    minor()
    print("PASS")
