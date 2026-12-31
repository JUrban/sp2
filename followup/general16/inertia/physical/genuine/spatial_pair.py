"""Independent check of the violation, using both compact corrections.

Use the power basis and uniform error from thick/pair/audit.py.
Integrate with the spatial transform as well as the original test.
"""

from config_new import sys, pair_root, here
from common import R, ctx, Poly, Q, ball, factorial, comb, q, r, wide
from resquare import alternate
import json

sys.path.insert(0, str(pair_root))
import audit


def inverse(p):
    # Differentiate the transform of exp(-c s) j times in -c.
    pi = R.pi()
    c = pi**2 / 2
    b = (pi / c) ** 8
    out = []
    for i in range(len(p)):
        u = sum(p[j] * comb(j, i) * factorial(j + 7) / c**j for j in range(i, len(p)))
        out.append(b * (-2) ** i * u / factorial(i + 7))
    return Poly(out)


def moment(p, rate):
    # Integral from zero to one against 8 t^7 exp(-rate*t).
    top = (-rate).exp()
    v = (1 - top) / rate
    total = R(0)
    for i in range(1, len(p) + 7):
        v = (i * v - top) / rate
        if i >= 7:
            total += p[i - 7] * v
    return 8 * total


def integrate(A, B, H, K, p):
    c = R.pi() ** 2 / 2
    u = inverse(p)
    g = R(19) / 2
    a, b = audit.volume(False), audit.volume(True)
    y = 4
    x = Poly([0, 1])
    val = u(0)
    for t, w in audit.vals(B):
        val += w * p(g * t) * (-c * g * t).exp()
    for t, w in audit.vals(A):
        val += w * u(y * t) * (-2 * y * t).exp()
    f = u(y * x)
    h = p(g * x)
    val += a * moment(f * Poly(H), 2 * R(y))
    val += b * moment(h * Poly(K), c * g)
    loss = R("1e-32") * (a * moment(f * f, R(4 * y)).sqrt() + b * moment(h * h, 2 * c * g).sqrt())
    print("spatial self", float(u(0)), "pair integral", float(val), "L1 loss", float(loss))
    z = ball(".09484")
    return (val + R(0, loss.abs_upper())) / z


def energy():
    xi = list(map(ball, json.loads((here / "polynomial.json").read_text())["nodes"]))
    z = ball(q)
    c = R.pi() ** 2 / 2
    pts = [x for x in xi if abs(z - x) > ball(wide)]
    assert len(pts) == 81
    a = (6 - c) / 2 + sum(1 / (z - x) for x in pts)
    assert abs(a) * ball(wide) < 1
    t = Poly([-z, 1])
    h = 1 - a * t
    for x in pts:
        h *= 1 + t * (1 / (z - x))
    out = (1 - (t * (1 / ball(wide))) ** 2) * h**2 * (z * c).exp()
    assert out.degree() == 166
    print("energy tilt", float(a))
    return out


if __name__ == "__main__":
    assert __debug__
    A, B = audit.read()
    H, K = audit.solve(A, B)
    ctx.prec = 3200
    p = alternate()
    val = integrate(A, B, H, K, p)
    print("test", val.str(19))
    assert val > 58476767 and val < 58476770
    M = integrate(A, B, H, K, energy())
    print("power", M.str(19))
    assert M > 7380


def thresholds():
    from common import field, volume

    assert R(4609219658636670308805105946) / 206435604236101053770643090075 < volume() * ball(r)
    assert 6707 < field("R")(0) < 6708
    for target, high, power in [
        (".0882", 58476000, 7380),
        (".089", 58400000, 7380),
        (".094", 58200000, 0),
    ]:
        for b in (ball(target) / ball(r), R(1)):
            surplus = b * (high + (1 - b) * 6707 * power) - 57587000
            print("density", target, "scores", high, power, "margin", float(surplus))
            assert surplus > 0


if __name__ == "__main__":
    thresholds()
    print("PASS")
