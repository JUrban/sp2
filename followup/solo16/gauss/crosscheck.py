"""Independent check via Sturm, Arb, and Laguerre recurrence. Needs python-flint."""

from flint import fmpq_poly as Polynomial, arb, ctx
from pathlib import Path
import json, sys

ctx.prec = 220
X = Polynomial([0, 1])


def laguerre(c):
    a = Polynomial()
    b = Polynomial([1])
    v = Polynomial()
    for i, x in enumerate(c):
        if type(x) is not int:
            raise TypeError("expected integer coefficient")
        v += b * x
        a, b = b, ((8 + 2 * i - X) * b - i * a) / (8 + i)
    return v


def changes(signs):
    values = [s > 0 for s in signs if s]
    return sum(a != b for a, b in zip(values, values[1:]))


def nowhere_zero(p, t=0):
    if p(t) <= 0:
        raise ArithmeticError("left endpoint", t)
    a = p
    b = p.derivative()
    left = []
    right = []
    while a:
        left.append(a(t))
        right.append(a.leading_coefficient())
        if not b:
            break
        r = -(a % b)
        a, b = b, Polynomial(r.numer())
    if changes(left) != changes(right):
        raise ArithmeticError("Sturm", t, changes(left), changes(right))


def audit(path):
    w = json.loads(Path(path).read_text())
    k = w["k"]
    a = w["a"]
    if w["s"] != 3 or type(k) is not int or k <= 0 or type(a) is not int or a not in [0, 1]:
        raise ArithmeticError("parameters")

    def four(c):
        v = laguerre([(-1) ** i * x for i, x in enumerate(c)])
        nowhere_zero(v)
        return v(0)

    z, u = w["z"], w["w"]
    g, f = map(laguerre, (z, u))
    origin = four(z) + a * four(u) / 65536
    height = g(0) + f(0) - f(0) / k
    if not (origin > 0 and height > 0):
        raise ArithmeticError("origin")
    print(path, "K", k, "a", a, "frequency PASS", flush=True)
    for m in range(2, 170):
        t = 6 * m
        difference = (
            arb(f(t) * (-1) ** m / k - g(t)) * arb(-3 * m).exp()
            - arb(f(4 * t)) * arb(-12 * m).exp()
        )
        if not difference > 0:
            raise ArithmeticError("space", m)
    for p in (f - k * g, -f - k * g, -f(4 * X)):
        nowhere_zero(p, 1020)
    if w.get("roots", 0):
        weight = arb(g(6) + f(6) / k) * arb(-3).exp() + arb(f(24)) * arb(-12).exp()
        if not (weight > 0 and type(w["roots"]) is int and w["roots"] > 0):
            raise ArithmeticError("roots")
        height += weight * w["roots"]
        print("Root cap", w["roots"], flush=True)
    ans = (arb.pi() * 2 / 3) ** 8 * origin / height
    print(
        "Space PASS, covolume at least",
        ans.str(17),
        "determinant at least",
        (ans**2).str(17),
        flush=True,
    )


if __name__ == "__main__":
    for f in sys.argv[1:] or sorted(Path(__file__).parent.glob("r*.json")):
        audit(f)
