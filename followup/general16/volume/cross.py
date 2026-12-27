"""Independent Laguerre recurrence and sign test via root isolation."""

from pathlib import Path
from flint import fmpq as Q, fmpq_poly as P, ctx
from math import factorial
import json

ctx.prec = 256
x = P([0, 1])
here = Path(__file__).resolve().parent
doc = json.loads((here.parents[1] / "solo16/universal/weighted9/claim.json").read_text())


def expand(v):
    a, b = P([]), P([1])
    out = P([])
    for j, t in enumerate(v):
        out += t * b
        a, b = b, ((2 * j + 8 - x) * b - j * a) / (j + 8)
    return out


def alternate(v):
    return [(-1) ** j * t for j, t in enumerate(v)]


def check(p, start):
    # Sign at start, and no real roots anywhere to its right.
    if not p(start) > 0:
        raise ArithmeticError(start)
    roots = p.complex_roots()
    if sum(m for _, m in roots) != p.degree():
        raise ArithmeticError("root count")
    for a, _ in roots:
        if not (a.real < start or a.imag > 0 or a.imag < 0):
            raise ArithmeticError(a)
    print("All", p.degree(), "roots excluded from the ray starting at", start)


z = doc["z"]
b = json.loads((here / "radius3.json").read_text())
q = expand(alternate(z)) / sum(alternate(z))
r = expand(alternate(b)) / sum(b)
s = expand(b) / sum(b)
if q[0] != 1 or s[0] != 1 or Q(doc["sigma"]) != 16:
    raise ArithmeticError("normalization")
check(-r, 24)
check((q - s(x / 2) ** 2) / x, 0)

quotient = Q(256, factorial(8)) * (sum(z) + Q(doc["G"][0][0][0], 131070)) / sum(alternate(z))
print("Density quotient", quotient)
