"""Extra sign tests for volume.pdf. Standard Python, integer arithmetic."""

from hashlib import sha256
from pathlib import Path
from math import comb, factorial
from fractions import Fraction
import json

here = Path(__file__).resolve().parent
proof = here.parents[1] / "solo16" / "universal" / "weighted9" / "claim.json"
digest = "dec53b2cc011c8ee8ad937d01ed6ffc0b102bc59b5f2c45bb79936db65468e79"


def need(ok):
    if not ok:
        raise ArithmeticError("test failed")


def laguerre(a, q=1):
    """Integer coefficients of D sum a_j B_j(x/q), and the scale D."""
    n = len(a) - 1
    d = factorial(n + 7) * q**n
    p = []
    for i in range(n + 1):
        col = sum(a[j] * comb(j, i) for j in range(i, n + 1))
        p.append((-1) ** i * col * (d // (factorial(i + 7) * q**i)))
    return p, d // factorial(7)


def shift(p, a):
    """p(x+a), in increasing powers."""
    return [
        sum(c * comb(i, j) * a ** (i - j) for i, c in enumerate(p) if i >= j) for j in range(len(p))
    ]


def square(p):
    z = [0] * (2 * len(p) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(p):
            z[i + j] += a * b
    return z


def ray(p, depth=0):
    """Prove nonnegativity on the nonnegative ray by bisection in projective coordinates."""
    if min(p) >= 0:
        return 1
    need(depth < 100 and p[0] >= 0 and p[-1] >= 0)
    # [0,1] via x=1/(1+t), and [1,infinity) via x=1+t.
    right = shift(p, 1)
    left = shift(p[::-1], 1)
    # For a nonnegative argument t=2u also ranges over the ray.
    return sum(ray([c << i for i, c in enumerate(part)], depth + 1) for part in (left, right))


def check():
    raw = proof.read_bytes()
    need(sha256(raw).hexdigest() == digest)
    data = json.loads(raw)
    need(Fraction(data["sigma"]) == 16)
    z = data["z"]
    b = json.loads((here / "radius3.json").read_text())
    need(all(type(i) == int for i in b + z))
    need(len(z) == 78 and len(b) == 38)
    print("Fixed input", digest)
    need(sum(b) == 99999998)
    r, _ = laguerre([(-1) ** j * v for j, v in enumerate(b)])
    print("Physical sign, leaves", ray(shift([-v for v in r], 24)))
    q, d = laguerre([(-1) ** j * v for j, v in enumerate(z)])
    a, e = laguerre(b, 2)
    need(q[0] > 0 and a[0] == e * sum(b))
    rr = square(a)
    w = [v * a[0] ** 2 for v in q]
    need(len(rr) <= len(w))
    for j, v in enumerate(rr):
        w[j] -= v * q[0]
    need(w[0] == 0 and w[1] > 0)
    print("Fourier sign, leaves", ray(w[1:]))
    n = 65535
    c = Fraction(sum(z)) + Fraction(data["G"][0][0][0], 2 * n)
    ratio = 256 * c * d / (factorial(8) * q[0])
    need(0 < ratio < Fraction(data["claim"]))
    # Machin's identity, alternating series at 1/5 and 1/239.
    lower_pi = 16 * sum(Fraction((-1) ** j, (2 * j + 1) * 5 ** (2 * j + 1)) for j in range(16))
    lower_pi -= 4 * sum(Fraction((-1) ** j, (2 * j + 1) * 239 ** (2 * j + 1)) for j in range(5))
    need(lower_pi**8 / (factorial(8) * ratio) > Fraction("10.4800094644878"))
    print("Density quotient", ratio)
    print("PASS  volume per point > 10.4800094644878")


if __name__ == "__main__":
    check()
