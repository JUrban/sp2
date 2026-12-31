"""Displace the two translates of a product lattice. Enclose D in direct and Fourier space."""

from itertools import product
from math import factorial
from pathlib import Path
import sys
import sympy as sp
from flint import arb as R, ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import direct

if not __debug__:
    raise RuntimeError("Run without -O")
ctx.prec = 220
pi = R.pi()
r = R(3).sqrt()
q = 2 - r
idx = [t for t in product(range(5), repeat=3) if sum(t) <= 4]
f = {k: factorial(k[0]) * factorial(k[1]) * factorial(k[2]) for k in idx}
radius = 18


def coeffs():
    P = sp.Poly(direct.polynomial(), direct.s, direct.t, direct.c)

    def convert(a):
        u, v = a.as_coeff_Add()
        return R(str(u)) + R(str(sp.cancel(v / direct.r))) * r

    return {k: convert(a) * f[k] for k, a in P.terms()}


P = coeffs()


def points(dual, t=None):
    if t is None:
        for i in range(-radius * 3, radius * 3 + 1):
            yield (R(i) / 3, R(1) / 3) if dual else (R(i) * 3, R(1))
    elif dual:
        for i in range(-radius * 6, radius * 6 + 1):
            yield R(i) / 6, (1 + (pi * i * (3 + t) / 3).cos()) / 6
    else:
        for i in range(-radius, radius + 1):
            yield R(i) * 6, R(1)
            yield R(i) * 6 + 3 + t, R(1) / 2
            yield R(i) * 6 + 3 - t, R(1) / 2


def moments(dual, t=None):
    # All omitted points have absolute value > radius. No interval of
    # length 1 has total weight above 10. For d=x*x+y*y, each monomial
    # times exp(-beta*T) is bounded by (1+4*pi*d)^4 exp(-1.8d),
    # which is below 10^8 exp(-.9d). For the tail use exp(-.5R^2)
    # and sum exp(-.4x^2) at a cost below 100 in each variable.
    tail = R(0, R(10) ** 12 * (-(R(radius) ** 2) / 2).exp())
    M = {k: tail for k in idx}
    pts = [(x, w) for x, w in points(dual, t) if abs(x) < radius + R(1) / 4]

    def powers(x):
        return [R(1), x, x * x, x * x * x, x * x * x * x]

    for (x, p), (y, b) in product(pts, repeat=2):
        sx, sy, c = 4 * pi * x * x, 4 * pi * y * y, 4 * pi * x * y
        w = p * b * ((c - sx - sy) / (2 * r)).exp()
        X, Y, Z = [powers(s) for s in (sx, sy, c)]
        for a, k, l in idx:
            M[a, k, l] += w * X[a] * Y[k] * Z[l]
    return {k: M[k] / f[k] for k in idx}


def mul(A, B):
    C = {k: R(0) for k in idx}
    for (a, b, c), p in A.items():
        for (u, v, w), y in B.items():
            if a + b + c + u + v + w <= 4:
                C[a + u, b + v, c + w] += p * y
    return C


def defect(A, B):
    M = mul(A, B)
    return -sum(M[k] * p for k, p in P.items()) / (1 - q * q) ** 8


if __name__ == "__main__":
    base = []
    for mode in [False, True]:
        z = moments(mode)
        Z = z
        for i in range(14):
            Z = mul(z, Z)
        base.append(Z)
    for name in ["0", "1", "1/4", "1/16", "1/128", "1/4096", "1/1048576"]:
        t = R(name)
        x, y = [defect(Z, moments(mode, t)) for mode, Z in enumerate(base)]
        assert x.overlaps(y)
        if name == "0":
            assert x.contains(0) and y.contains(0)
            print("lattice, both enclosures contain zero", flush=True)
        else:
            assert x > 0 and y > 0
            assert x.rel_accuracy_bits() > 80 and y.rel_accuracy_bits() > 80
            print(name, x.str(15), y.str(15), (x / t**2).str(15), flush=True)
