"""Arithmetic for the generating-set criterion. Only the standard library is needed."""

from fractions import Fraction as Q
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from even_check import need, positive_ray, polynomials, evaluate
from bridge_check import affine, asints, negexp, PI, atan
from angle_check import zonals, add


def check(z):
    need(len(z) == 16 and all(type(i) is int for i in z))
    p, h = polynomials(z)
    a = positive_ray(affine(p, 16, 1))
    b = positive_ray(asints(affine([-t for t in h], Q(4437, 500), 1)))
    need(16 * atan(5, 7) - 4 * atan(239, 2) < Q(355, 113))
    need(PI**2 * Q(9, 10) > Q(4437, 500))
    t = 2 * evaluate(p, 16) * negexp(8)[0]
    need(t > 0 and h[0] > 0)
    v = (h[0] * Q(355, 226) ** 8 * Q(5, 159) - p[0]) / t
    need(v < Q(6157, 4))
    print("Physical and frequency rays", a, b, "line bound < 1540")
    # p_0 and all other coefficients in the zonal basis
    B = [Q(69, 800), -Q(351, 8800), -Q(2397, 400), Q(26163, 4400)]
    P = [y[::2] for y in zonals(16, 1)[::2]]
    u = Q(18, 5)
    need(add(*zip(B, P)) == [0, u, -u - u * u, u * u])
    A = [Q(255, 11264), Q(85, 384), Q(323, 704)]
    need(sum(c * c / d for c, d in zip(B[1:], A)) < 16**2)
    need((2101 * B[0]) ** 2 > 300000 * (Q(1, 16) + Q(16**2, 6000)))
    need(548**2 > 300000 and 2101 - 547 >= 1540)
    print("Harmonic calculation and generation criterion PASS")


if __name__ == "__main__":
    check(json.loads(Path(__file__).with_name("generate.json").read_text()))
