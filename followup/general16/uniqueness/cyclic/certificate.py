"""Read the symmetric seven-radius test. Also check the scalar Fourier enclosure.

Runs with the standard library only. Use alongside operator_check.py.
"""

import itertools
import sys
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = Q(16, 5)
LOW = Q(3, 20)


def parameters():
    lines = (HERE / "data.txt").read_text().splitlines()
    d = Q(int(lines[0]), 10**12)  # surface area of the unit sphere times number density
    a = [Q(int(t), 25) for t in lines[1].split()]
    mass = [Q(int(t), 10**6) for t in lines[2].split()]
    coeff = [Q(int(t), 10**10) for line in lines[3:] for t in line.split()]
    assert len(a) == len(mass) == 7 and min(mass) > 0
    assert a == sorted(set(a)) and min(a) >= 2 and max(a) < R
    assert min(coeff) > -1 and max(coeff) < 1
    triples = list(itertools.combinations_with_replacement(range(len(a)), 3))
    assert len(coeff) == len(triples)
    return d, a, mass, dict(zip(triples, coeff))


def fourier():
    # Use the signed Bessel lower polynomials and integer Bernstein
    # subdivision from the earlier, pointwise certificate.
    sys.path.insert(0, str(HERE.parent / "allradii"))
    from check import bernstein, check_positive, lower, upper_sqrt, volume

    d, a, mass, _ = parameters()
    _, v1 = volume()
    assert d > 16 * v1 * Q(129, 2000)
    lengths = [m / (d * r**15) for r, m in zip(a, mass)]
    assert sum(lengths) < Q(8, 5)
    print("Positive measure. Density above 129/2000 and total radial length below 8/5.")
    terms = [(m, 8, r) for m, r in zip(mass, a)]
    terms.append((-d * R**16 / 16, 9, R))
    for sign, eps in [(1, LOW), (-1, Q(0))]:
        # sign = +1 tests G(k) >= 3/20. sign = -1 tests 2-G(k) >= 0.
        p = lower([(w * sign, m, r) for w, m, r in terms], 30, 180, eps)
        leaves, depth = check_positive(bernstein(p))
        print("Sign", sign, "passed.", leaves, "leaves and maximum depth", depth)
    # High-frequency tail for interpolation. For k>=80 bound
    # |G-1| <= B k^(-15/2) using |sqrt(u) J_{m-1}(u)| <= 1.
    B = sum(
        abs(w) * factorial(m - 1) * (2 / r) ** (m - 1) * upper_sqrt(1 / r)
        for w, m, r in terms
        if m == 8
    )
    B += sum(
        abs(w) * factorial(m - 1) * (2 / r) ** (m - 1) * upper_sqrt(1 / r) / 80
        for w, m, r in terms
        if m == 9
    )
    assert B < 380_000_000
    assert (B * 2 / 13 * upper_sqrt(Q(1, 80**13))) < Q(1, 40_000)
    print("Integral of the high-frequency tail below 1/40000.")


def degrees():
    # Bound the inner matrix and the off-diagonal block for degrees >=48.
    d, a, mass, _ = parameters()
    lengths = [m / (d * r**15) for r, m in zip(a, mass)]
    C = Q(153, 100)  # 2^14/(pi * binom(14,7))
    E = {}
    for lam, ell in [(7, 48), (8, 46)]:
        t = Q(1)
        for j in range(1, ell, 2):
            t *= Q(j, j + 2 * lam)
        E[lam] = Q(142, 100) * t

    def major(x, lo, hi, internal):
        prod = x * hi

        def term(r, lam):
            # Lower bound on the positive part of the cosine at radius r.
            v = max(0, (x * x + lo * lo - r * r) / (2 * prod))
            s = max(0, 1 - v * v)
            cut = Q(2 * lam * (lam - 1), 55**2)
            return (E[lam] * s**3 + cut ** (lam - 1)) * prod ** (lam - 1) * (x + hi) / 2

        spheres = sum(m / r**14 * term(r, 7) for r, m in zip(a, mass))
        return C * ((2 if internal else 1) * spheres + d / 15 * term(R, 8))

    step = R / 32
    inner = cross = Q(0)
    for x, b in zip(a, lengths):
        inner += sum(b * c * major(x, y, y, True) ** 2 for y, c in zip(a, lengths))
        cross += (
            b
            * step
            * sum(major(x, R + i * step, R + (i + 1) * step, False) ** 2 for i in range(32))
        )
    assert inner < Q(1, 100) and cross < Q(9, 100)
    assert Q(1, 10) + Q(9, 100) / LOW < 1
    print("Every degree >= 48 passes. Squared norms below 1/100 and 9/100.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run with assertions enabled")
    fourier()
    degrees()
