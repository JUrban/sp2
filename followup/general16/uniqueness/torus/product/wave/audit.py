"""Independent small checks of signs, Gaussian constants and sharpness.

Run with Python and SymPy, from any working directory.
"""

from pathlib import Path
import runpy

import sympy as sp

S = sp.sqrt(145)
n = (7 + S) / 2
i = sp.I


def metaplectic():
    # Coordinates are displacement, momentum.
    f = sp.Matrix([[0, 1], [-1, 0]])
    t = sp.Matrix([[1, 0], [1, 1]])
    m = sp.Matrix([[1, 0], [sp.Rational(1, 2), 1]])
    assert f * t * f == t.inv() * f * t.inv()
    u = m * f * m
    assert u**3 == -sp.eye(2)
    assert i**8 == 1
    # Leading quadratic form from integrating the two bumps, per coordinate
    v, w = sp.symbols("v w")
    half = sp.Rational(1, 2)
    phase = (v * v + w * w) * half - 2 * v * w
    ds = [sp.diff(phase, z) * half for z in [v, w]]
    q = sp.expand(sum(x * x for x in ds) + sp.Rational(3, 4) * (v * v + w * w))
    assert q == 2 * v * v + 2 * w * w - 2 * v * w
    assert (sp.hessian(q, (v, w)) / 2).det() == 3
    # Squared effective masses in one space coordinate
    h = sp.Rational(2, 3)
    assert 1 / (3 * half) == h  # first cross
    assert half / (sp.Rational(3, 2) * half) == h  # norm and overlap
    assert 1 / (2 * sp.Rational(3, 4)) == h  # mixed and frequency terms
    print("order three on even functions, common normalized volume", h**8)


def phases():
    def sign(a):
        return 1 - 2 * (int(a) % 2)

    # Represent some 16-dimensional site tuples using six coordinates.
    # Integral squared lengths with both half-integral and integral products
    # are represented exactly by even-sum integer vectors divided by sqrt 2.
    import random

    rnd = random.Random(93814)

    def sample():
        v = [rnd.randrange(-5, 6) for _ in range(6)]
        v[-1] += sum(v) % 2
        return sp.Matrix(v)

    def q(v):
        return v.dot(v) / 2

    for _ in range(300):
        x, z = sample(), sample()
        v, w = sample(), sample()
        while not sign(q(v)) == -1:
            v = sample()
        while not sign(q(w)) == -1:
            w = sample()
        y, t = x + v, z + w
        prod = sign(q(x - z)) * sign(q(x - t)) * sign(q(y - z)) * sign(q(y - t))
        # constant phase in the order-three inner product, in units of pi/2
        exponent = -q(v) + q(v) + q(w) - 2 * v.dot(w) + q(w)
        assert i**exponent == -prod
        assert sign(v.dot(x - z)) == -sign(q(x - z)) * sign(q(y - z))
        assert sign(v.dot((x + y) / 2 - z)) == sign(q(x - z)) * sign(q(y - z))
        assert q(v - w).is_integer
    print("300 phase and common-diagonal examples passed")


def sharp():
    # On a normalized optimal formal clique, every even relation is equality.
    # Thus B=N(N-1), A=B, K counts all-distinct quadruples and coincidences.
    # Compute independently by partitions of four labelled positions.
    from itertools import product

    B = n * (n - 1)
    A = B
    K = 0
    for c in product(range(4), repeat=4):
        if c[0] == c[1] or c[2] == c[3]:
            continue
        if [c.index(z) for z in sorted(set(c))] != list(
            sorted(c.index(z) for z in set(c))
        ):
            continue
        if set(c) != set(range(len(set(c)))):
            continue
        phase = sp.prod(1 if c[x] == c[y] else -1 for x in (0, 1) for y in (2, 3))
        K += phase * sp.prod(n - j for j in range(len(set(c))))
    K = sp.expand(K)
    assert sp.simplify(K - (B**2 - 16 * B - 8 * (n - 4) * A)) == 0
    a = sp.Rational(1, 4)
    cross = (
        4 * A - K / 8 - 2 * a * (n * B - 4 * A) + 8 * a * a * (16 * n - 2 * n + n * n)
    )
    assert sp.simplify(cross) == 0
    # Triple equality at the affine mark
    assert sp.simplify((sp.sqrt(145) - 7) / 192 * n - a) == 0
    print("K on the attaining law", K, "combined Euclidean test", sp.simplify(cross))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    metaplectic()
    phases()
    sharp()
    runpy.run_path(str(Path(__file__).parent.parent / "check.py"), run_name="__main__")
