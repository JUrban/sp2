"""A rational envelope for the shifted modular kernel. Needs python-flint."""

from fractions import Fraction as Q
from pathlib import Path
from math import comb
from flint import ctx, arb, fmpq as R, fmpq_poly as Polynomial
import sys
import runpy


def bound(n, direct):
    ref = (
        Path(__file__).resolve().parents[3]
        / "defect/interpolate/full/even/quad/reverse/pay/prices.py"
    )
    seed = runpy.run_path(str(ref))["seeds"]
    ctx.prec = 240 if direct else 310
    p = arb.pi()
    h = 2 * p / n
    E = 50 * (-4 * p).exp()
    A = [arb(0) for _ in range(34)]
    start = seed(arb(1) / 16, p, direct)[1]
    for i in range(1, 2 * n + 1):
        a, b = h * (i - 1), h * i
        j = seed(arb(i) / n, p, direct)[1] if i > n // 16 else start
        low = 1 - j * (-2 * a).exp() / 2
        if low >= 0:
            w = h * low * (-b).exp()
            for k in range(len(A)):
                A[k] += w
                w *= b / (k + 1)
        else:
            assert a > 8 and low < 0
            E -= h * low
    return A, E


def poly(A, E):
    x = Polynomial([0, 1])
    scale = 10**14
    lo = [R(int((t * scale).lower().floor().unique_fmpz()), scale) for t in A]
    hi = R(int((E * scale).upper().ceil().unique_fmpz()), scale)
    P = (1 + x) * (1 + x / 2) ** 6 * (1 + x / 20 + 17 * x * x / 50)
    assert P[0] == 1
    D = Polynomial(P.coeffs()[1:])
    G = sum(y * (1 - x) ** i for i, y in enumerate(lo))
    T = P * (G * (1 + x) ** 8 - hi) - D * (1 + x) ** 8
    for degree in (T.degree(), 100, 200, 400, 800):
        W = [T[i] / comb(degree, i) for i in range(T.degree() + 1)]
        m = min(
            sum(comb(j, i) * W[i] for i in range(min(j, T.degree()) + 1)) for j in range(degree + 1)
        )
        if m > 0:
            print("Lower bound in Bernstein degree", degree, "above", int(m * 10**6), "millionths")
            return
    raise ValueError([float(T(R(i, 32))) for i in range(33)])


if __name__ == "__main__":
    assert __debug__ and 2 * Q(68, 100) ** 625 / (1 - Q(68, 100) ** 51) < Q(1, 10**98)
    mode = "theta" not in sys.argv
    n = 16384 if mode else 18432
    print("series" if mode else "theta", n)
    A, E = bound(n, mode)
    print("constant", A[0].str(8), "mass", sum(A).str(8), "error", E.str(8))
    poly(A, E)
