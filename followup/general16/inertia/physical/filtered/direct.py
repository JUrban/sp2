"""Spectrum side audit from the Jacobi solution on the whole half-line."""

from stable import R, ctx, coefficients
from deform import different, check
import pair_value


def run(u):
    A, B = check.read()
    if u:
        A, B = different(A, B, u)
    U, _ = check.finite(A, B)
    ctx.prec = 3300
    pair_value.end = 120
    x, y, z = pair_value.evaluate(coefficients(), A, B, U, 58557000)
    point = R("59143645.30725" if u else "59308988.95902")
    assert point - R(".03") < x < point < y < point + R(".03") and z > 53400


if __name__ == "__main__":
    assert __debug__
    for u in (0, 10000):
        run(u)
    print("PASS")
