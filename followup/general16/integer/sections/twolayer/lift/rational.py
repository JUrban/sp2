"""Exchange rational trigonometric tests including points close to forced zeros."""

import numpy as np
from fractions import Fraction as F
import sample, os, sys


def inputs(n, extra=False):
    # Use equal cosines away from the endpoints. Avoid irrational products
    # unless an even number of identical factors appear.
    u = set(F(j, n) for j in range(1, n))
    u.update(2 * F(j, 16) ** 2 for j in range(1, 16))
    u.update(F(1) - F(j, 64) for j in range(-4, 5))
    u.update(F(j, 1000) for j in [1, 2, 4, 8, 1980, 1990, 1998, 1999])
    u.update(F(2) - x for x in list(u))
    t = sorted({F(2) * x - 2 for x in u if 0 < x < 2})
    U = sorted(
        {
            F(4) * x**2 - 2
            for x in [F(i, 32) for i in range(1, 32)]
            + [F(1, 64), F(1, 128), F(999, 1000), F(707, 1000), F(71, 100)]
        }
    )
    S = [[F(2)] * r + [F(-2)] * (8 - r) for r in range(8, -1, -1)]
    for k in range(1, 9):
        for m in range(9 - k):
            if not extra and k not in [1, 2, 7, 8] and m != 0:
                continue
            for z in U if not m and k % 2 else t:
                S.append([F(2)] * (8 - m - k) + [z] * k + [F(-2)] * m)
    return S


if __name__ == "__main__":
    X = np.array(inputs(int(sys.argv[1]), len(sys.argv) > 2), dtype=float)
    sample.find(X, 64, wd=os.getenv("WD", "test"), eps=1.0e-10)
