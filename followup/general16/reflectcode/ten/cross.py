"""Independent check by positive coefficients after fractional linear changes.
Uses the Laguerre recurrence instead of an explicit transform formula.
Standard Python only.
"""

from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import json


def add(*P):
    return [sum(col) for col in zip(*P)]


def mul(c, X):
    return [c * x for x in X]


def shift(X):
    assert not X[-1]
    return [0] + X[:-1]


def hat(p):
    old = [0] * 17
    cur = [1] + [0] * 16
    total = old
    for j, c in enumerate(p):
        total = add(total, mul(c, cur))
        nxt = mul(Q(1, j + 1), add(mul(2 * j + 3, cur), mul(-1, shift(cur)), mul(-(j + 2), old)))
        old, cur = cur, nxt
    return total


def test(X, a=0, b=None):
    while not X[-1]:
        X.pop()
    d = len(X) - 1
    stack = [(a, b, 0)]
    boxes = 0
    while stack:
        i, j, h = stack.pop()
        assert h < 30
        # Coefficients of P(i+z)
        L = [sum(comb(k, r) * X[k] * i ** (k - r) for k in range(r, d + 1)) for r in range(d + 1)]
        if j is not None:
            # Multiply by (1+z)^d after substituting i+(j-i) z/(1+z).
            L = [
                sum(comb(d - k, r - k) * L[k] * (j - i) ** k for k in range(r + 1))
                for r in range(d + 1)
            ]
        if min(L) > 0:
            boxes += 1
        else:
            m = (i + j) * Q(1, 2) if j is not None else (2 * i + 1)
            stack.extend([(i, m, h + 1), (m, j, h + 1)])
    print("Degree", d, "bounds", a, b, "positive intervals", boxes)


def check():
    D = json.loads(Path(__file__).with_name("ten.json").read_text())
    p, q = (D[k] for k in ("p", "q"))
    F = hat(p)
    lower = Q(256 * F[0], p[0] + q[0]) * (Q(314159, 100000) * Q(249, 2500)) ** 3
    assert lower > Q(60281670014, 10**10)
    test(F)
    test(hat(q))
    U, V = ([Q(-x, factorial(i)) for i, x in enumerate(v)] + [0] for v in [p, q])
    test(add(U, mul(-1, V)))
    test(add(U, V), 10)
    H = mul(Q(249, 2510), add(mul(10, V), mul(-1, shift(V))))
    test(add(U, mul(Q(1, 5), V), mul(Q(-4, 5), H)), 0, 10)
    test(add(U, mul(Q(9, 25), V), mul(Q(-72, 25), H)), Q(15, 2), 10)
    print("All checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
