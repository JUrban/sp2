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


def form(X):
    while len(X) > 1 and not X[-1]:
        X.pop()
    d = len(X) - 1
    from math import lcm

    D = lcm(*(x.denominator for x in X))
    Y = [int(x * D) for x in X]
    return d, Y


def certify(label, X, lo=0, hi=None):
    # Prove at least one member strictly positive at every argument.
    polys = [form(y.copy()) for y in X]
    from math import lcm

    stack = [(Q(lo), None if hi is None else Q(hi), 0)]
    boxes = 0
    while stack:
        i, j, h = stack.pop()
        assert h < 30
        for d, Y in polys:
            # Positive coefficients of (1+z)^d F((i+jz)/(1+z))
            # or of F(i+z) on a ray, scaled by b^d.
            b = lcm(i.denominator, j.denominator) if j is not None else i.denominator
            a = int(i * b)
            L = [
                sum(comb(k, r) * Y[k] * a ** (k - r) * b ** (d - k) for k in range(r, d + 1))
                for r in range(d + 1)
            ]
            if j is not None:
                c = int(j * b) - a
                L = [
                    sum(comb(d - k, r - k) * L[k] * c**k for k in range(r + 1))
                    for r in range(d + 1)
                ]
            if min(L) > 0:
                boxes += 1
                break
        else:
            m = (i + j) / 2 if j is not None else (2 * i + 1)
            stack.extend([(i, m, h + 1), (m, j, h + 1)])
    print(label, "pieces", boxes)


def product(A, B):
    C = [0] * (len(A) + len(B) - 1)
    for i, x in enumerate(A):
        for j, y in enumerate(B):
            C[i + j] += x * y
    return C


def run(tag):
    data = json.loads(Path(__file__).with_name(f"case{tag}.json").read_text())
    p, q, r = [data[k] for k in "pqr"]
    assert len(p) == len(q) == len(r) == 14
    F = add(hat(mul(20, p)), hat(r))
    certify("Constant", [F])
    certify("First", [hat(q)])
    certify("Second", [hat(r)])
    P, B, C = ([Q(z, factorial(i)) for i, z in enumerate(A)] + [0] * 2 for A in [p, q, r])
    lower = add(P, mul(-1, B), C)
    certify("Lower", [mul(-1, lower)])
    num = 200 - tag // 5
    den = 200 + tag // 5
    h = Q(num, den)
    L = mul(h, [1, Q(-1, 8)])
    A = mul(Q(-4, 5), L)
    A[0] += Q(1, 5)
    V = mul(Q(-72, 25), L)
    V[0] += Q(9, 25)
    end = 8 - 8 / (13 * h)
    for lo, hi, U in [(0, end, A), (end, 8, V), (8, None, [1])]:
        mid = product(U, C)
        upper = add(P, product(U, B), product(U, mid))
        certify("Upper", [mul(-1, upper)], lo, hi)
        certify(
            "Vertex",
            [
                C,
                add(mul(-1, B), mul(2, C)),
                add(B, mul(2, mid)),
                add(mul(4, product(P, C)), mul(-1, product(B, B))),
            ],
            lo,
            hi,
        )
    total = sum(A[0] for A in (P, B, C))
    assert total > 0
    lower = Q(256, 20) * F[0] / total * (Q(314159, 100000) * Q(num, 1600)) ** 3
    assert lower > Q(64382000152 if tag == 5 else 60510647954, 10**10)
    print(tag, "strict covolume bound", lower)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for tag in (5, 15):
        run(tag)
