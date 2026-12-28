"""Exact sign checks by polarization and Sturm sequences. Standard Python."""

from fractions import Fraction as Q
from math import comb, factorial, gcd, lcm
from pathlib import Path
import json


def primitive(P):
    # Positive scaling only, preserve signs in the Sturm sequence.
    D = lcm(*(c.denominator for c in P))
    p = [int(c * D) for c in P]
    while p and not p[-1]:
        p.pop()
    if not p:
        return []
    g = gcd(*p)
    return [a // g for a in p]


def sturm(P):
    p = primitive(P)
    assert p
    if len(p) == 1:
        return [p]
    q = primitive([i * c for i, c in enumerate(p) if i])
    out = [p, q]
    while True:
        r = list(p)
        while len(r) >= len(q):
            a = Q(r[-1], q[-1])
            for i, c in enumerate(reversed(q)):
                r[-i - 1] -= a * c
            assert not r.pop()
        r = primitive([-z for z in r])
        if not r:
            return out
        out.append(r)
        p, q = q, r


def evaluate(P, s):
    if s is None:
        return P[-1]
    y = 0
    for v in reversed(P):
        y = y * s + v
    return y


def changes(S, s):
    V = [evaluate(p, s) for p in S]
    signs = [v > 0 for v in V if v]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def positive(label, P, lo=0, hi=None):
    S = sturm(P)
    assert evaluate(S[0], lo) > 0 and evaluate(S[0], hi) > 0
    a, b = changes(S, lo), changes(S, hi)
    assert a == b
    print(
        label,
        "degree",
        len(S[0]) - 1,
        "on",
        lo,
        "to",
        "infinity" if hi is None else hi,
        "variations",
        a,
        b,
    )


def hat(p):
    # Sum p[j] L_j^(2)(s).
    return [
        Q((-1) ** i * sum(comb(j + 2, i + 2) * c for j, c in enumerate(p) if j >= i), factorial(i))
        for i in range(len(p))
    ]


def run(case):
    data = json.loads(Path(__file__).with_name(f"case{case}.json").read_text())
    p, q, r = (data[k] for k in "pqr")
    assert len(p) == len(q) == len(r) == 14 and all(type(z) is int for z in p + q + r)
    total = p[0] + q[0] + r[0]
    assert total > 0
    F = hat([a + Q(c, 20) for a, c in zip(p, r)])
    positive("Constant", F)
    positive("First", hat(q))
    positive("Second", hat(r))
    P, B, C = ([Q(z, factorial(i)) for i, z in enumerate(A)] + [Q(0)] * 2 for A in (p, q, r))
    L = 1 + Q(case, 1000)
    h = (2 - L) / L
    stop = 8 * (1 - Q(1, 13) / h)
    # upper bound a+b*s for Y on each interval
    ranges = [
        (0, stop, Q(1, 5) - Q(4, 5) * h, h / 10, 6),
        (stop, 8, Q(9, 25) - Q(72, 25) * h, Q(9, 25) * h, 6),
        (8, None, 1, 0, 18),
    ]
    for lo, hi, a, b, N in ranges:

        def y(i):
            return (-1 + (1 + a) * Q(i, N), b * Q(i, N))

        assert -1 <= a + b * lo <= 1 and (hi is None or -1 <= a + b * hi <= 1)
        for i in range(2 * N + 1):
            x, u = y(i // 2)
            v, w = y((i + 1) // 2)
            row = [
                -P[j]
                - (x + v) * B[j] / 2
                - (u + w) * B[j - 1] / 2
                - x * v * C[j]
                - (x * w + u * v) * C[j - 1]
                - u * w * C[j - 2]
                for j in range(len(P))
            ]
            positive(f"Physical {i}", row, lo, hi)
    D = 256 * (Q(314159, 100000) * (2 - L) / 8) ** 3 * F[0] / total
    assert D > Q(643, 100) if case == 5 else D > 6
    print(case, "covolume above", int(D * 10**10), "/ 10^10")
    print(case, "six-site volume above", int(D * Q(8, 3) * 10**10), "/ 10^10")
    if case == 5:
        print(case, "nonlinear bound above", int(D * Q(65536, 26333) * 10**10), "/ 10^10")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for case in (5, 15):
        run(case)
