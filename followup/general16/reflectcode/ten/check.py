"""Six exact univariate positivity tests using Sturm sequences. Standard Python."""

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


def test(data):
    p, q = data["p"], data["q"]
    assert len(p) == len(q) == 16 and all(type(x) is int for x in p + q)
    assert p[0] + q[0] > 0
    P, H = hat(p), hat(q)
    positive("Radial transform", P)
    positive("First transform", H)
    L = Q(251, 250)
    eta = (2 - L) / L
    b = 10
    f = [Q(c, factorial(i)) for i, c in enumerate(p)] + [Q(0)]
    g = [Q(c, factorial(i)) for i, c in enumerate(q)] + [Q(0)]

    def check(label, a, h, lo=0, hi=None):
        out = [-x - a * y - h * g[i - 1] for i, (x, y) in enumerate(zip(f, g))]
        positive(label, out, lo, hi)

    check("Lower", -1, 0)
    check("Tail", 1, 0, b)
    check("Upper one", 1 - Q(4, 5) * (1 + eta), Q(4, 5) * eta / b, 0, b)
    check(
        "Upper two",
        1 - Q(4, 5) * (Q(4, 5) + 18 * eta / 5),
        Q(4, 5) * 18 * eta / (5 * b),
        Q(3 * b, 4),
        b,
    )
    D = 256 * (Q(314159, 100000) * (2 - L) / b) ** 3 * P[0] / (p[0] + q[0])
    assert D > Q(6028, 1000)
    print("Covolume strictly above", int(D * 10**10), "/ 10^10")
    print("Volume per site for six strictly above", int(D * Q(8, 3) * 10**10), "/ 10^10")
    return D


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    test(json.loads(Path(__file__).with_name("ten.json").read_text()))
