"""Exact finite descent for phase completions at mass at least 63.5.

All inequalities are rational. Lower bounds on sines are justified in
the paper. Print a table of lower bounds on even mass by determinant.
"""

from fractions import Fraction as Q
from math import gcd, isqrt

F = Q("63.5")


def floor100(x):
    return Q(int(x * 100), 100)


def root_upper(x):
    """Round a nonnegative square root up to 10^{-5}."""
    mult = 10**5
    i = isqrt(int(x * mult**2))
    ans = Q(i + (i * i < x * mult**2), mult)
    assert ans**2 >= x
    return ans


def charge(D):
    out = Q(0)
    for k in range(2, isqrt(D) + 1):
        R, r = divmod(D, k * k)
        if r or R % 4 >= 2:
            continue
        # Fraction that can be singular and nonorthogonal to an element of order k.
        fraction = sum(Q(gcd(j, k), k) for j in range(1, k)) / k
        assert fraction <= Q(1, 4)
        out = max(out, root_upper(Q(D)) / 2 + charge(R))
    return out


def sine(k):
    if k <= 5:
        return [None, None, Q(1), Q(".866"), Q(".707"), Q(".587")][k]
    return Q(3, k)


def descent(start, A, t):
    # Table H[D] is a lower bound before the next refinement. Retain the
    # smallest bound if two predecessors or the start hit the same D.
    bound = int((256 / Q(start)) ** 2)
    H = {D: Q(start) for D in range(1, bound + 1) if D % 4 < 2}
    transitions = []
    tail, excess = [], []
    for D in range(1, 101):
        if D not in H:
            continue
        h = H[D]
        B = F - A - charge(D) - 1 / h
        assert B > 0
        z = (1 + 3 * t) * root_upper(h / B)
        assert h - z / t > 0
        # All k>=33 by the same uniform comparison
        assert (h - z / t) ** 2 * D * 33**2 > 256**2
        tail.append((h - z / t - 256 * root_upper(Q(1, D)) / 33, D))
        for k in range(2, 33):
            y = h - z / (t + (1 - t) * sine(k))
            e = D * k * k
            if y * y * e > 256**2:
                excess.append((y - 256 * root_upper(Q(1, e)), D, k))
                continue
            assert e <= 100
            H[e] = min(H.get(e, y), floor100(y))
            transitions.append((D, k, e))
    print("From", start, "to", A, "with t =", t)
    print("States", len(H), "transitions", len(transitions))
    print("Min tail and impossible-case margins", min(tail), min(excess))
    for h in sorted(set(H.values()), reverse=True):
        print(f"{str(h):>6}", " ".join(str(d) for d in sorted(H) if H[d] == h))


def first():
    t = Q("10.45")
    assert F - 2 * t - 4 > Q(256, 7) + 2
    s = F * t * t / (16 + t * t) - 2
    assert s > Q("53.38")
    for t in (Q("2.77"), Q("3.04"), Q("3.69")):
        eligible = s * (1 - 1 / (2 * t - 3))
        assert eligible > 32
        print("Threshold", t, "eligible", floor100(eligible))
        s -= 2 * t
    assert s > 34
    print("Common to all three pairs", floor100(s))


if __name__ == "__main__":
    first()
    descent(32, 53, Q(1, 4))
    descent(53, 58, Q(3, 20))
